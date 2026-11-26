//! Accumulate SABRE score changes over the edges incident to each interaction.

use super::routing::{Layout, LookaheadStrategy, TwoQGate};
use crate::backend::Backend;

#[derive(Clone, Copy)]
pub(super) enum Heuristic {
    Placement,
    Routing(LookaheadStrategy),
}

pub(super) struct SwapScores {
    edges: Vec<(usize, usize)>,
    incident: Vec<Vec<(usize, usize)>>,
    candidates: Vec<usize>,
    scores: Vec<Option<f64>>,
    extended_scores: Vec<f64>,
}

impl SwapScores {
    /// Build the adjacency index for the same undirected graph used by routing.
    pub(super) fn new(backend: &Backend) -> Self {
        let mut edges = Vec::new();
        for vertex in 0..backend.num_qubits {
            edges.extend(
                backend
                    .neighbors(vertex)
                    .into_iter()
                    .map(|neighbor| (vertex.min(neighbor), vertex.max(neighbor))),
            );
        }
        edges.sort_unstable();
        edges.dedup();
        let mut incident = vec![Vec::new(); backend.num_qubits];
        for (index, &(a, b)) in edges.iter().enumerate() {
            incident[a].push((b, index));
            incident[b].push((a, index));
        }
        Self {
            scores: vec![None; edges.len()],
            extended_scores: vec![0.0; edges.len()],
            edges,
            incident,
            candidates: Vec::new(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn update(
        &mut self,
        layout: &Layout,
        front: &[usize],
        extended: &[usize],
        gates: &[TwoQGate],
        dist: &[Vec<usize>],
        normalize: bool,
        heuristic: Heuristic,
    ) {
        for index in self.candidates.drain(..) {
            self.scores[index] = None;
            self.extended_scores[index] = 0.0;
        }
        let distance = |a: usize, b: usize| {
            let hops = dist[a][b];
            if hops == usize::MAX && matches!(heuristic, Heuristic::Routing(_)) {
                1e9
            } else {
                hops as f64
            }
        };
        let physical = |gate: usize| gates[gate].logical_qubits.map(|q| layout.l2p(q));
        for &gate in front {
            visit_deltas(&self.incident, physical(gate), distance, |index, delta| {
                if self.scores[index].is_none() {
                    self.candidates.push(index);
                }
                *self.scores[index].get_or_insert(0.0) += delta;
            });
        }
        let front_size = front.len().max(1) as f64;
        let extended_size = extended.len().max(1) as f64;
        match heuristic {
            Heuristic::Placement => {
                let weight = if normalize { 0.5 / extended_size } else { 0.5 };
                if normalize {
                    for &index in &self.candidates {
                        *self.scores[index].as_mut().unwrap() /= front_size;
                    }
                }
                // Placement adds each weighted change to the running total.
                // Preserve this order to keep floating-point ties stable.
                for &gate in extended {
                    visit_deltas(&self.incident, physical(gate), distance, |index, delta| {
                        if let Some(score) = &mut self.scores[index] {
                            *score += weight * delta;
                        }
                    });
                }
            }
            Heuristic::Routing(strategy) => {
                for &gate in extended {
                    visit_deltas(&self.incident, physical(gate), distance, |index, delta| {
                        if self.scores[index].is_some() {
                            self.extended_scores[index] += delta;
                        }
                    });
                }
                for &index in &self.candidates {
                    let front_delta = self.scores[index].as_mut().unwrap();
                    let mut extended_delta = self.extended_scores[index];
                    match strategy {
                        LookaheadStrategy::Static { weight } => {
                            if normalize {
                                *front_delta /= front_size;
                                extended_delta /= extended_size;
                            }
                            *front_delta += weight * extended_delta;
                        }
                        LookaheadStrategy::DynamicV2 if !extended.is_empty() => {
                            let scaled = extended_delta * (front_size / extended_size);
                            *front_delta = front_delta.max(scaled);
                        }
                        LookaheadStrategy::DynamicV2 => {}
                    }
                }
            }
        }
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = (f64, (usize, usize))> + '_ {
        self.candidates
            .iter()
            .map(|&index| (self.scores[index].unwrap(), self.edges[index]))
    }
}

#[inline]
fn visit_deltas(
    incident: &[Vec<(usize, usize)>],
    [a, b]: [usize; 2],
    distance: impl Fn(usize, usize) -> f64,
    mut add: impl FnMut(usize, f64),
) {
    let old = distance(a, b);
    for &(next, index) in &incident[a] {
        let new_b = if next == b { a } else { b };
        add(index, distance(next, new_b) - old);
    }
    for &(next, index) in &incident[b] {
        if next != a {
            add(index, distance(a, next) - old);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::{Circuit, GateType, Operation};
    use crate::transpiler::routing::build_gate_graph;

    #[test]
    fn edge_accumulation_preserves_per_candidate_scores_on_sparse_graphs() {
        let mut backend = Backend::new("sparse", 7);
        backend.set_coupling_map(
            [(0, 1), (1, 2), (1, 3), (3, 4), (5, 6)]
                .into_iter()
                .flat_map(|(a, b)| [(a, b), (b, a)]),
        );
        let distance = backend.shortest_path_matrix();
        let layout = Layout::from_l2p(vec![5, 3, 0, 2, 4, 6, 1], 7).unwrap();
        let mut circuit = Circuit::new(7, 0);
        for qubits in [[0, 1], [2, 4], [4, 6], [1, 2], [6, 0], [3, 4]] {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: qubits.to_vec(),
                params: Vec::new(),
            });
        }
        let (gates, _, _) = build_gate_graph(&circuit, false);
        let mut scratch = SwapScores::new(&backend);
        for (front, extended) in [(&[0, 1, 2][..], &[3, 4, 5][..]), (&[3, 4], &[])] {
            for policy in [
                Heuristic::Placement,
                Heuristic::Routing(LookaheadStrategy::Static { weight: 0.5 }),
                Heuristic::Routing(LookaheadStrategy::DynamicV2),
            ] {
                for normalize in [true, false] {
                    scratch.update(
                        &layout, front, extended, &gates, &distance, normalize, policy,
                    );
                    let mut expected = Vec::new();
                    for &(a, b) in &scratch.edges {
                        let positions =
                            |gate: usize| gates[gate].logical_qubits.map(|q| layout.l2p(q));
                        if !front
                            .iter()
                            .any(|&gate| positions(gate).iter().any(|&q| q == a || q == b))
                        {
                            continue;
                        }
                        let hops = |a: usize, b: usize| {
                            let d = distance[a][b];
                            if d == usize::MAX && matches!(policy, Heuristic::Routing(_)) {
                                1e9
                            } else {
                                d as f64
                            }
                        };
                        let delta = |gate: usize| {
                            let [p, q] = positions(gate);
                            if p != a && p != b && q != a && q != b {
                                return None;
                            }
                            let swap = |v| {
                                if v == a {
                                    b
                                } else if v == b {
                                    a
                                } else {
                                    v
                                }
                            };
                            Some(hops(swap(p), swap(q)) - hops(p, q))
                        };
                        let mut f = front
                            .iter()
                            .filter_map(|&g| delta(g))
                            .fold(0.0, |a, b| a + b);
                        let e_len = extended.len().max(1) as f64;
                        let f_len = front.len() as f64;
                        let score = match policy {
                            Heuristic::Placement => {
                                if normalize {
                                    f /= f_len;
                                }
                                let weight = if normalize { 0.5 / e_len } else { 0.5 };
                                extended
                                    .iter()
                                    .filter_map(|&g| delta(g))
                                    .fold(f, |a, b| a + b * weight)
                            }
                            Heuristic::Routing(LookaheadStrategy::Static { weight }) => {
                                let mut e = extended
                                    .iter()
                                    .filter_map(|&g| delta(g))
                                    .fold(0.0, |a, b| a + b);
                                if normalize {
                                    f /= f_len;
                                    e /= e_len;
                                }
                                f + weight * e
                            }
                            Heuristic::Routing(LookaheadStrategy::DynamicV2) => {
                                let e = extended
                                    .iter()
                                    .filter_map(|&g| delta(g))
                                    .fold(0.0, |a, b| a + b);
                                if extended.is_empty() {
                                    f
                                } else {
                                    f.max(e * (f_len / e_len))
                                }
                            }
                        };
                        expected.push(((a, b), score.to_bits()));
                    }
                    let mut actual: Vec<_> = scratch
                        .iter()
                        .map(|(s, edge)| (edge, s.to_bits()))
                        .collect();
                    actual.sort_unstable();
                    assert_eq!(actual, expected);
                }
            }
        }
    }
}
