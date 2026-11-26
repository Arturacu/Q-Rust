//! Partial matching on branching sparse targets. A finished block releases its two tokens.
use super::{blocks, cx, mapped, Route, MAX_ROUTE_OPS, MAX_WIRES};
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::collections::VecDeque;

struct Graph {
    neighbors: Vec<Vec<usize>>,
    distance: Vec<Vec<usize>>,
    edges: Vec<(usize, usize)>,
}

impl Graph {
    fn branching(backend: &Backend, n: usize) -> Option<Self> {
        if backend.num_qubits != n || !(4..=MAX_WIRES).contains(&n) {
            return None;
        }
        let mut neighbors = vec![Vec::new(); n];
        let mut edges = Vec::new();
        for a in 0..n {
            for b in a + 1..n {
                let forward = backend.has_directed_edge(a, b);
                if forward != backend.has_directed_edge(b, a) {
                    return None;
                }
                if forward {
                    neighbors[a].push(b);
                    neighbors[b].push(a);
                    edges.push((a, b));
                }
            }
        }
        if neighbors.iter().any(|v| v.is_empty() || v.len() > 3)
            || !neighbors.iter().any(|v| v.len() == 3)
        {
            return None;
        }
        let mut distance = Vec::with_capacity(n);
        for start in 0..n {
            let mut dist = vec![n; n];
            dist[start] = 0;
            let mut queue = VecDeque::from([start]);
            while let Some(p) = queue.pop_front() {
                for &q in &neighbors[p] {
                    if dist[q] == n {
                        dist[q] = dist[p] + 1;
                        queue.push_back(q);
                    }
                }
            }
            if dist.contains(&n) {
                return None;
            }
            distance.push(dist);
        }
        Some(Self {
            neighbors,
            distance,
            edges,
        })
    }
}

/// Distance reduction on an immutable future matching when the resident tokens exchange.
fn future_gain(
    partners: &[Option<usize>],
    pos: &[usize],
    distance: &[Vec<usize>],
    left: usize,
    right: usize,
    u: usize,
    v: usize,
) -> isize {
    if partners[left] == Some(right) {
        return 0;
    }
    let delta = |partner: Option<usize>, start: usize, end: usize| {
        partner.map_or(0, |q| {
            let site = pos[q];
            distance[start][site] as isize - distance[end][site] as isize
        })
    };
    delta(partners[left], u, v) + delta(partners[right], v, u)
}

struct Schedule {
    out: Circuit,
    pos: Vec<usize>,
    tokens: Vec<usize>,
    swaps: usize,
    swap_limit: usize,
}

impl Schedule {
    fn exchange<const EMIT: bool>(&mut self, u: usize, v: usize) -> Option<()> {
        if self.swaps >= self.swap_limit {
            return None;
        }
        let (a, b) = (self.tokens[u], self.tokens[v]);
        if EMIT {
            self.out.operations.extend([cx(u, v), cx(v, u), cx(u, v)]);
        }
        self.tokens.swap(u, v);
        self.pos[a] = v;
        self.pos[b] = u;
        self.swaps += 1;
        Some(())
    }

    fn layer<const EMIT: bool>(
        &mut self,
        input: &Circuit,
        graph: &Graph,
        blocks: &[super::Block],
        following: &[Vec<Option<usize>>],
    ) -> Option<()> {
        let n = self.pos.len();
        let mut owner = vec![None; n];
        for (i, block) in blocks.iter().enumerate() {
            let (a, b) = block.pair;
            if owner[a].is_some() || owner[b].is_some() {
                return None;
            }
            owner[a] = Some(i);
            owner[b] = Some(i);
        }
        let mut pending = vec![true; blocks.len()];
        let mut left = blocks.len();
        let mut since_finish = 0;
        let mut candidates = Vec::with_capacity(graph.edges.len());
        loop {
            for (i, block) in blocks.iter().enumerate() {
                let (a, b) = block.pair;
                if pending[i] && graph.distance[self.pos[a]][self.pos[b]] == 1 {
                    if EMIT {
                        for &op in &block.operations {
                            self.out
                                .operations
                                .push(mapped(&input.operations[op], &self.pos)?);
                        }
                    }
                    pending[i] = false;
                    left -= 1;
                    since_finish = 0;
                }
            }
            if left == 0 {
                return Some(());
            }
            if since_finish < 2 * n {
                candidates.clear();
                for &(u, v) in &graph.edges {
                    let mut gain = 0isize;
                    let mut active = [None; 2];
                    for (j, (s, t)) in [(u, v), (v, u)].into_iter().enumerate() {
                        let token = self.tokens[s];
                        let Some(i) = owner[token].filter(|&i| pending[i]) else {
                            continue;
                        };
                        let (a, b) = blocks[i].pair;
                        let target = self.pos[if token == a { b } else { a }];
                        gain +=
                            graph.distance[s][target] as isize - graph.distance[t][target] as isize;
                        active[j] = Some(i);
                    }
                    if gain > 0 {
                        let future: isize = following
                            .iter()
                            .enumerate()
                            .map(|(index, partners)| {
                                let weight = if index == 0 { 2 } else { 1 };
                                weight
                                    * future_gain(
                                        partners,
                                        &self.pos,
                                        &graph.distance,
                                        self.tokens[u],
                                        self.tokens[v],
                                        u,
                                        v,
                                    )
                            })
                            .sum();
                        candidates.push((-gain, -future, u, v, active));
                    }
                }
                // Reserve the incident pending pairs as well as the physical sites:
                // taking two individually beneficial moves on the same pair need not help.
                candidates.sort_unstable();
                let mut used = vec![false; n];
                let mut moved = vec![false; blocks.len()];
                let mut any = false;
                for &(_, _, u, v, active) in &candidates {
                    if used[u] || used[v] || active.iter().flatten().any(|&i| moved[i]) {
                        continue;
                    }
                    used[u] = true;
                    used[v] = true;
                    for i in active.into_iter().flatten() {
                        moved[i] = true;
                    }
                    self.exchange::<EMIT>(u, v)?;
                    any = true;
                }
                if any {
                    since_finish += 1;
                    continue;
                }
            }
            // Move the lower logical endpoint to adjacency. Distance drops at each
            // exchange and the selected block always completes at the next drain.
            let (_, block) = blocks
                .iter()
                .enumerate()
                .filter(|(i, _)| pending[*i])
                .min_by_key(|(i, block)| {
                    let (a, b) = block.pair;
                    (graph.distance[self.pos[a]][self.pos[b]], *i)
                })?;
            let (a, b) = block.pair;
            while graph.distance[self.pos[a]][self.pos[b]] > 1 {
                let (u, v) = (self.pos[a], self.pos[b]);
                let next = *graph.neighbors[u]
                    .iter()
                    .find(|&&s| graph.distance[s][v] + 1 == graph.distance[u][v])?;
                self.exchange::<EMIT>(u, next)?;
            }
        }
    }
}

fn schedule<const EMIT: bool>(
    circuit: &Circuit,
    graph: &Graph,
    input: &super::Program,
    initial: &[usize],
    next2: bool,
) -> Option<Schedule> {
    let n = circuit.num_qubits;
    let mut tokens = vec![n; n];
    for (logical, &physical) in initial.iter().enumerate() {
        let token = tokens.get_mut(physical)?;
        if *token != n {
            return None;
        }
        *token = logical;
    }
    if tokens.contains(&n) {
        return None;
    }
    let mut out = Circuit::new(n, circuit.num_cbits);
    out.custom_gates = circuit.custom_gates.clone();
    let mut state = Schedule {
        out,
        pos: initial.to_vec(),
        tokens,
        swaps: 0,
        swap_limit: MAX_ROUTE_OPS.checked_sub(circuit.operations.len())? / 3,
    };
    let future_partners: Vec<Vec<Option<usize>>> = if next2 {
        input
            .layers
            .iter()
            .map(|layer| {
                let mut partners = vec![None; n];
                for block in layer {
                    let (a, b) = block.pair;
                    partners[a] = Some(b);
                    partners[b] = Some(a);
                }
                partners
            })
            .collect()
    } else {
        Vec::new()
    };
    for (i, layer) in input.layers.iter().enumerate() {
        let following = if next2 {
            &future_partners[i + 1..(i + 3).min(future_partners.len())]
        } else {
            &[]
        };
        state.layer::<EMIT>(circuit, graph, layer, following)?;
    }
    if EMIT {
        for &idx in &input.tail {
            state
                .out
                .operations
                .push(mapped(&circuit.operations[idx], &state.pos)?);
        }
        debug_assert_eq!(
            state.out.operations.len(),
            circuit.operations.len() + 3 * state.swaps
        );
    }
    Some(state)
}

fn forward_route(
    circuit: &Circuit,
    graph: &Graph,
    program: &super::Program,
    initial: Vec<usize>,
    next2: bool,
) -> Option<Route> {
    let state = schedule::<true>(circuit, graph, program, &initial, next2)?;
    Some(Route {
        circuit: state.out,
        initial,
        final_map: state.pos,
        swaps: state.swaps,
        layers: program.layers.len(),
        witness: None,
    })
}

pub(in crate::transpiler) fn route(
    circuit: &Circuit,
    backend: &Backend,
    next2: bool,
) -> Option<Route> {
    let graph = Graph::branching(backend, circuit.num_qubits)?;
    let program = blocks(circuit)?;
    forward_route(
        circuit,
        &graph,
        &program,
        (0..circuit.num_qubits).collect(),
        next2,
    )
}

fn exact_adjoint(circuit: &Circuit) -> Option<Circuit> {
    let mut inverse = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    inverse.operations.reserve(circuit.operations.len());
    for op in circuit.operations.iter().rev() {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        match (name, qubits.as_slice(), params.as_slice()) {
            (GateType::CX, [_, _], []) => inverse.operations.push(op.clone()),
            (GateType::RX | GateType::RZ, [_], [angle]) if angle.is_finite() => {
                inverse.operations.push(Operation::Gate {
                    name: name.clone(),
                    qubits: qubits.clone(),
                    params: vec![-*angle],
                })
            }
            _ => return None,
        }
    }
    Some(inverse)
}

fn adjoint_placement(circuit: &Circuit, graph: &Graph, identity: &[usize]) -> Option<Vec<usize>> {
    let inverse = exact_adjoint(circuit)?;
    let program = blocks(&inverse)?;
    // This pass constructs a placement only. No adjoint operations are emitted into either forward route.
    Some(schedule::<false>(&inverse, graph, &program, identity, true)?.pos)
}

pub(in crate::transpiler) fn route_with_adjoint(
    circuit: &Circuit,
    backend: &Backend,
) -> Option<Route> {
    let graph = Graph::branching(backend, circuit.num_qubits)?;
    let program = blocks(circuit)?;
    let identity = forward_route(
        circuit,
        &graph,
        &program,
        (0..circuit.num_qubits).collect(),
        true,
    )?;
    let start = adjoint_placement(circuit, &graph, &identity.initial);
    Some(choose_initial_adjoint(
        circuit, &graph, &program, identity, start,
    ))
}

fn choose_initial_adjoint(
    circuit: &Circuit,
    graph: &Graph,
    program: &super::Program,
    identity: Route,
    proposal: Option<Vec<usize>>,
) -> Route {
    use crate::transpiler::candidate_selection::{output_cost, prefer_cost};
    let challenger = proposal
        .filter(|initial| *initial != identity.initial)
        .and_then(|start| forward_route(circuit, graph, program, start, true));
    if let Some(alternative) = challenger {
        if let (Some(cost), Some(incumbent)) = (
            output_cost(&alternative.circuit),
            output_cost(&identity.circuit),
        ) {
            if prefer_cost(cost, incumbent, incumbent) {
                return alternative;
            }
        }
    }
    identity
}

/// Start each new reverse traversal where the preceding forward traversal actually ended.
/// The backward operation stream proposes a placement only. The selected circuit always
/// comes from a fresh traversal of the original, unmodified operations.
pub(in crate::transpiler) fn route_with_iterative_adjoint(
    circuit: &Circuit,
    backend: &Backend,
) -> Option<(Route, crate::transpiler::report::AdjointRefinement)> {
    use crate::transpiler::candidate_selection::{output_cost, prefer_cost};
    use crate::transpiler::report::AdjointRefinement;

    const EXTRA_ROUNDS: usize = 2;
    let graph = Graph::branching(backend, circuit.num_qubits)?;
    let program = blocks(circuit)?;
    let identity = forward_route(
        circuit,
        &graph,
        &program,
        (0..circuit.num_qubits).collect(),
        true,
    )?;
    let mut stats = AdjointRefinement::default();
    let Some(inverse) = exact_adjoint(circuit) else {
        return Some((identity, stats));
    };
    let Some(inverse_program) = blocks(&inverse) else {
        return Some((identity, stats));
    };

    let reverse_from = |end: &[usize]| {
        schedule::<false>(&inverse, &graph, &inverse_program, end, true).map(|s| s.pos)
    };
    let first = reverse_from(&identity.initial);
    let mut seen_starts = vec![identity.initial.clone()];
    if let Some(start) = &first {
        seen_starts.push(start.clone());
    }
    let mut best = choose_initial_adjoint(circuit, &graph, &program, identity, first);
    let Some(baseline_cost) = output_cost(&best.circuit) else {
        return Some((best, stats));
    };
    let mut best_cost = baseline_cost;
    let mut forward_end = best.final_map.clone();
    for round in 1..=EXTRA_ROUNDS {
        stats.reverse_attempts += 1;
        let Some(start) = reverse_from(&forward_end) else {
            break;
        };
        if seen_starts.contains(&start) {
            break;
        }
        seen_starts.push(start.clone());
        let Some(forward) = forward_route(circuit, &graph, &program, start, true) else {
            break;
        };
        stats.completed_rounds += 1;
        forward_end.clone_from(&forward.final_map);
        if let Some(cost) = output_cost(&forward.circuit) {
            // Every eligible challenger is compared with the existing B route, kept as
            // an immutable reference even if a previous refinement won.
            if prefer_cost(cost, best_cost, baseline_cost) {
                best_cost = cost;
                best = forward;
                stats.selected_round = round;
            }
        }
    }
    Some((best, stats))
}

#[cfg(test)]
mod lookahead_tests {
    use super::future_gain;

    #[test]
    fn exchanging_future_partners_preserves_distance() {
        let distance = vec![vec![0, 1, 2], vec![1, 0, 1], vec![2, 1, 0]];
        let pos = [2, 0, 1];
        let partners = [Some(2), None, Some(0)];
        assert_eq!(future_gain(&partners, &pos, &distance, 2, 0, 1, 2), 0);
        assert_eq!(future_gain(&partners, &pos, &distance, 1, 2, 0, 1), -1);
    }
}

#[cfg(test)]
mod adjoint_tests {
    use super::*;
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary};
    use crate::transpiler::candidate_selection::output_cost;

    #[test]
    fn reversing_signed_rotations_preserves_controls_and_roundtrips_bits() {
        let mut circuit = Circuit::new(3, 0);
        let rotation = |name, q, x| Operation::Gate {
            name,
            qubits: vec![q],
            params: vec![x],
        };
        circuit.add_op(rotation(GateType::RX, 1, -0.0));
        circuit.add_op(cx(2, 0));
        circuit.add_op(rotation(GateType::RZ, 0, 0.375));
        let inverse = exact_adjoint(&circuit).unwrap();
        assert_eq!(inverse.operations[0], rotation(GateType::RZ, 0, -0.375));
        assert_eq!(inverse.operations[1], cx(2, 0));
        let sign = |op: &Operation| match op {
            Operation::Gate { params, .. } => params[0].to_bits(),
            _ => panic!("not a rotation"),
        };
        assert_eq!(sign(&inverse.operations[2]), 0.0_f64.to_bits());
        assert_eq!(
            sign(&exact_adjoint(&inverse).unwrap().operations[0]),
            (-0.0_f64).to_bits()
        );
        assert!(
            (circuit_to_unitary(&inverse) - circuit_to_unitary(&circuit).adjoint()).norm() < 1e-12
        );
    }

    #[test]
    fn adjoint_placement_and_nonidentity_forward_replay_preserve_the_operator() {
        let source = super::super::tests::example();
        let mut backend = Backend::new("star", 4);
        backend.set_coupling_map([(2, 0), (0, 2), (2, 1), (1, 2), (2, 3), (3, 2)]);
        let graph = Graph::branching(&backend, 4).unwrap();
        let identity = vec![0, 1, 2, 3];
        let program = blocks(&source).unwrap();
        let inv = exact_adjoint(&source).unwrap();
        let inv_program = blocks(&inv).unwrap();
        let start = adjoint_placement(&source, &graph, &identity).unwrap();
        let inverse_route =
            forward_route(&inv, &graph, &inv_program, identity.clone(), true).unwrap();
        assert_eq!(start, inverse_route.final_map);
        let baseline = route(&source, &backend, true).unwrap();
        let selected = route_with_adjoint(&source, &backend).unwrap();
        let base_cost = output_cost(&baseline.circuit).unwrap();
        let chosen = output_cost(&selected.circuit).unwrap();
        assert!(chosen.iter().zip(base_cost).all(|(a, b)| *a <= b));
        let derived = forward_route(&source, &graph, &program, start, true).unwrap();
        let arbitrary = forward_route(&source, &graph, &program, vec![2, 0, 3, 1], true).unwrap();
        let (refined, stats) = route_with_iterative_adjoint(&source, &backend).unwrap();
        assert!((1..=2).contains(&stats.reverse_attempts));
        assert!(
            stats.selected_round <= stats.completed_rounds
                && stats.completed_rounds <= stats.reverse_attempts
        );
        let refined_cost = output_cost(&refined.circuit).unwrap();
        assert!(refined_cost.iter().zip(chosen).all(|(a, b)| *a <= b));
        if stats.selected_round == 0 {
            assert_eq!(refined.circuit, selected.circuit);
            assert_eq!(refined.initial, selected.initial);
            assert_eq!(refined.final_map, selected.final_map);
        } else {
            assert!(refined_cost < chosen);
        }
        let reference = circuit_to_unitary(&source);
        for r in [arbitrary, derived, selected, refined] {
            let mapped = extract_logical_unitary(
                &circuit_to_unitary(&r.circuit),
                4,
                &r.initial,
                &r.final_map,
            );
            assert!((&reference - &mapped).norm() < 1e-12);
            let mut wrong = r.initial.clone();
            wrong.swap(0, 1);
            assert!(
                (&reference
                    - extract_logical_unitary(
                        &circuit_to_unitary(&r.circuit),
                        4,
                        &wrong,
                        &r.final_map
                    ))
                .norm()
                    > 1e-3
            );
        }
    }
}

impl Schedule {
    fn cost_layer<const EMIT: bool>(
        &mut self,
        input: &Circuit,
        graph: &Graph,
        blocks: &[super::Block],
        following: &[Vec<Option<usize>>],
        policy: usize,
    ) -> Option<()> {
        let n = self.pos.len();
        let mut owner = vec![None; n];
        for (i, block) in blocks.iter().enumerate() {
            let (a, b) = block.pair;
            if owner[a].is_some() || owner[b].is_some() {
                return None;
            }
            owner[a] = Some(i);
            owner[b] = Some(i);
        }
        let mut pending = vec![true; blocks.len()];
        let mut left = blocks.len();
        let mut since_finish = 0;
        let mut candidates = Vec::with_capacity(graph.edges.len());
        loop {
            for (i, block) in blocks.iter().enumerate() {
                let (a, b) = block.pair;
                if pending[i] && graph.distance[self.pos[a]][self.pos[b]] == 1 {
                    if EMIT {
                        for &op in &block.operations {
                            self.out
                                .operations
                                .push(mapped(&input.operations[op], &self.pos)?);
                        }
                    }
                    pending[i] = false;
                    left -= 1;
                    since_finish = 0;
                }
            }
            if left == 0 {
                return Some(());
            }
            if since_finish < 2 * n {
                candidates.clear();
                for &(u, v) in &graph.edges {
                    let mut gain = 0isize;
                    let mut active = [None; 2];
                    for (j, (s, t)) in [(u, v), (v, u)].into_iter().enumerate() {
                        let token = self.tokens[s];
                        let Some(i) = owner[token].filter(|&i| pending[i]) else {
                            continue;
                        };
                        let (a, b) = blocks[i].pair;
                        let target = self.pos[if token == a { b } else { a }];
                        gain +=
                            graph.distance[s][target] as isize - graph.distance[t][target] as isize;
                        active[j] = Some(i);
                    }
                    if gain > 0 {
                        let future: isize = following
                            .iter()
                            .enumerate()
                            .map(|(index, partners)| {
                                let weight = if index == 0 { 2 } else { 1 };
                                weight
                                    * future_gain(
                                        partners,
                                        &self.pos,
                                        &graph.distance,
                                        self.tokens[u],
                                        self.tokens[v],
                                        u,
                                        v,
                                    )
                            })
                            .sum();
                        candidates.push((-gain, -future, tie_key(u, v, policy)?, u, v, active));
                    }
                }
                // Reserve the incident pending pairs as well as the physical sites:
                // taking two individually beneficial moves on the same pair need not help.
                candidates.sort_unstable();
                let mut used = vec![false; n];
                let mut moved = vec![false; blocks.len()];
                let mut any = false;
                for &(_, _, _, u, v, active) in &candidates {
                    if used[u] || used[v] || active.iter().flatten().any(|&i| moved[i]) {
                        continue;
                    }
                    used[u] = true;
                    used[v] = true;
                    for i in active.into_iter().flatten() {
                        moved[i] = true;
                    }
                    self.exchange::<EMIT>(u, v)?;
                    any = true;
                }
                if any {
                    since_finish += 1;
                    continue;
                }
            }
            // Move the lower logical endpoint to adjacency. Distance drops at each
            // exchange and the selected block always completes at the next drain.
            let (_, block) = blocks
                .iter()
                .enumerate()
                .filter(|(i, _)| pending[*i])
                .min_by_key(|(i, block)| {
                    let (a, b) = block.pair;
                    (graph.distance[self.pos[a]][self.pos[b]], *i)
                })?;
            let (a, b) = block.pair;
            while graph.distance[self.pos[a]][self.pos[b]] > 1 {
                let (u, v) = (self.pos[a], self.pos[b]);
                let next = *graph.neighbors[u]
                    .iter()
                    .find(|&&s| graph.distance[s][v] + 1 == graph.distance[u][v])?;
                self.exchange::<EMIT>(u, next)?;
            }
        }
    }
}
// Each ordering is applied only after the parent's current and future gains are tied.
fn tie_key(u: usize, v: usize, policy: usize) -> Option<u64> {
    let edge = ((u as u64) << 32) | v as u64;
    match policy {
        0 => Some(edge),
        1 => Some(!edge),
        2 | 3 => {
            // Fixed published SplitMix64 constants. Collisions fall back to (u,v).
            let salt = if policy == 2 { 0 } else { 1 };
            let mut z = edge.wrapping_add(salt).wrapping_add(0x9e3779b97f4a7c15);
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            Some(z ^ (z >> 31))
        }
        _ => None,
    }
}

// At a clean layer boundary, disjoint pairs require distance-1 reductions before
// they can execute. One exchange reduces at most two such distances, each by one.
fn matching_bound(graph: &Graph, pos: &[usize], layer: Option<&Vec<super::Block>>) -> usize {
    let mut sum = 0;
    let mut max_one = 0;
    if let Some(nodes) = layer {
        for block in nodes {
            let (a, b) = block.pair;
            let debt = graph.distance[pos[a]][pos[b]] - 1;
            sum += debt;
            max_one = max_one.max(debt);
        }
    }
    max_one.max(sum.div_ceil(2))
}

fn segment<const EMIT: bool>(
    s: &mut Schedule,
    c: &Circuit,
    g: &Graph,
    p: &super::Program,
    f: &[Vec<Option<usize>>],
    range: std::ops::Range<usize>,
    policy: usize,
) -> Option<()> {
    for i in range {
        s.cost_layer::<EMIT>(c, g, &p.layers[i], &f[i + 1..(i + 3).min(f.len())], policy)?;
    }
    Some(())
}

/// Each lane is rerouted from the same initial layout supplied by the parent router.
fn cost_lane(
    circuit: &Circuit,
    graph: &Graph,
    p: &super::Program,
    future: &[Vec<Option<usize>>],
    initial: &[usize],
    policy: usize,
) -> Option<Route> {
    let n = circuit.num_qubits;
    if initial.len() != n || policy > 4 {
        return None;
    }
    let mut tokens = vec![n; n];
    for (q, &site) in initial.iter().enumerate() {
        if site >= n || tokens[site] != n {
            return None;
        }
        tokens[site] = q;
    }
    let mut blank = Circuit::new(n, circuit.num_cbits);
    blank.custom_gates = circuit.custom_gates.clone();
    let mut state = Schedule {
        out: blank,
        tokens,
        pos: initial.to_vec(),
        swaps: 0,
        swap_limit: MAX_ROUTE_OPS.checked_sub(circuit.operations.len())? / 3,
    };
    if policy < 4 {
        segment::<true>(
            &mut state,
            circuit,
            graph,
            p,
            future,
            0..p.layers.len(),
            policy,
        )?;
    } else {
        for i in (0..p.layers.len()).step_by(2) {
            let end = (i + 2).min(p.layers.len());
            let mut winner = None;
            for order in 0..4 {
                let mut trial = Schedule {
                    out: Circuit::new(n, circuit.num_cbits),
                    tokens: state.tokens.clone(),
                    pos: state.pos.clone(),
                    swaps: state.swaps,
                    swap_limit: state.swap_limit,
                };
                segment::<false>(&mut trial, circuit, graph, p, future, i..end, order)?;
                let used = trial.swaps - state.swaps;
                let lower = matching_bound(graph, &trial.pos, p.layers.get(end));
                let score = (used + lower, used, order);
                if winner.as_ref().map_or(true, |(best, _, _)| score < *best) {
                    winner = Some((score, trial.pos, trial.tokens));
                }
            }
            let ((_, used, order), pos, tokens) = winner?;
            let before = state.swaps;
            segment::<true>(&mut state, circuit, graph, p, future, i..end, order)?;
            if state.swaps != before + used || state.pos != pos || state.tokens != tokens {
                return None;
            }
        }
    }
    for &idx in &p.tail {
        state
            .out
            .operations
            .push(mapped(&circuit.operations[idx], &state.pos)?);
    }
    if state.out.operations.len() != circuit.operations.len() + 3 * state.swaps {
        return None;
    }
    Some(Route {
        circuit: state.out,
        initial: initial.to_vec(),
        final_map: state.pos,
        swaps: state.swaps,
        layers: p.layers.len(),
        witness: None,
    })
}

pub(in crate::transpiler) fn swap_cost_alternative(
    circuit: &Circuit,
    backend: &Backend,
    incumbent: &Route,
    stats: &mut crate::transpiler::report::SwapCostSearch,
) -> Option<Route> {
    use crate::transpiler::candidate_selection::output_cost;
    let graph = Graph::branching(backend, circuit.num_qubits)?;
    let p = blocks(circuit)?;
    stats.attempted = true;
    let reference = output_cost(&incumbent.circuit)?;
    let mut best_key = (incumbent.swaps, reference[2], reference[1], 0usize);
    let mut best = None;
    let future: Vec<_> = p
        .layers
        .iter()
        .map(|layer| {
            let mut v = vec![None; circuit.num_qubits];
            for b in layer {
                let (x, y) = b.pair;
                v[x] = Some(y);
                v[y] = Some(x);
            }
            v
        })
        .collect();
    for policy in 1..=4 {
        let Some(route) = cost_lane(circuit, &graph, &p, &future, &incumbent.initial, policy)
        else {
            continue;
        };
        let Some(cost) = output_cost(&route.circuit) else {
            continue;
        };
        stats.completed += 1;
        let key = (route.swaps, cost[2], cost[1], policy);
        if cost[1] <= reference[1] && cost[2] <= reference[2] && key < best_key {
            best_key = key;
            best = Some(route);
        }
    }
    if stats.completed != 4 {
        return None;
    }
    stats.raw_policy = best_key.3;
    best
}

const BEAM_WIDTH: usize = 6;
const SEGMENT: usize = 2;
const SEARCH_BUDGET: std::time::Duration = std::time::Duration::from_secs(2);

struct CarriedState {
    pos: Vec<usize>,
    tokens: Vec<usize>,
    swaps: usize,
    history: Vec<usize>,
    next_lower_bound: usize,
}

impl CarriedState {
    fn schedule(&self, circuit: &Circuit, swap_limit: usize) -> Schedule {
        Schedule {
            out: Circuit::new(circuit.num_qubits, circuit.num_cbits),
            pos: self.pos.clone(),
            tokens: self.tokens.clone(),
            swaps: self.swaps,
            swap_limit,
        }
    }

    fn rank(&self) -> (usize, usize, &[usize]) {
        (
            self.swaps + self.next_lower_bound,
            self.swaps,
            &self.history,
        )
    }
}

fn carried_finalists(
    circuit: &Circuit,
    graph: &Graph,
    program: &super::Program,
    future: &[Vec<Option<usize>>],
    initial: &[usize],
    deadline: std::time::Instant,
) -> Option<(Vec<CarriedState>, usize, Vec<usize>)> {
    let mut tokens = vec![circuit.num_qubits; circuit.num_qubits];
    for (logical, &physical) in initial.iter().enumerate() {
        tokens[physical] = logical;
    }
    let swap_limit = MAX_ROUTE_OPS.checked_sub(circuit.operations.len())? / 3;
    let mut active = vec![CarriedState {
        pos: initial.to_vec(),
        tokens,
        swaps: 0,
        history: Vec::new(),
        next_lower_bound: 0,
    }];
    let mut evaluated = 0;
    let mut retained = Vec::new();
    for first in (0..program.layers.len()).step_by(SEGMENT) {
        let end = (first + SEGMENT).min(program.layers.len());
        let mut next = Vec::with_capacity(4 * active.len());
        for node in &active {
            for policy in 0..4 {
                if std::time::Instant::now() >= deadline {
                    return None;
                }
                let mut trial = node.schedule(circuit, swap_limit);
                segment::<false>(
                    &mut trial,
                    circuit,
                    graph,
                    program,
                    future,
                    first..end,
                    policy,
                )?;
                let bound = matching_bound(graph, &trial.pos, program.layers.get(end));
                let mut history = node.history.clone();
                history.push(policy);
                next.push(CarriedState {
                    pos: trial.pos,
                    tokens: trial.tokens,
                    swaps: trial.swaps,
                    history,
                    next_lower_bound: bound,
                });
                evaluated += 1;
            }
        }
        next.sort_unstable_by(|a, b| a.rank().cmp(&b.rank()));
        active.clear();
        for state in next {
            if active.iter().all(|old| old.pos != state.pos) {
                active.push(state);
                if active.len() == BEAM_WIDTH {
                    break;
                }
            }
        }
        retained.push(active.len());
    }
    (std::time::Instant::now() < deadline).then_some((active, evaluated, retained))
}

fn replay_carried(
    circuit: &Circuit,
    graph: &Graph,
    program: &super::Program,
    future: &[Vec<Option<usize>>],
    initial: &[usize],
    state: &CarriedState,
    deadline: std::time::Instant,
) -> Option<Route> {
    let mut tokens = vec![circuit.num_qubits; circuit.num_qubits];
    for (logical, &physical) in initial.iter().enumerate() {
        tokens[physical] = logical;
    }
    let start = CarriedState {
        pos: initial.to_vec(),
        tokens,
        swaps: 0,
        history: Vec::new(),
        next_lower_bound: 0,
    };
    let mut output = start.schedule(
        circuit,
        MAX_ROUTE_OPS.checked_sub(circuit.operations.len())? / 3,
    );
    output.out.custom_gates = circuit.custom_gates.clone();
    for (first, &policy) in (0..program.layers.len())
        .step_by(SEGMENT)
        .zip(&state.history)
    {
        if std::time::Instant::now() >= deadline {
            return None;
        }
        let end = (first + SEGMENT).min(program.layers.len());
        segment::<true>(
            &mut output,
            circuit,
            graph,
            program,
            future,
            first..end,
            policy,
        )?;
    }
    if output.pos != state.pos || output.tokens != state.tokens || output.swaps != state.swaps {
        return None;
    }
    for &id in &program.tail {
        output
            .out
            .operations
            .push(mapped(&circuit.operations[id], &output.pos)?);
    }
    if output.out.operations.len() != circuit.operations.len() + 3 * output.swaps {
        return None;
    }
    Some(Route {
        circuit: output.out,
        initial: initial.to_vec(),
        final_map: output.pos,
        swaps: output.swaps,
        layers: program.layers.len(),
        witness: None,
    })
}

/// Extra search relative to the actual protected raw winner, which the caller
/// has already constructed. The original native portfolio is compared separately.
pub(in crate::transpiler) fn carried_alternative(
    circuit: &Circuit,
    backend: &Backend,
    incumbent: &Route,
    stats: &mut crate::transpiler::report::CarriedBeamSearch,
    mut transfer: Option<&mut TransferRawProbe>,
) -> Option<Route> {
    use crate::transpiler::candidate_selection::output_cost;
    use std::time::Instant;
    let deadline = Instant::now() + SEARCH_BUDGET;
    stats.attempted = true;
    let completed = (|| {
        let graph = Graph::branching(backend, circuit.num_qubits)?;
        let program = blocks(circuit)?;
        let initial = &incumbent.initial;
        let n = circuit.num_qubits;
        let mut seen = vec![false; n];
        if initial.len() != n
            || !initial
                .iter()
                .all(|&p| p < n && !std::mem::replace(&mut seen[p], true))
        {
            return None;
        }
        let baseline = output_cost(&incumbent.circuit)?;
        if let Some(t) = transfer.as_deref_mut() {
            t.baseline = Some(baseline);
        }
        let future: Vec<_> = program
            .layers
            .iter()
            .map(|layer| {
                let mut partners = vec![None; n];
                for block in layer {
                    let (a, b) = block.pair;
                    partners[a] = Some(b);
                    partners[b] = Some(a);
                }
                partners
            })
            .collect();
        let (nodes, evaluated, _retained) =
            carried_finalists(circuit, &graph, &program, &future, initial, deadline)?;
        let count = nodes.len();
        let mut winner = None;
        let mut best_key = None;
        let mut raw_rank = None;
        for (i, node) in nodes.into_iter().enumerate() {
            if Instant::now() >= deadline {
                return None;
            }
            let candidate =
                replay_carried(circuit, &graph, &program, &future, initial, &node, deadline)?;
            let cost = output_cost(&candidate.circuit)?;
            if let Some(t) = transfer.as_deref_mut() {
                t.record(
                    &node,
                    cost,
                    candidate.swaps < incumbent.swaps
                        && cost[1] <= baseline[1]
                        && cost[2] <= baseline[2],
                );
            }
            let key = (candidate.swaps, cost[2], cost[1], node.history);
            if candidate.swaps < incumbent.swaps
                && cost[1] <= baseline[1]
                && cost[2] <= baseline[2]
                && best_key.as_ref().map_or(true, |best| &key < best)
            {
                best_key = Some(key);
                raw_rank = Some(i);
                winner = Some(candidate);
            }
        }
        Some((winner, evaluated, count, raw_rank, best_key))
    })();
    if Instant::now() >= deadline {
        stats.timed_out = true;
        return None;
    }
    let (winner, evaluated, count, rank, key) = completed?;
    stats.completed = true;
    stats.transitions = evaluated;
    stats.finalists = count;
    stats.raw_rank = rank;
    if let Some((_, _, _, history)) = key {
        stats.history = history;
    }
    winner
}

/// Small snapshots of the exact six finalists already evaluated by the ordinary
/// raw search. Keep positions and policies, not another copy of each circuit.
#[derive(Default)]
pub(in crate::transpiler) struct TransferRawProbe {
    baseline: Option<[usize; 3]>,
    finalists: Vec<(CarriedState, [usize; 3], bool)>,
}

impl TransferRawProbe {
    fn record(&mut self, node: &CarriedState, cost: [usize; 3], originally_eligible: bool) {
        self.finalists.push((
            CarriedState {
                pos: node.pos.clone(),
                tokens: node.tokens.clone(),
                swaps: node.swaps,
                history: node.history.clone(),
                next_lower_bound: node.next_lower_bound,
            },
            cost,
            originally_eligible,
        ));
    }

    fn transfer_key(
        reference: [usize; 3],
        cost: [usize; 3],
        originally_eligible: bool,
        policy: &[usize],
        rank: usize,
    ) -> Option<(usize, usize, usize, &[usize], usize)> {
        let extra = cost[1].checked_sub(reference[1])?;
        (!originally_eligible
            && cost[0] < reference[0]
            && cost[2] < reference[2]
            && extra > 0
            && extra <= reference[1] / 200)
            .then_some((extra, cost[0], cost[2], policy, rank))
    }

    pub(in crate::transpiler) fn materialize(
        self,
        circuit: &Circuit,
        backend: &Backend,
        initial: &[usize],
        beam: &crate::transpiler::report::CarriedBeamSearch,
        stats: &mut crate::transpiler::report::NativeDepthTransfer,
    ) -> Option<Route> {
        use crate::transpiler::candidate_selection::output_cost;
        use std::time::Instant;
        stats.attempted = true;
        if !beam.completed || self.finalists.len() != beam.finalists {
            return None;
        }
        let reference = match beam.raw_rank {
            Some(i) => self.finalists.get(i)?.1,
            None => self.baseline?,
        };
        stats.screened = true;
        stats.raw_reference = Some(reference);
        let mut eligible = self
            .finalists
            .iter()
            .enumerate()
            .filter_map(|(i, (node, cost, old))| {
                Self::transfer_key(reference, *cost, *old, &node.history, i)
                    .map(|key| (key, node, *cost))
            })
            .collect::<Vec<_>>();
        stats.eligible = eligible.len();
        let ((_, _, _, _, rank), node, cost) = eligible.drain(..).min_by(|a, b| a.0.cmp(&b.0))?;
        stats.rank = Some(rank);
        stats.history.clone_from(&node.history);
        stats.raw_challenger = Some(cost);
        let deadline = Instant::now() + SEARCH_BUDGET;
        let attempt = (|| {
            let graph = Graph::branching(backend, circuit.num_qubits)?;
            let program = blocks(circuit)?;
            let future = program
                .layers
                .iter()
                .map(|layer| {
                    let mut partners = vec![None; circuit.num_qubits];
                    for block in layer {
                        let (a, b) = block.pair;
                        partners[a] = Some(b);
                        partners[b] = Some(a);
                    }
                    partners
                })
                .collect::<Vec<_>>();
            let route =
                replay_carried(circuit, &graph, &program, &future, initial, node, deadline)?;
            (output_cost(&route.circuit)? == cost).then_some(route)
        })();
        if Instant::now() >= deadline {
            stats.timed_out = true;
            return None;
        }
        stats.replayed = attempt.is_some();
        attempt
    }
}

#[cfg(test)]
mod transfer_screen_tests {
    use super::TransferRawProbe as T;
    #[test]
    fn incremental_depth_is_positive_bounded_and_both_cnot_measures_strict() {
        let r = [900, 1000, 600];
        let h = &[3, 1][..];
        assert!(T::transfer_key(r, [899, 1001, 599], false, h, 2).is_some());
        assert!(T::transfer_key(r, [880, 1005, 590], false, h, 2).is_some());
        for c in [
            [899, 999, 599],
            [899, 1000, 599],
            [899, 1006, 599],
            [900, 1001, 599],
            [899, 1001, 600],
        ] {
            assert!(T::transfer_key(r, c, false, h, 2).is_none());
        }
        assert!(T::transfer_key(r, [899, 1001, 599], true, h, 2).is_none());
        let first = T::transfer_key(r, [899, 1001, 599], false, h, 3).unwrap();
        let more = T::transfer_key(r, [860, 1002, 550], false, h, 0).unwrap();
        assert!(first < more);
    }
}
