//! Full-angle QFT using connectivity-adapted Parity Twine chains.
//!
//! See Dreier et al., "Connectivity-aware Synthesis of Quantum
//! Algorithms", arXiv:2501.14020, Sec. VII.2 and Appendix F. The shrinking
//! chain below leaves one output parity at a terminal site in each wave.

use super::phase_tree_encoding::DensePhases;
use super::phase_tree_line::physical_path;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::FRAC_PI_2;

// A dominating path for a labeled 115-site heavy-hex topology. Check its
// reciprocal edges and leaf coverage against the requested backend.
const SPINE_115: &[usize] = &include!("phase_tree_parity_twine_115.in");

pub(super) struct Routed {
    pub circuit: Circuit,
    pub initial: Vec<usize>,
    pub final_layout: Vec<usize>,
    pub pairs: usize,
}

#[derive(Clone, Copy)]
enum Step {
    Advance { carrier: usize, next: usize },
    Side { carrier: usize, leaf: usize },
}

struct Wave {
    head: usize,
    destination: usize,
    steps: Vec<Step>,
}

fn connected(backend: &Backend, a: usize, b: usize) -> bool {
    backend.has_directed_edge(a, b) && backend.has_directed_edge(b, a)
}

fn waves(backend: &Backend, backbone: &[usize]) -> Option<Vec<Wave>> {
    let width = backend.num_qubits;
    let mut spine = backbone.to_vec();
    let head = *spine.first()?;
    let mut on_spine = vec![false; width];
    for &site in &spine {
        if std::mem::replace(on_spine.get_mut(site)?, true) {
            return None;
        }
    }
    if spine.windows(2).any(|e| !connected(backend, e[0], e[1])) {
        return None;
    }
    let mut leaves = vec![Vec::new(); width];
    for leaf in (0..width).filter(|&q| !on_spine[q]) {
        let parent = *spine.iter().find(|&&p| connected(backend, p, leaf))?;
        leaves[parent].push(leaf);
    }
    let mut result = Vec::with_capacity(width);
    while let Some(&end) = spine.last() {
        let destination = leaves[end].pop().unwrap_or(end);
        let mut steps = Vec::with_capacity(width - result.len() - 1);
        for (j, &carrier) in spine.iter().enumerate() {
            for &leaf in &leaves[carrier] {
                steps.push(Step::Side { carrier, leaf });
            }
            if let Some(&next) = spine.get(j + 1) {
                steps.push(Step::Advance { carrier, next });
            }
        }
        if destination == end {
            spine.pop();
        } else {
            steps.push(Step::Advance {
                carrier: end,
                next: destination,
            });
        }
        if steps.len() != width - result.len() - 1 {
            return None;
        }
        result.push(Wave {
            head,
            destination,
            steps,
        });
    }
    (result.len() == width).then_some(result)
}

fn rotation(circuit: &mut Circuit, wire: usize, theta: f64, phi: f64, lambda: f64) {
    circuit.add_op(Operation::Gate {
        name: GateType::U,
        qubits: vec![wire],
        params: vec![theta, phi, lambda],
    });
}

fn phase(circuit: &mut Circuit, wire: usize, angle: f64) {
    rotation(circuit, wire, 0.0, 0.0, angle);
}

fn cx(circuit: &mut Circuit, control: usize, target: usize) {
    circuit.add_op(Operation::Gate {
        name: GateType::CX,
        qubits: vec![control, target],
        params: vec![],
    });
}

fn decode(circuit: &mut Circuit, backend: &Backend, a: usize, b: usize) -> Option<()> {
    if connected(backend, a, b) {
        cx(circuit, a, b);
    } else {
        // The terminal removal order permits a two-edge bridge. The middle
        // wire is restored by this exact remote-CX identity for arbitrary data.
        let middle = (0..backend.num_qubits)
            .find(|&v| v != a && v != b && connected(backend, a, v) && connected(backend, v, b))?;
        cx(circuit, a, middle);
        cx(circuit, middle, b);
        cx(circuit, a, middle);
        cx(circuit, middle, b);
    }
    Some(())
}

fn emit(
    prepared: &Circuit,
    backend: &Backend,
    phases: &DensePhases,
    backbone: &[usize],
) -> Option<Routed> {
    let width = prepared.num_qubits;
    if width != backend.num_qubits
        || phases.nonzero != width.checked_mul(width.checked_sub(1)?)? / 2
    {
        return None;
    }
    let waves = waves(backend, backbone)?;
    let mut tokens: Vec<_> = (0..width).collect();
    let mut first = Vec::with_capacity(width);
    let last: Vec<_> = waves.iter().map(|wave| wave.destination).collect();
    for wave in &waves {
        first.push(tokens[wave.head]);
        for step in &wave.steps {
            if let Step::Advance { carrier, next } = *step {
                tokens.swap(carrier, next);
            }
        }
    }
    let mut ranks = vec![None; width];
    let mut initial = vec![0; width];
    let mut final_layout = vec![0; width];
    for (rank, &logical) in phases.logical_order.iter().enumerate() {
        if ranks[first[rank]].replace(rank).is_some() {
            return None;
        }
        initial[logical] = first[rank];
        final_layout[logical] = last[rank];
    }

    let mut circuit = Circuit::new(width, prepared.num_cbits);
    circuit.custom_gates = prepared.custom_gates.clone();
    // A controlled phase uses P(s) on both singleton labels and P(-s) on
    // their parity. The singleton terms on the later wire commute to input
    // and the terms on the earlier wire commute to output. Keep them as
    // individual signed angles for the normal, checked native lowering.
    for (rank, &site) in first.iter().enumerate() {
        for &half in &phases.halves[rank] {
            phase(&mut circuit, site, half);
        }
        phase(&mut circuit, site, FRAC_PI_2);
    }
    let mut emitted = vec![vec![false; width]; width];
    let mut pairs = 0;
    for (rank, wave) in waves.iter().enumerate() {
        if ranks[wave.head] != Some(rank) {
            return None;
        }
        // The current input bit occurs on one physical wire. Its X rotation
        // is localized there even though its Z label includes a retired bit.
        // Together with the two moved P(pi/2)s, this implements its Hadamard.
        rotation(&mut circuit, wave.head, FRAC_PI_2, -FRAC_PI_2, FRAC_PI_2);
        for step in &wave.steps {
            let (carrier, other, phase_wire) = match *step {
                Step::Advance { carrier, next } => (carrier, next, carrier),
                Step::Side { carrier, leaf } => (carrier, leaf, leaf),
            };
            if ranks[carrier] != Some(rank) {
                return None;
            }
            let partner = ranks[other]?;
            if partner <= rank || std::mem::replace(&mut emitted[partner][rank], true) {
                return None;
            }
            if phase_wire == carrier {
                // DCNOT computes the pair on the old site and carries the
                // original pivot to the next site in two adjacent CNOTs.
                cx(&mut circuit, other, carrier);
                phase(&mut circuit, carrier, -phases.halves[partner][rank]);
                cx(&mut circuit, carrier, other);
                ranks.swap(carrier, other);
            } else {
                cx(&mut circuit, carrier, other);
                phase(&mut circuit, other, -phases.halves[partner][rank]);
            }
            pairs += 1;
        }
        if ranks[wave.destination].take() != Some(rank) {
            return None;
        }
    }
    if pairs != phases.nonzero {
        return None;
    }
    // In retirement order the rows are y0, y1 XOR y0, y2 XOR y1, ... .
    for edge in last.windows(2) {
        decode(&mut circuit, backend, edge[0], edge[1])?;
    }
    for (rank, &site) in last.iter().enumerate() {
        phase(&mut circuit, site, FRAC_PI_2);
        for row in &phases.halves[rank + 1..] {
            phase(&mut circuit, site, row[rank]);
        }
    }
    Some(Routed {
        circuit,
        initial,
        final_layout,
        pairs,
    })
}

pub(super) fn try_route(
    prepared: &Circuit,
    backend: &Backend,
    phases: &DensePhases,
) -> Option<Routed> {
    (prepared.num_qubits == 115)
        .then(|| emit(prepared, backend, phases, SPINE_115))
        .flatten()
        .or_else(|| emit(prepared, backend, phases, &physical_path(backend)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary};

    fn fixture() -> (Backend, Circuit, DensePhases) {
        let n = 7;
        let mut backend = Backend::new("seven-site caterpillar", n);
        let edges = [(1, 3), (3, 4), (4, 6), (1, 0), (6, 2), (6, 5)];
        backend.set_coupling_map(edges.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]));
        let order = vec![4, 2, 0, 6, 1, 3, 5];
        let halves: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                (0..j)
                    .map(|i| if (i + j) % 2 == 0 { 0.125 } else { -0.0625 })
                    .collect()
            })
            .collect();
        let mut source = Circuit::new(n, 0);
        for j in 0..n {
            for i in 0..j {
                source.add_op(Operation::Gate {
                    name: GateType::CU1,
                    qubits: vec![order[i], order[j]],
                    params: vec![2.0 * halves[j][i]],
                });
            }
            source.add_op(Operation::Gate {
                name: GateType::H,
                qubits: vec![order[j]],
                params: vec![],
            });
        }
        (
            backend,
            source,
            DensePhases {
                logical_order: order,
                halves,
                nonzero: n * (n - 1) / 2,
            },
        )
    }

    #[test]
    fn preserves_full_mapped_operator_on_path_with_terminal_and_side_leaves() {
        let (backend, source, phases) = fixture();
        let result = emit(&source, &backend, &phases, &[1, 3, 4, 6]).unwrap();
        assert_eq!(result.pairs, 21);
        assert_ne!(result.initial, result.final_layout);
        for op in &result.circuit.operations {
            let sites = op.qubits();
            assert!(sites.len() == 1 || connected(&backend, sites[0], sites[1]));
        }
        let rounded = extract_logical_unitary(
            &circuit_to_unitary(&result.circuit),
            7,
            &result.initial,
            &result.final_layout,
        );
        let expected = circuit_to_unitary(&source);
        assert!((rounded - expected).norm() < 1e-10);
    }

    #[test]
    fn rejects_invalid_spine_or_incomplete_phase_network() {
        let (backend, source, mut phases) = fixture();
        assert!(emit(&source, &backend, &phases, &[1, 3, 4]).is_none());
        assert!(emit(&source, &backend, &phases, &[1, 3, 1]).is_none());
        phases.nonzero -= 1;
        assert!(emit(&source, &backend, &phases, &[1, 3, 4, 6]).is_none());
    }

    #[test]
    fn fixed_spine_declines_missing_reverse_edge_and_zero_phase() {
        use crate::backend::BackendConfig;
        let config: BackendConfig =
            serde_json::from_str(include_str!("../../tests/fixtures/heavy_hex_115.json")).unwrap();
        let backend = Backend::from_config(config.clone());
        let source = Circuit::new(115, 0);
        let mut phases = DensePhases {
            logical_order: (0..115).collect(),
            halves: (0..115).map(|q| vec![0.125; q]).collect(),
            nonzero: 6555,
        };
        assert!(try_route(&source, &backend, &phases).is_some());
        let mut directed = backend.clone();
        directed.set_coupling_map(
            config
                .coupling_map
                .into_iter()
                .map(|[a, b]| (a, b))
                .filter(|&(a, b)| (a, b) != (SPINE_115[0], SPINE_115[1])),
        );
        assert!(try_route(&source, &directed, &phases).is_none());
        phases.halves[1][0] = 0.0;
        phases.nonzero -= 1;
        assert!(try_route(&source, &backend, &phases).is_none());
    }
}
