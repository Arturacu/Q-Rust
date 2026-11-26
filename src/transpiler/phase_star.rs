//! Exact tree routing for diagonal-unitary phase estimation.
//!
//! Recognition concerns the gate sequence, not an assumed input state. The
//! target may be entangled with the counting register. Every parity fanout is
//! uncomputed, including dirty intermediate wires, before the next local gate.

use super::encoded_swaps::EncodedSwapRecognitionPass;
use super::optimization::ExtractOutputPermutationPass;
use super::pass::Pass;
use super::phase_gadgets::recover_controlled_phases;
use super::phase_tree::{component_tree, connecting_tree, emit_star, tree_cx_count};
use super::phase_tree_encoding::Admission;
use super::property_set::PropertySet;
use super::TranspilerConfig;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{FRAC_PI_2, PI};

fn marker(op: &Operation) -> Option<(usize, bool)> {
    let Operation::Gate {
        name,
        qubits,
        params,
    } = op
    else {
        return None;
    };
    let &[q] = qubits.as_slice() else { return None };
    match (name, params.as_slice()) {
        (GateType::H, []) => Some((q, false)),
        (GateType::X, []) => Some((q, true)),
        (GateType::U, &[a, b, c]) if b == 0.0 && c == PI => {
            if a == FRAC_PI_2 {
                Some((q, false))
            } else if a == PI {
                Some((q, true))
            } else {
                None
            }
        }
        _ => None,
    }
}

fn phase(op: &Operation) -> Option<(usize, f64)> {
    let Operation::Gate {
        name: GateType::U,
        qubits,
        params,
    } = op
    else {
        return None;
    };
    let (&[q], &[a, b, c]) = (qubits.as_slice(), params.as_slice()) else {
        return None;
    };
    if a != 0.0 {
        return None;
    }
    let angle = if b == 0.0 {
        c
    } else if c == 0.0 {
        b
    } else {
        return None;
    };
    angle.is_finite().then_some((q, angle))
}

/// Reject ordinary Fourier transforms and general variational circuits before
/// allocating the shell-recovery tables. This accepts only explicit H/X or
/// their exact U spellings, pure phase gates, and the two-qubit source alphabet.
fn possible_source(circuit: &Circuit) -> bool {
    let n = circuit.num_qubits;
    if n < 4 {
        return false;
    }
    let mut hadamards = 0;
    let mut xs = 0;
    for op in &circuit.operations {
        if let Some((_, x)) = marker(op) {
            if x {
                xs += 1
            } else {
                hadamards += 1
            }
        } else if phase(op).is_none()
            && !matches!(
                op,
                Operation::Gate {
                    name: GateType::CX | GateType::CU1 | GateType::SWAP,
                    ..
                }
            )
        {
            return false;
        }
    }
    xs == 1 && hadamards == 2 * (n - 1)
}

struct Shape {
    target: usize,
    first_inverse: usize,
    phases: usize,
    inverse_order: Vec<usize>,
    ordered: Circuit,
}

/// One initialized target; two Hadamards on each counting wire. Target phases
/// precede the inverse transform. Each counting pair occurs exactly once,
/// between its two second Hadamards. Angles remain arbitrary signed operands.
fn shape(circuit: &Circuit) -> Option<Shape> {
    let n = circuit.num_qubits;
    let mut target = None;
    let mut local: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, op) in circuit.operations.iter().enumerate() {
        if let Some((q, x)) = marker(op) {
            if x && target.replace(q).is_some() {
                return None;
            }
            local[q].push(i);
        } else if !matches!(
            op,
            Operation::Gate {
                name: GateType::CU1,
                ..
            }
        ) {
            return None;
        }
    }
    let target = target?;
    if local[target].len() != 1
        || local
            .iter()
            .enumerate()
            .any(|(q, p)| q != target && p.len() != 2)
    {
        return None;
    }
    let mut initial: Vec<_> = local.iter().map(|p| p[0]).collect();
    initial.sort_unstable();
    let mut inverse: Vec<_> = local
        .iter()
        .enumerate()
        .filter(|&(q, _)| q != target)
        .map(|(q, p)| (p[1], q))
        .collect();
    inverse.sort_unstable();
    let mut target_seen = vec![false; n];
    let mut target_phases = Vec::new();
    let mut stars = vec![Vec::new(); n];
    let mut pairs = std::collections::HashSet::new();
    let mut phases = 0;
    for (i, op) in circuit.operations.iter().enumerate() {
        let Operation::Gate {
            name: GateType::CU1,
            qubits,
            params,
        } = op
        else {
            continue;
        };
        let (&[a, b], &[theta]) = (qubits.as_slice(), params.as_slice()) else {
            return None;
        };
        let half = theta * 0.5;
        if a == b
            || !theta.is_finite()
            || theta.abs() > PI
            || half + half != theta
            || i <= local[a][0]
            || i <= local[b][0]
        {
            return None;
        }
        phases += usize::from(theta != 0.0);
        if a == target || b == target {
            let q = if a == target { b } else { a };
            if i >= local[q][1] || std::mem::replace(&mut target_seen[q], true) {
                return None;
            }
            target_phases.push(i);
        } else {
            let (early, late) = (local[a][1].min(local[b][1]), local[a][1].max(local[b][1]));
            if !(early < i && i < late && pairs.insert((a.min(b), a.max(b)))) {
                return None;
            }
            let later = if local[a][1] > local[b][1] { a } else { b };
            stars[later].push(i);
        }
    }
    let m = n - 1;
    if !target_seen.iter().any(|&v| v) || pairs.len() != m.checked_mul(m - 1)? / 2 {
        return None;
    }
    // A diagonal phase can cross another phase and a local gate on a disjoint
    // wire. The constraints above prove that these moves cross no touching H/X.
    let mut ordered = Circuit::new(n, circuit.num_cbits);
    ordered.custom_gates = circuit.custom_gates.clone();
    for i in initial {
        ordered.add_op(circuit.operations[i].clone())
    }
    for i in target_phases {
        ordered.add_op(circuit.operations[i].clone())
    }
    let first_inverse = ordered.operations.len();
    let inverse_order = inverse.iter().map(|&(_, q)| q).collect();
    for (marker, q) in inverse {
        for &i in &stars[q] {
            ordered.add_op(circuit.operations[i].clone())
        }
        ordered.add_op(circuit.operations[marker].clone());
    }
    Some(Shape {
        target,
        first_inverse,
        phases,
        inverse_order,
        ordered,
    })
}

fn route(
    prepared: &Circuit,
    backend: &Backend,
    shape: &Shape,
    physical_target: usize,
    capture: bool,
) -> Option<(Circuit, Vec<super::report::PhaseStarStep>)> {
    route_with_connector_budget(prepared, backend, shape, physical_target, capture, &mut 0)
}

/// Only used after the original identity and connected-prefix routes reject.
/// Exact-zero phases can turn a growing prefix into a disconnected sliding
/// window. A bounded connector search may join its active components more
/// cheaply than the root's shortest-path tree, without changing any phase.
fn route_with_connector_budget(
    prepared: &Circuit,
    backend: &Backend,
    shape: &Shape,
    physical_target: usize,
    capture: bool,
    searches_left: &mut usize,
) -> Option<(Circuit, Vec<super::report::PhaseStarStep>)> {
    let n = prepared.num_qubits;
    let neighbors: Vec<_> = (0..n)
        .map(|q| {
            let mut ns = backend.neighbors(q);
            ns.sort_unstable();
            ns.dedup();
            ns
        })
        .collect();
    // This exact route emits directed CXs. Other backends keep the ordinary
    // pipeline, including its existing direction-repair decisions.
    if neighbors
        .iter()
        .enumerate()
        .any(|(q, ns)| ns.iter().any(|&v| !backend.has_directed_edge(v, q)))
    {
        return None;
    }
    let mut output = Circuit::new(n, prepared.num_cbits);
    output.custom_gates = prepared.custom_gates.clone();
    let mut at = 0;
    let mut count = 0usize;
    let mut steps = Vec::new();
    while at < prepared.operations.len() {
        if marker(&prepared.operations[at]).is_some() {
            output.add_op(prepared.operations[at].clone());
            at += 1;
            continue;
        }
        let start = at;
        while matches!(
            prepared.operations.get(at),
            Some(Operation::Gate {
                name: GateType::CU1,
                ..
            })
        ) {
            at += 1
        }
        if at == start {
            return None;
        }
        let pivot = if start < shape.first_inverse {
            physical_target
        } else {
            marker(prepared.operations.get(at)?)?.0
        };
        let mut active = vec![false; n];
        active[pivot] = true;
        let mut phases = Vec::new();
        for op in &prepared.operations[start..at] {
            let Operation::Gate { qubits, params, .. } = op else {
                return None;
            };
            let partner = if qubits[0] == pivot {
                qubits[1]
            } else if qubits[1] == pivot {
                qubits[0]
            } else {
                return None;
            };
            if params[0] != 0.0 {
                phases.push((partner, params[0] * 0.5));
                active[partner] = true
            }
        }
        if phases.is_empty() {
            continue;
        }
        let mut tree = connecting_tree(&neighbors, pivot, &active)?;
        if *searches_left > 0 && tree.len() > phases.len() {
            if let Some(alternative) = component_tree(&neighbors, pivot, &active, searches_left) {
                if tree_cx_count(&alternative, pivot) < tree_cx_count(&tree, pivot) {
                    tree = alternative;
                }
            }
        }
        count = count.checked_add(tree_cx_count(&tree, pivot))?;
        // Use the same four-CX-per-nonzero-phase ceiling as dense tree routing.
        // Reject a sparse target star whose connectors consume that allowance.
        if count > 4usize.checked_mul(shape.phases)? {
            return None;
        }
        let output_start = output.operations.len();
        emit_star(&mut output, pivot, &phases, &tree);
        if capture {
            steps.push(super::report::PhaseStarStep {
                source_start: start,
                source_end: at,
                output_start,
                output_end: output.operations.len(),
                pivot,
                halves: phases,
                tree,
            });
        }
    }
    Some((output, steps))
}

fn connected_prefix_layout(backend: &Backend, shape: &Shape) -> Option<Vec<usize>> {
    let n = backend.num_qubits;
    let mut visited = vec![false; n];
    let mut physical = vec![0];
    visited[0] = true;
    let mut cursor = 0;
    while cursor < physical.len() {
        let mut neighbors = backend.neighbors(physical[cursor]);
        neighbors.sort_unstable();
        neighbors.dedup();
        for q in neighbors {
            if !visited[q] {
                visited[q] = true;
                physical.push(q);
            }
        }
        cursor += 1;
    }
    if physical.len() != n {
        return None;
    }
    let mut layout = vec![0; n];
    for (logical, site) in shape
        .inverse_order
        .iter()
        .copied()
        .chain(std::iter::once(shape.target))
        .zip(physical)
    {
        layout[logical] = site;
    }
    Some(layout)
}

pub(super) fn try_admit(source: &Circuit, config: &TranspilerConfig) -> Option<Admission> {
    let backend = config.backend.as_ref()?;
    if !config.recover_phase_gadgets
        || !config.encoded_swap_recognition
        || !config.routing_search.elide_output_permutations
        || source.num_qubits != backend.num_qubits
        || !possible_source(source)
    {
        return None;
    }
    super::validate_circuit_structure(source).ok()?;
    let recovered = recover_controlled_phases(source, phase);
    let (recovered, count) = recovered.as_ref().map_or((source, 0), |(c, n)| (c, *n));
    let mut prefix_properties = PropertySet::new();
    let named = EncodedSwapRecognitionPass.run(recovered, &mut prefix_properties);
    let mut route_properties = PropertySet::new();
    let prepared = ExtractOutputPermutationPass.run(&named, &mut route_properties);
    let description = shape(&prepared)?;
    let identity: Vec<_> = (0..source.num_qubits).collect();
    let direct = route(
        &description.ordered,
        backend,
        &description,
        description.target,
        config.capture_phase_recovery,
    );
    // Preserve every previously admitted identity route. Only a rejected
    // construction tries a connected-prefix placement. Every prefix of a BFS
    // traversal is connected. Dense inverse-transform stars then need no
    // inactive connector merely because physical labels are interleaved;
    // exact-zero phases can leave holes, handled by the bounded final retry.
    let (placed, layout, routed, steps) = if let Some((routed, steps)) = direct {
        (description.ordered.clone(), identity, routed, steps)
    } else {
        let layout = connected_prefix_layout(backend, &description)?;
        let mut placed = description.ordered.clone();
        for op in &mut placed.operations {
            let Operation::Gate { qubits, .. } = op else {
                return None;
            };
            for q in qubits {
                *q = layout[*q];
            }
        }
        let (routed, steps) = route(
            &placed,
            backend,
            &description,
            layout[description.target],
            config.capture_phase_recovery,
        )
        .or_else(|| {
            // Charge worst-case vertex/edge visits for every extra BFS. One
            // finite allowance is shared across all stars in this retry.
            let graph_size = (0..backend.num_qubits).fold(backend.num_qubits, |sum, q| {
                sum.saturating_add(backend.neighbors(q).len())
            });
            let mut searches_left = 1_000_000 / graph_size.max(1);
            route_with_connector_budget(
                &placed,
                backend,
                &description,
                layout[description.target],
                config.capture_phase_recovery,
                &mut searches_left,
            )
        })?;
        (placed, layout, routed, steps)
    };
    route_properties.insert("initial_layout", layout.clone());
    route_properties.insert("final_layout", layout.clone());
    route_properties.insert("swaps_inserted", 0usize);
    route_properties.insert("layout_route_evaluations", 0usize);
    route_properties.insert("phase_tree_selected", true);
    route_properties.insert("phase_estimation_star_selected", true);
    for key in [
        "phase_gadgets_recovered",
        "phase_gadgets_recovered_z_core",
        "controlled_phases_recovered",
    ] {
        prefix_properties.insert(key, count);
    }
    prefix_properties.insert("phase_gadgets_recovered_x_core", 0usize);
    if config.capture_phase_recovery {
        prefix_properties.insert("phase_recovery_output_qasm", recovered.to_qasm(None));
        prefix_properties.insert(
            "phase_estimation_star_witness",
            super::report::PhaseStarWitness {
                recovered_qasm: recovered.to_qasm(None),
                prepared_qasm: prepared.to_qasm(None),
                ordered_qasm: description.ordered.to_qasm(None),
                placed_qasm: placed.to_qasm(None),
                initial_layout: layout.clone(),
                final_layout_before_permutation: layout,
                routed_qasm: routed.to_qasm(None),
                target: description.target,
                logical_output_permutation: route_properties
                    .get::<Vec<usize>>("logical_output_permutation")
                    .cloned()
                    .unwrap_or_else(|| (0..source.num_qubits).collect()),
                steps,
            },
        );
    }
    Some(Admission {
        optimized: named,
        prefix_properties,
        routed,
        route_properties,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary};
    use crate::transpiler::{transpile, transpile_with_report};

    fn gate(name: GateType, qs: &[usize], ps: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: qs.to_vec(),
            params: ps.to_vec(),
        }
    }

    fn witness(n: usize, encoded: bool, reverse: bool) -> Circuit {
        let target = n - 1;
        let mut source = Circuit::new(n, 0);
        source.add_op(gate(GateType::X, &[target], &[]));
        for q in 0..target {
            source.add_op(gate(GateType::H, &[q], &[]))
        }
        // Arbitrary signed phases, including an omitted zero target phase.
        for q in 0..target - 1 {
            let theta = (q as f64 - 1.25) / 4.0;
            source.add_op(gate(GateType::CU1, &[target, q], &[theta]));
        }
        if reverse {
            for q in 0..target / 2 {
                source.add_op(gate(GateType::SWAP, &[q, target - 1 - q], &[]))
            }
        }
        for q in 0..target {
            for earlier in 0..q {
                let angle = -((2 * q + earlier + 1) as f64) / 32.0;
                source.add_op(gate(GateType::CU1, &[q, earlier], &[angle]));
            }
            source.add_op(gate(GateType::H, &[q], &[]));
        }
        if !encoded {
            return source;
        }
        encode(source)
    }

    fn encode(source: Circuit) -> Circuit {
        let mut out = Circuit::new(source.num_qubits, source.num_cbits);
        for op in source.operations {
            let Operation::Gate {
                name,
                qubits: q,
                params: p,
            } = &op
            else {
                unreachable!()
            };
            match name {
                GateType::CU1 => {
                    let s = p[0] / 2.0;
                    out.add_op(gate(GateType::U, &[q[0]], &[0.0, 0.0, s]));
                    out.add_op(gate(GateType::CX, q, &[]));
                    out.add_op(gate(GateType::U, &[q[1]], &[0.0, 0.0, -s]));
                    out.add_op(gate(GateType::CX, q, &[]));
                    out.add_op(gate(GateType::U, &[q[1]], &[0.0, 0.0, s]));
                }
                GateType::H => out.add_op(gate(GateType::U, q, &[FRAC_PI_2, 0.0, PI])),
                GateType::X => out.add_op(gate(GateType::U, q, &[PI, 0.0, PI])),
                GateType::SWAP => {
                    out.add_op(gate(GateType::CX, q, &[]));
                    out.add_op(gate(GateType::CX, &[q[1], q[0]], &[]));
                    out.add_op(gate(GateType::CX, q, &[]));
                }
                _ => unreachable!(),
            }
        }
        out
    }

    fn config(backend: Backend) -> TranspilerConfig {
        TranspilerConfig::builder()
            .optimization_level(3)
            .backend(backend)
            .target_basis(["u", "cx"])
            .phase_tree_routing(true)
            .phase_tree_skip_numeric_blocks(true)
            .build()
    }

    fn mapped_operator(output: &Circuit, input: &Circuit, initial: &[usize], final_map: &[usize]) {
        let actual = extract_logical_unitary(
            &circuit_to_unitary(output),
            input.num_qubits,
            initial,
            final_map,
        );
        let expected = circuit_to_unitary(input);
        let overlap: num_complex::Complex64 = expected
            .iter()
            .zip(actual.iter())
            .map(|(a, b)| a.conj() * b)
            .sum();
        let scalar = overlap / overlap.norm();
        let residual = (actual - expected * scalar).norm();
        assert!(residual < 1e-10, "full-operator residual {residual}");
    }

    #[test]
    fn signed_phase_estimation_preserves_every_input_and_intermediate_bit() {
        for n in [4, 5, 6] {
            for encoded in [false, true] {
                for reverse in [false, true] {
                    let source = witness(n, encoded, reverse);
                    let cfg = config(Backend::linear(n));
                    let admitted = try_admit(&source, &cfg).expect("phase-estimation shape");
                    let identity: Vec<_> = (0..n).collect();
                    let permutation = admitted
                        .route_properties
                        .get::<Vec<usize>>("logical_output_permutation")
                        .unwrap_or(&identity);
                    mapped_operator(&admitted.routed, &source, &identity, permutation);
                    for op in &admitted.routed.operations {
                        let qs = op.qubits();
                        assert!(
                            qs.len() == 1
                                || cfg
                                    .backend
                                    .as_ref()
                                    .unwrap()
                                    .has_directed_edge(qs[0], qs[1])
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn reject_non_qpe_missing_pairs_and_nonlocal_target_operations() {
        let cfg = config(Backend::linear(5));
        let source = witness(5, false, false);
        let mut missing = source.clone();
        let pair = missing.operations.iter().position(|op| matches!(op, Operation::Gate { name: GateType::CU1, qubits, .. } if !qubits.contains(&4))).unwrap();
        missing.operations.remove(pair);
        assert!(try_admit(&missing, &cfg).is_none());
        let mut duplicate = source.clone();
        duplicate
            .operations
            .insert(pair, source.operations[pair].clone());
        assert!(try_admit(&duplicate, &cfg).is_none());
        let mut target_flip = source.clone();
        target_flip
            .operations
            .insert(pair, gate(GateType::X, &[4], &[]));
        assert!(try_admit(&target_flip, &cfg).is_none());
        let mut barrier = source.clone();
        barrier
            .operations
            .insert(pair, Operation::Barrier { qubits: vec![0, 1] });
        assert!(try_admit(&barrier, &cfg).is_none());
        let mut qft = source.clone();
        qft.operations.remove(0);
        assert!(try_admit(&qft, &cfg).is_none());
        let mut bad_angle = source.clone();
        if let Operation::Gate { params, .. } = &mut bad_angle.operations[pair] {
            params[0] = f64::from_bits(1)
        }
        assert!(try_admit(&bad_angle, &cfg).is_none());
        let mut wrong_gate = source.clone();
        wrong_gate.operations[pair] = gate(GateType::CX, &[1, 0], &[]);
        assert!(try_admit(&wrong_gate, &cfg).is_none());
        let mut disabled = cfg.clone();
        disabled.recover_phase_gadgets = false;
        assert!(try_admit(&source, &disabled).is_none());
    }

    #[test]
    fn wire_local_constraints_accept_disjoint_marker_and_phase_interleaving() {
        let ordered = witness(5, false, false);
        let mut source = ordered.clone();
        // Delay a preparation H across interactions on other wires.
        let prep = source.operations.remove(4);
        source.operations.insert(6, prep);
        // Delay a target phase past the inverse H on another counting wire.
        let phase = source
            .operations
            .iter()
            .position(|op| {
                matches!(op,
            Operation::Gate { name: GateType::CU1, qubits, .. } if qubits == &[4, 2])
            })
            .unwrap();
        let target_phase = source.operations.remove(phase);
        let h0 = source
            .operations
            .iter()
            .enumerate()
            .filter(|(_, op)| {
                matches!(op,
            Operation::Gate { name: GateType::H, qubits, .. } if qubits == &[0])
            })
            .nth(1)
            .unwrap()
            .0;
        source.operations.insert(h0 + 1, target_phase);
        // Advance a later inverse star's phase across a disjoint H, making
        // one contiguous diagonal run contain two distinct pivots.
        let phase = source
            .operations
            .iter()
            .position(|op| {
                matches!(op,
            Operation::Gate { name: GateType::CU1, qubits, .. } if qubits == &[2, 0])
            })
            .unwrap();
        let later_phase = source.operations.remove(phase);
        let h1 = source
            .operations
            .iter()
            .enumerate()
            .filter(|(_, op)| {
                matches!(op,
            Operation::Gate { name: GateType::H, qubits, .. } if qubits == &[1])
            })
            .nth(1)
            .unwrap()
            .0;
        source.operations.insert(h1, later_phase);
        let cfg = config(Backend::linear(5));
        let admitted = try_admit(&source, &cfg).unwrap();
        let identity: Vec<_> = (0..5).collect();
        mapped_operator(&admitted.routed, &source, &identity, &identity);
        assert!((circuit_to_unitary(&source) - circuit_to_unitary(&ordered)).norm() < 1e-12);
        // A phase may not cross its own inverse H.
        let index = source
            .operations
            .iter()
            .position(|op| {
                matches!(op,
            Operation::Gate { name: GateType::CU1, qubits, .. } if qubits == &[4, 2])
            })
            .unwrap();
        let touching = source.operations.remove(index);
        source.operations.push(touching);
        assert!(try_admit(&source, &cfg).is_none());
    }

    #[test]
    fn capture_is_observational_and_records_exact_primitive_boundaries() {
        let source = witness(5, true, true);
        let mut cfg = config(Backend::linear(5));
        let plain = transpile_with_report(&source, Some(cfg.clone())).unwrap();
        cfg.capture_phase_recovery = true;
        let captured = transpile_with_report(&source, Some(cfg)).unwrap();
        assert_eq!(plain.0, captured.0);
        assert!(plain.1.phase_estimation_star_witness.is_none());
        let w = captured.1.phase_estimation_star_witness.unwrap();
        assert_eq!(w.target, 4);
        assert_eq!(w.steps.len(), 4);
        let parse = |s: &str| crate::parser::parse_qasm(s).unwrap();
        let raw = parse(&w.routed_qasm);
        let canonical = parse(&w.ordered_qasm);
        for step in w.steps {
            assert!(step.source_start < step.source_end && step.output_start < step.output_end);
            assert!(canonical.operations[step.source_start..step.source_end]
                .iter()
                .all(|op| matches!(
                    op,
                    Operation::Gate {
                        name: GateType::CU1,
                        ..
                    }
                )));
            let cx = raw.operations[step.output_start..step.output_end]
                .iter()
                .filter(|op| {
                    matches!(
                        op,
                        Operation::Gate {
                            name: GateType::CX,
                            ..
                        }
                    )
                })
                .count();
            assert_eq!(cx, tree_cx_count(&step.tree, step.pivot));
        }
    }

    #[test]
    fn directional_disconnected_and_spare_targets_fall_back() {
        let source = witness(5, false, false);
        assert!(try_admit(&source, &config(Backend::linear(6))).is_none());
        let mut directed = Backend::linear(5);
        directed.set_coupling_map((0..4).map(|q| (q, q + 1)));
        assert!(try_admit(&source, &config(directed)).is_none());
        let mut disconnected = Backend::linear(5);
        disconnected.set_coupling_map([(0, 1), (1, 0), (1, 2), (2, 1), (3, 4), (4, 3)]);
        assert!(try_admit(&source, &config(disconnected)).is_none());
    }

    #[test]
    fn connected_prefix_placement_admits_interleaved_physical_labels_and_decodes_both_maps() {
        let path = [0, 1, 2, 4, 5, 3];
        let mut backend = Backend::linear(6);
        backend.set_coupling_map(path.windows(2).flat_map(|p| [(p[0], p[1]), (p[1], p[0])]));
        let named = witness(6, false, false);
        let description = shape(&named).unwrap();
        assert!(route(
            &description.ordered,
            &backend,
            &description,
            description.target,
            false
        )
        .is_none());
        let mut cfg = config(backend);
        cfg.capture_phase_recovery = true;
        for encoded in [false, true] {
            for reverse in [false, true] {
                let source = witness(6, encoded, reverse);
                let admitted = try_admit(&source, &cfg).unwrap();
                let initial = admitted
                    .route_properties
                    .get::<Vec<usize>>("initial_layout")
                    .unwrap();
                let identity: Vec<_> = (0..6).collect();
                let source_permutation = admitted
                    .route_properties
                    .get::<Vec<usize>>("logical_output_permutation")
                    .unwrap_or(&identity);
                let final_map: Vec<_> = source_permutation.iter().map(|&q| initial[q]).collect();
                mapped_operator(&admitted.routed, &source, initial, &final_map);
                let w = admitted
                    .prefix_properties
                    .get::<super::super::report::PhaseStarWitness>("phase_estimation_star_witness")
                    .unwrap();
                assert_eq!(&w.initial_layout, initial);
                assert_eq!(w.initial_layout, w.final_layout_before_permutation);
                let parse = |s: &str| crate::parser::parse_qasm(s).unwrap();
                let mut expected = parse(&w.ordered_qasm);
                for op in &mut expected.operations {
                    let Operation::Gate { qubits, .. } = op else {
                        unreachable!()
                    };
                    for q in qubits {
                        *q = initial[*q];
                    }
                }
                assert_eq!(parse(&w.placed_qasm), expected);
                let (native, report) = transpile_with_report(&source, Some(cfg.clone())).unwrap();
                assert!(report.phase_tree_selected);
                assert_eq!(report.initial_layout.as_ref(), Some(initial));
                assert_eq!(report.final_layout.as_ref(), Some(&final_map));
                mapped_operator(&native, &source, initial, &final_map);
                if !reverse {
                    assert_ne!(initial, &identity);
                    let wrong = extract_logical_unitary(
                        &circuit_to_unitary(&admitted.routed),
                        6,
                        &identity,
                        &identity,
                    );
                    assert!((wrong - circuit_to_unitary(&source)).norm() > 1.0);
                }
            }
        }
    }

    #[test]
    fn exact_zero_phase_windows_use_bounded_connectors_without_relaxing_the_cap() {
        let links = [(1, 0), (2, 1), (3, 0), (3, 2), (4, 1), (5, 1), (5, 4)];
        let mut backend = Backend::new("sparse-qpe", 6);
        backend.set_coupling_map(links.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]));
        let mut source = Circuit::new(6, 0);
        source.add_op(gate(GateType::X, &[0], &[]));
        for q in 1..6 {
            source.add_op(gate(GateType::H, &[q], &[]));
        }
        source.add_op(gate(GateType::CU1, &[0, 2], &[0.23]));
        for q in 1..6 {
            for p in 1..q {
                let angle = match (q, p) {
                    (5, 3) => -0.31,
                    (5, 4) => 0.53,
                    _ => 0.0,
                };
                source.add_op(gate(GateType::CU1, &[q, p], &[angle]));
            }
            source.add_op(gate(GateType::H, &[q], &[]));
        }
        let description = shape(&source).unwrap();
        assert_eq!(description.phases, 3);
        assert!(route(&description.ordered, &backend, &description, 0, false).is_none());
        let layout = connected_prefix_layout(&backend, &description).unwrap();
        let mut placed = description.ordered.clone();
        for op in &mut placed.operations {
            let Operation::Gate { qubits, .. } = op else {
                unreachable!()
            };
            for q in qubits {
                *q = layout[*q];
            }
        }
        // The old BFS-placement construction needs 16 CX, above the unchanged
        // 4 * 3 allowance. A single extra search cannot finish the repair.
        assert!(route(&placed, &backend, &description, layout[0], false).is_none());
        for allowance in [0, 1] {
            let mut remaining = allowance;
            assert!(route_with_connector_budget(
                &placed,
                &backend,
                &description,
                layout[0],
                false,
                &mut remaining
            )
            .is_none());
            assert!(remaining <= allowance);
        }
        let mut remaining = 20;
        let (raw, steps) = route_with_connector_budget(
            &placed,
            &backend,
            &description,
            layout[0],
            true,
            &mut remaining,
        )
        .unwrap();
        assert!(remaining < 20);
        let cx = raw
            .operations
            .iter()
            .filter(|op| {
                matches!(
                    op,
                    Operation::Gate {
                        name: GateType::CX,
                        ..
                    }
                )
            })
            .count();
        assert_eq!(cx, 12);
        assert_eq!(steps.iter().map(|step| step.halves.len()).sum::<usize>(), 3);
        mapped_operator(&raw, &source, &layout, &layout);
        let mut cfg = config(backend);
        cfg.capture_phase_recovery = true;
        for input in [source.clone(), encode(source.clone())] {
            let (native, report) = transpile_with_report(&input, Some(cfg.clone())).unwrap();
            assert!(report.phase_tree_selected);
            assert_eq!(report.initial_layout.as_ref(), Some(&layout));
            assert_eq!(report.final_layout.as_ref(), Some(&layout));
            mapped_operator(&native, &input, &layout, &layout);
            let witness = report.phase_estimation_star_witness.unwrap();
            assert_eq!(
                witness
                    .steps
                    .iter()
                    .map(|step| step.halves.len())
                    .sum::<usize>(),
                3
            );
        }

        // Zero detection is exact: a tiny signed operand stays in the raw
        // phase ledger, independently of the later native numerical policy.
        let mut tiny = source;
        let op = tiny
            .operations
            .iter_mut()
            .find(|op| {
                matches!(op,
                    Operation::Gate { name: GateType::CU1, qubits, .. } if qubits == &[5, 2]
                )
            })
            .unwrap();
        if let Operation::Gate { params, .. } = op {
            params[0] = -1e-30;
        }
        let admitted = try_admit(&tiny, &cfg).unwrap();
        let witness = admitted
            .prefix_properties
            .get::<super::super::report::PhaseStarWitness>("phase_estimation_star_witness")
            .unwrap();
        assert!(witness
            .steps
            .iter()
            .flat_map(|step| &step.halves)
            .any(|&(_, half)| half == -0.5e-30));
    }

    #[test]
    fn public_entry_points_share_admission_and_compose_readout_maps() {
        let mut source = witness(5, true, true);
        source.num_cbits = 2;
        source.add_op(Operation::Measure { qubit: 0, cbit: 1 });
        source.add_op(Operation::Measure { qubit: 3, cbit: 0 });
        let mut cfg = config(Backend::linear(5));
        cfg.profile_passes = true;
        let (out, report) = transpile_with_report(&source, Some(cfg.clone())).unwrap();
        assert!(report.phase_tree_selected);
        assert!(report
            .pass_diagnostics
            .iter()
            .any(|d| d.output.stage == "QpePhaseStarAdmission"));
        assert!(!report
            .pass_diagnostics
            .iter()
            .any(|d| d.output.stage.contains("BeamSabre")));
        assert_eq!(out, transpile(&source, Some(cfg)).unwrap());
        let final_map = report.final_layout.as_ref().unwrap();
        assert!(
            matches!(out.operations[out.operations.len()-2], Operation::Measure { qubit, cbit: 1 } if qubit == final_map[0])
        );
        assert!(
            matches!(out.operations[out.operations.len()-1], Operation::Measure { qubit, cbit: 0 } if qubit == final_map[3])
        );
    }
}
