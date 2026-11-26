//! Transactional tree routing for a dense phase network in the RX/RY/RZ/CX basis.
//! CU1 and H are structural markers only. Before lowering we restore the input
//! rotations, including the scalar of every RZ shell and the exact RX/RY operands.

use super::encoded_swaps::EncodedSwapRecognitionPass;
use super::optimization::ExtractOutputPermutationPass;
use super::pass::Pass;
use super::phase_gadgets::recover_controlled_phases;
use super::property_set::PropertySet;
use super::{phase_tree, TranspilerConfig};
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{FRAC_PI_2, PI};

pub(super) struct Admission {
    pub optimized: Circuit,
    pub prefix_properties: PropertySet,
    pub routed: Circuit,
    pub route_properties: PropertySet,
}

fn rz(op: &Operation) -> Option<(usize, f64)> {
    match op {
        Operation::Gate {
            name: GateType::RZ,
            qubits,
            params,
        } => match (&qubits[..], &params[..]) {
            (&[wire], &[angle]) if angle.is_finite() => Some((wire, angle)),
            _ => None,
        },
        _ => None,
    }
}

pub(super) fn local_rotation(name: GateType, q: usize, angle: f64) -> Operation {
    Operation::Gate {
        name,
        qubits: vec![q],
        params: vec![angle],
    }
}

// Exactly one local gate group on each wire. No interaction may lie between
// its RY and RX. A SWAP must be terminal on both touched wires. Gates on
// disjoint wires may be interleaved. The public entry point validated arities.
fn local_markers(canonical: &Circuit) -> Option<Circuit> {
    let width = canonical.num_qubits;
    let mut pending = vec![false; width];
    let mut complete = vec![false; width];
    let mut swapped = vec![false; width];
    let mut marked = Circuit::new(width, canonical.num_cbits);
    marked.custom_gates = canonical.custom_gates.clone();
    for op in &canonical.operations {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        if qubits.iter().any(|&q| swapped[q]) {
            return None;
        }
        match (name, &qubits[..], &params[..]) {
            (GateType::RY, &[q], &[angle]) if angle == FRAC_PI_2 && !complete[q] && !pending[q] => {
                pending[q] = true;
            }
            (GateType::RX, &[q], &[angle]) if angle == PI && pending[q] => {
                pending[q] = false;
                complete[q] = true;
                marked.add_op(Operation::Gate {
                    name: GateType::H,
                    qubits: vec![q],
                    params: vec![],
                });
            }
            (GateType::CU1, &[a, b], &[_]) if !pending[a] && !pending[b] => {
                marked.add_op(op.clone());
            }
            (GateType::SWAP, &[a, b], &[]) if complete[a] && complete[b] => {
                swapped[a] = true;
                swapped[b] = true;
                marked.add_op(op.clone());
            }
            _ => return None,
        }
    }
    complete.iter().all(|&done| done).then_some(marked)
}

fn restore_rotations(tree: Circuit) -> Option<Circuit> {
    let mut out = Circuit::new(tree.num_qubits, tree.num_cbits);
    out.custom_gates = tree.custom_gates;
    for op in tree.operations {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = &op
        else {
            return None;
        };
        match (name, &qubits[..], &params[..]) {
            (GateType::H, &[q], &[]) => {
                out.add_op(local_rotation(GateType::RY, q, FRAC_PI_2));
                out.add_op(local_rotation(GateType::RX, q, PI));
            }
            (GateType::U, &[q], &[theta, phi, half]) if theta == 0.0 && phi == 0.0 => {
                // RZ(s) = exp(-i s/2) P(s). The tree emits P(s), P(s),
                // P(-s) per original shell. Restoring all three to RZ exactly
                // recovers its scalar without summing any floating phases.
                out.add_op(local_rotation(GateType::RZ, q, half));
            }
            (GateType::CX, &[_, _], &[]) => out.add_op(op),
            _ => return None,
        }
    }
    Some(out)
}

/// Try the original layout first. On a dense phase network, the first local
/// gate on each wire defines an introduction order. Assign the kth introduced
/// logical wire to physical site k and relabel every operand consistently.
/// The tree restores all dirty physical values, so this same mapping holds
/// at the output before composition with the separately extracted SWAPs.
fn route_encoding(prepared: &Circuit, backend: &Backend) -> Option<(Circuit, Vec<usize>)> {
    let width = prepared.num_qubits;
    let identity: Vec<_> = (0..width).collect();
    let mut searches_left = None;
    if let Some(output) = phase_tree::try_route_with_budget(prepared, backend, &mut searches_left) {
        return Some((output, identity));
    }

    let mut layout = vec![usize::MAX; width];
    let mut next = 0;
    for op in &prepared.operations {
        if let Operation::Gate {
            name: GateType::H,
            qubits,
            ..
        } = op
        {
            let &[wire] = qubits.as_slice() else {
                return None;
            };
            if layout[wire] != usize::MAX {
                return None;
            }
            layout[wire] = next;
            next += 1;
        }
    }
    if next != width || layout == identity {
        return None;
    }
    let mut placed = prepared.clone();
    for op in &mut placed.operations {
        let Operation::Gate { qubits, .. } = op else {
            return None;
        };
        for wire in qubits {
            *wire = layout[*wire];
        }
    }
    let output = phase_tree::try_route_with_budget(&placed, backend, &mut searches_left)?;
    Some((output, layout))
}

pub(super) struct DensePhases {
    pub logical_order: Vec<usize>,
    pub halves: Vec<Vec<f64>>,
    pub nonzero: usize,
}

/// Read a circuit already checked and sorted by order_dense_stars. The row
/// for marker j lists its signed half angles in increasing earlier-marker rank.
pub(super) fn dense_phases(ordered: &Circuit) -> Option<DensePhases> {
    let width = ordered.num_qubits;
    let mut halves = Vec::with_capacity(width);
    let mut logical_order = Vec::with_capacity(width);
    let mut nonzero = 0usize;
    let mut ops = ordered.operations.iter();
    for j in 0..width {
        let mut incoming = Vec::with_capacity(j);
        for _ in 0..j {
            let Operation::Gate {
                name: GateType::CU1,
                params,
                ..
            } = ops.next()?
            else {
                return None;
            };
            let &[theta] = params.as_slice() else {
                return None;
            };
            let s = theta * 0.5;
            if !s.is_finite() || s + s != theta {
                return None;
            }
            nonzero += usize::from(s != 0.0);
            incoming.push(s);
        }
        let Operation::Gate {
            name: GateType::H,
            qubits,
            ..
        } = ops.next()?
        else {
            return None;
        };
        let &[logical] = qubits.as_slice() else {
            return None;
        };
        logical_order.push(logical);
        halves.push(incoming);
    }
    Some(DensePhases {
        logical_order,
        halves,
        nonzero,
    })
}

pub(super) fn try_admit(source: &Circuit, config: &TranspilerConfig) -> Option<Admission> {
    let backend = config.backend.as_ref()?;
    let width = source.num_qubits;
    if width < 3 || width != backend.num_qubits || !config.recover_phase_gadgets {
        return None;
    }
    let pairs = width.checked_mul(width - 1)? / 2;
    let min_ops = pairs.checked_mul(5)?.checked_add(width.checked_mul(2)?)?;
    if source.operations.len() < min_ops
        || source.operations.len() > min_ops.checked_add(3usize.checked_mul(width / 2)?)?
        || source.operations.iter().any(|op| {
            !matches!(
                op,
                Operation::Gate {
                    name: GateType::RZ | GateType::RY | GateType::RX | GateType::CX,
                    ..
                }
            )
        })
    {
        return None;
    }
    // No substitutions from native CU1/H or mixed U/P/RZ spellings. Reuse the
    // two-wire nearest-neighbor shell matcher with exact signed angle equality.
    let (recovered, count) = recover_controlled_phases(source, rz)?;
    if count != pairs {
        return None;
    }
    let mut prefix_properties = PropertySet::new();
    let named =
        if config.encoded_swap_recognition && config.routing_search.elide_output_permutations {
            // Only CX gates in this alphabet are Clifford gates accepted by this
            // pass. Their permutation matrices have strictly positive unit entries.
            EncodedSwapRecognitionPass.run(&recovered, &mut prefix_properties)
        } else {
            recovered.clone()
        };
    let marked = local_markers(&named)?;
    let mut route_properties = PropertySet::new();
    let prepared = ExtractOutputPermutationPass.run(&marked, &mut route_properties);
    let incumbent = route_encoding(&prepared, backend);
    let difference = config
        .phase_tree_difference
        .then(|| {
            super::phase_tree_difference::try_route(
                &prepared,
                backend,
                config.phase_tree_difference_depth,
            )
        })
        .flatten();
    let selected = difference.filter(|d| {
        incumbent.as_ref().map_or(true, |(previous, _)| {
            d.cx_count
                < previous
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
                    .count()
        })
    });
    let difference_info = selected.as_ref().map(|d| (d.cx_count, d.depth_choice));
    let previous = if let Some(d) = selected {
        Some((d.circuit, d.layout))
    } else {
        incumbent.and_then(|(tree, layout)| Some((restore_rotations(tree)?, layout)))
    };
    let line = if config.phase_tree_line_schedule {
        let incumbent_depth = previous.as_ref().map(|(old, _)| old.depth());
        super::phase_tree_line::try_route(&prepared, backend, incumbent_depth)
    } else {
        None
    };
    let (routed, initial, final_layout) = if let Some(line) = line {
        route_properties.insert("swaps_inserted", pairs);
        route_properties.insert("phase_tree_line_cx", line.cx_count);
        (line.circuit, line.initial, line.final_layout)
    } else {
        let (out, layout) = previous?;
        route_properties.insert("swaps_inserted", 0usize);
        if let Some((cx_count, choice)) = difference_info {
            if let Some(choice) = choice {
                route_properties.insert("phase_tree_difference_depth_choice", choice);
            }
            route_properties.insert("phase_tree_difference_cx", cx_count);
        }
        (out, layout.clone(), layout)
    };
    route_properties.insert("initial_layout", initial);
    // Lowering composes the source's extracted terminal permutation once.
    route_properties.insert("final_layout", final_layout);
    route_properties.insert("phase_tree_selected", true);
    route_properties.insert("layout_route_evaluations", 0usize);
    prefix_properties.insert("phase_gadgets_recovered", count);
    prefix_properties.insert("phase_gadgets_recovered_z_core", count);
    prefix_properties.insert("phase_gadgets_recovered_x_core", 0usize);
    if config.capture_phase_recovery {
        prefix_properties.insert("phase_recovery_output_qasm", recovered.to_qasm(None));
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
    use crate::backend::Backend;
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary, unitary_fidelity};
    use crate::transpiler::{transpile, transpile_with_report};

    fn gate(name: GateType, qubits: &[usize], params: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: qubits.to_vec(),
            params: params.to_vec(),
        }
    }

    fn config() -> TranspilerConfig {
        TranspilerConfig::builder()
            .backend(Backend::linear(4))
            .target_basis(["u", "cx"])
            .optimization_level(3)
            .phase_tree_routing(true)
            .phase_tree_skip_numeric_blocks(true)
            .recover_phase_gadgets(true)
            .encoded_swap_recognition(true)
            .build()
    }

    fn witness(encoded: bool) -> Circuit {
        // Non-Fourier signed dyadic angles, source-major order, and a nontrivial
        // terminal output map. These cases do not use any measured panel input.
        ordered_witness(&[0, 1, 2, 3], encoded)
    }

    fn ordered_witness(order: &[usize], encoded: bool) -> Circuit {
        let mut c = Circuit::new(order.len(), 0);
        for (index, &first) in order.iter().enumerate() {
            if encoded {
                c.add_op(local_rotation(GateType::RY, first, FRAC_PI_2));
                c.add_op(local_rotation(GateType::RX, first, PI));
            } else {
                c.add_op(gate(GateType::H, &[first], &[]));
            }
            for &second in &order[index + 1..] {
                let s = ((4 * first + second) as f64 - 4.5) / 16.0;
                if encoded {
                    c.add_op(local_rotation(GateType::RZ, first, s));
                    c.add_op(gate(GateType::CX, &[first, second], &[]));
                    c.add_op(local_rotation(GateType::RZ, second, -s));
                    c.add_op(gate(GateType::CX, &[first, second], &[]));
                    c.add_op(local_rotation(GateType::RZ, second, s));
                } else {
                    c.add_op(gate(GateType::CU1, &[first, second], &[2.0 * s]));
                }
            }
        }
        if encoded {
            for (a, b) in [(0, 3), (3, 0), (0, 3)] {
                c.add_op(gate(GateType::CX, &[a, b], &[]));
            }
        } else {
            c.add_op(gate(GateType::SWAP, &[0, 3], &[]));
        }
        c
    }

    #[test]
    fn line_schedule_preserves_signed_phases_and_composes_reversal_with_the_source_map() {
        let order = [3, 0, 4, 1, 2];
        let physical = [1, 4, 2, 0, 3];
        let backend = branch([(1, 4), (4, 2), (2, 0), (0, 3)]);
        let named = ordered_witness(&order, false);
        let mut props = PropertySet::new();
        let prepared = ExtractOutputPermutationPass.run(&named, &mut props);
        let encoded = ordered_witness(&order, true);
        let route = super::super::phase_tree_line::try_route(&prepared, &backend, None).unwrap();
        let perm = props
            .get::<Vec<usize>>("logical_output_permutation")
            .unwrap();
        let mapped: Vec<_> = perm.iter().map(|&q| route.final_layout[q]).collect();
        for (rank, &logical) in order.iter().enumerate() {
            assert_eq!(route.initial[logical], physical[rank]);
            assert_eq!(route.final_layout[logical], physical[4 - rank]);
        }
        assert_ne!(route.initial, mapped);
        assert_ne!(route.final_layout, mapped);
        assert_eq!(route.cx_count, 30);
        for op in &route.circuit.operations {
            let wires = op.qubits();
            assert!(wires.len() == 1 || backend.has_directed_edge(wires[0], wires[1]));
        }
        let physical_op = circuit_to_unitary(&route.circuit);
        let actual = extract_logical_unitary(&physical_op, 5, &route.initial, &mapped);
        assert!((actual - circuit_to_unitary(&encoded)).norm() < 1e-11);
        let wrong = extract_logical_unitary(&physical_op, 5, &route.initial, &route.initial);
        assert!((wrong - circuit_to_unitary(&encoded)).norm() > 1.0);
    }

    #[test]
    fn line_report_records_only_the_depth_winner() {
        // Check the public map/report path at a size where the line sweeps are
        // shallower than serial stars. No exponentially sized operator here.
        let n = 16;
        let order: Vec<_> = (0..n).rev().collect();
        let c = ordered_witness(&order, true);
        let mut cfg = config();
        cfg.backend = Some(Backend::linear(n));
        cfg.phase_tree_difference = true;
        let parent = try_admit(&c, &cfg).unwrap();
        cfg.phase_tree_line_schedule = true;
        let admitted = try_admit(&c, &cfg).unwrap();
        assert!(admitted.routed.depth() < parent.routed.depth());
        let (_, report) = transpile_with_report(&c, Some(cfg)).unwrap();
        assert!(report.phase_tree_selected);
        assert_eq!(report.phase_tree_line_cx, Some(3 * n * (n - 1) / 2));
        assert_eq!(report.phase_tree_difference_cx, None);
        assert_eq!(report.initial_layout.as_ref().unwrap(), &order);
        let mut expected: Vec<_> = (0..n).collect();
        expected.swap(0, 3);
        assert_eq!(report.final_layout.as_ref().unwrap(), &expected);
    }

    #[test]
    fn encoded_line_schedule_is_unchanged_when_matching_routing_is_enabled() {
        let n = 16;
        let c = ordered_witness(&(0..n).rev().collect::<Vec<_>>(), true);
        let mut cfg = config();
        cfg.backend = Some(Backend::linear(n));
        cfg.phase_tree_difference = true;
        cfg.phase_tree_line_schedule = true;
        let base = transpile_with_report(&c, Some(cfg.clone())).unwrap();
        assert!(base.1.phase_tree_line_cx.is_some());
        cfg.layered_matching_line = true;
        assert_eq!(base, transpile_with_report(&c, Some(cfg)).unwrap());
    }

    #[test]
    fn line_schedule_rejects_other_graphs_sparse_phases_and_invalid_markers() {
        let n = 5;
        let mut named = ordered_witness(&[0, 1, 2, 3, 4], false);
        named.operations.pop();
        let mut one_way = Backend::linear(n);
        one_way.set_coupling_map([(0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2), (3, 4)]);
        for backend in [one_way, Backend::tree(n), Backend::all_to_all(n)] {
            assert!(super::super::phase_tree_line::try_route(&named, &backend, None).is_none());
        }
        let path = Backend::linear(n);
        let mut duplicate = named.clone();
        duplicate.operations[1] = duplicate.operations[2].clone();
        assert!(super::super::phase_tree_line::try_route(&duplicate, &path, None).is_none());
        for op in &mut named.operations {
            if let Operation::Gate {
                name: GateType::CU1,
                params,
                ..
            } = op
            {
                params[0] = 0.0;
            }
        }
        assert!(super::super::phase_tree_line::try_route(&named, &path, Some(1000)).is_none());
        // A recognized input on a non-path gets exactly the parent's circuit,
        // maps and report even with the new flag requested.
        let c = ordered_witness(&[0, 1, 2, 3, 4], true);
        let mut cfg = config();
        cfg.backend = Some(Backend::tree(n));
        let parent = transpile_with_report(&c, Some(cfg.clone())).unwrap();
        cfg.phase_tree_line_schedule = true;
        assert_eq!(parent, transpile_with_report(&c, Some(cfg)).unwrap());
    }

    #[test]
    fn line_schedule_with_zero_phases_requires_a_twofold_depth_reduction() {
        use super::super::phase_tree_line::try_route;
        let n = 5;
        let path = Backend::linear(n);
        let mut named = ordered_witness(&[0, 1, 2, 3, 4], false);
        named.operations.pop();
        for phase in named
            .operations
            .iter_mut()
            .filter(|op| {
                matches!(
                    op,
                    Operation::Gate {
                        name: GateType::CU1,
                        ..
                    }
                )
            })
            .take(4)
        {
            if let Operation::Gate { params, .. } = phase {
                params[0] = 0.0;
            }
        }
        assert!(try_route(&named, &path, None).is_none());
        let route = try_route(&named, &path, Some(1000)).unwrap();
        assert_eq!(route.cx_count, 30);
        let depth = route.circuit.depth();
        assert!(try_route(&named, &path, Some(2 * depth - 1)).is_none());
        assert!(try_route(&named, &path, Some(2 * depth)).is_some());
    }

    #[test]
    fn encoded_tree_before_lowering_preserves_even_the_global_phase() {
        let c = witness(true);
        let accepted = try_admit(&c, &config()).unwrap();
        let perm = &accepted
            .route_properties
            .get::<Vec<usize>>("logical_output_permutation")
            .unwrap()[..];
        assert_eq!(perm, &[3, 1, 2, 0]);
        let actual = extract_logical_unitary(
            &circuit_to_unitary(&accepted.routed),
            4,
            &[0, 1, 2, 3],
            perm,
        );
        assert!((actual - circuit_to_unitary(&c)).norm() < 1e-12);
    }

    #[test]
    fn both_spellings_close_the_basis_and_preserve_the_registered_maps() {
        for encoded in [false, true] {
            let c = witness(encoded);
            let config = config();
            let (out, report) = transpile_with_report(&c, Some(config.clone())).unwrap();
            assert_eq!(out, transpile(&c, Some(config)).unwrap());
            assert!(report.phase_tree_selected);
            assert_eq!(
                report.initial_layout.as_deref(),
                Some([0, 1, 2, 3].as_slice())
            );
            assert_eq!(
                report.final_layout.as_deref(),
                Some([3, 1, 2, 0].as_slice())
            );
            let actual = extract_logical_unitary(
                &circuit_to_unitary(&out),
                4,
                report.initial_layout.as_ref().unwrap(),
                report.final_layout.as_ref().unwrap(),
            );
            assert!((1.0 - unitary_fidelity(&actual, &circuit_to_unitary(&c))).abs() < 1e-12);
            assert!(out.operations.iter().all(|op| matches!(
                op,
                Operation::Gate {
                    name: GateType::CX | GateType::U,
                    ..
                }
            )));
        }
    }

    #[test]
    fn a_declined_encoding_leaves_the_ordinary_output_and_maps_untouched() {
        let mut c = witness(true);
        c.operations.swap(0, 1);
        let enabled = config();
        let mut disabled = enabled.clone();
        disabled.phase_tree_routing = false;
        let (original, original_report) = transpile_with_report(&c, Some(disabled)).unwrap();
        let (out, report) = transpile_with_report(&c, Some(enabled)).unwrap();
        assert!(!report.phase_tree_selected);
        assert_eq!(out, original);
        assert_eq!(report.initial_layout, original_report.initial_layout);
        assert_eq!(report.final_layout, original_report.final_layout);
        assert_eq!(report.numerical_budget, original_report.numerical_budget);
    }

    fn branch(edges: [(usize, usize); 4]) -> Backend {
        let mut backend = Backend::new("five-site branch", 5);
        backend.set_coupling_map(edges.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]));
        backend
    }

    #[test]
    fn costly_identity_tree_uses_rank_layout_and_composes_the_output_swap() {
        let backend = branch([(0, 1), (1, 2), (2, 3), (2, 4)]);
        let order = [3, 0, 4, 1, 2];
        let logical = ordered_witness(&order, false);
        let prepared = ExtractOutputPermutationPass.run(&logical, &mut PropertySet::new());
        // On this tree the identity routing needs 46 CX, above 4*10.
        assert!(phase_tree::try_route(&prepared, &backend).is_none());
        let encoded = ordered_witness(&order, true);
        let mut cfg = config();
        cfg.backend = Some(backend);
        let accepted = try_admit(&encoded, &cfg).unwrap();
        let initial = [1, 3, 4, 0, 2];
        // The source has a terminal SWAP(0,3), so final[l] = initial[perm[l]].
        let final_map = [0, 3, 4, 1, 2];
        assert_eq!(
            accepted
                .route_properties
                .get::<Vec<usize>>("initial_layout")
                .unwrap(),
            &initial
        );
        assert_eq!(
            accepted
                .route_properties
                .get::<Vec<usize>>("final_layout")
                .unwrap(),
            &initial
        );
        let count = accepted
            .routed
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
        assert_eq!(count, 32);
        let exact = extract_logical_unitary(
            &circuit_to_unitary(&accepted.routed),
            5,
            &initial,
            &final_map,
        );
        assert!((exact - circuit_to_unitary(&encoded)).norm() < 1e-12);
        let (out, report) = transpile_with_report(&encoded, Some(cfg)).unwrap();
        assert!(report.phase_tree_selected);
        assert_eq!(report.initial_layout.as_deref(), Some(initial.as_slice()));
        assert_eq!(report.final_layout.as_deref(), Some(final_map.as_slice()));
        let mapped = extract_logical_unitary(&circuit_to_unitary(&out), 5, &initial, &final_map);
        assert!((1.0 - unitary_fidelity(&mapped, &circuit_to_unitary(&encoded))).abs() < 1e-12);
    }

    #[test]
    fn a_successful_identity_placement_keeps_its_original_gate_sequence() {
        let backend = branch([(0, 1), (1, 2), (2, 3), (2, 4)]);
        let logical = ordered_witness(&[1, 0, 2, 3, 4], false);
        let prepared = ExtractOutputPermutationPass.run(&logical, &mut PropertySet::new());
        let original = phase_tree::try_route(&prepared, &backend).unwrap();
        let (routed, layout) = route_encoding(&prepared, &backend).unwrap();
        assert_eq!(routed, original);
        assert_eq!(layout, [0, 1, 2, 3, 4]);
    }

    #[test]
    fn difference_route_restores_dirty_data_through_a_reroot_and_endpoint_swap() {
        let backend = branch([(0, 2), (2, 4), (4, 1), (4, 3)]);
        let mut src = ordered_witness(&[3, 0, 4, 1, 2], true);
        let tiny = 2.0f64.powi(-75);
        for (i, angle) in [(2, tiny), (4, -tiny), (6, tiny)] {
            let Operation::Gate { params, .. } = &mut src.operations[i] else {
                unreachable!()
            };
            params[0] = angle;
        }
        let mut cfg = config();
        cfg.backend = Some(backend.clone());
        cfg.phase_tree_difference = true;
        let admission = try_admit(&src, &cfg).unwrap();
        assert_eq!(
            admission
                .route_properties
                .get::<usize>("phase_tree_difference_cx"),
            Some(&30)
        );
        assert_eq!(
            admission
                .routed
                .operations
                .iter()
                .filter(|op| matches!(op,
            Operation::Gate {name: GateType::RZ, params, ..} if params[0].abs() == tiny))
                .count(),
            3
        );
        let initial = [2, 1, 3, 0, 4];
        let final_map = [0, 1, 3, 2, 4];
        let expected = circuit_to_unitary(&src);
        let raw = extract_logical_unitary(
            &circuit_to_unitary(&admission.routed),
            5,
            &initial,
            &final_map,
        );
        assert!((raw - &expected).norm() < 1e-12);
        let (out, report) = transpile_with_report(&src, Some(cfg)).unwrap();
        assert!(report.phase_tree_selected);
        assert_eq!(report.phase_tree_difference_cx, Some(30));
        assert_eq!(report.initial_layout.as_deref(), Some(initial.as_slice()));
        assert_eq!(report.final_layout.as_deref(), Some(final_map.as_slice()));
        for op in &out.operations {
            match op {
                Operation::Gate {
                    name: GateType::CX,
                    qubits,
                    ..
                } => {
                    assert!(backend.has_directed_edge(qubits[0], qubits[1]));
                }
                Operation::Gate {
                    name: GateType::U, ..
                } => {}
                _ => panic!("unsupported lowered gate"),
            }
        }
        let mapped = extract_logical_unitary(&circuit_to_unitary(&out), 5, &initial, &final_map);
        assert!((1.0 - unitary_fidelity(&mapped, &expected)).abs() < 1e-12);
    }

    #[test]
    fn tied_and_unrecognized_sources_keep_the_incumbent_output_maps_and_ledger() {
        let mut malformed = witness(true);
        malformed.operations.swap(0, 1);
        for (source, tree) in [(witness(true), true), (malformed, false)] {
            let mut cfg = config();
            let (original, previous) = transpile_with_report(&source, Some(cfg.clone())).unwrap();
            cfg.phase_tree_difference = true;
            let (out, report) = transpile_with_report(&source, Some(cfg)).unwrap();
            assert_eq!(report.phase_tree_selected, tree);
            assert_eq!(report.phase_tree_difference_cx, None);
            assert_eq!(out, original);
            assert_eq!(report.initial_layout, previous.initial_layout);
            assert_eq!(report.final_layout, previous.final_layout);
            assert_eq!(report.numerical_budget, previous.numerical_budget);
        }
    }

    #[test]
    fn center_broadcast_changes_placement_only_for_a_strict_depth_improvement() {
        let mut backend = Backend::new("six-site fork", 6);
        backend.set_coupling_map(
            [(0, 1), (1, 2), (2, 3), (2, 4), (0, 5)]
                .into_iter()
                .flat_map(|(a, b)| [(a, b), (b, a)]),
        );
        let order = [0, 1, 2, 3, 4, 5];
        let source = ordered_witness(&order, true);
        let mut cfg = config();
        cfg.backend = Some(backend.clone());
        cfg.phase_tree_difference = true;
        let ordinary = try_admit(&source, &cfg).unwrap();
        let stock = crate::transpiler::candidate_selection::output_cost(&ordinary.routed).unwrap();
        assert_eq!((stock[0], stock[2]), (48, 46));
        cfg.phase_tree_difference_depth = true;
        let admitted = try_admit(&source, &cfg).unwrap();
        let selected =
            crate::transpiler::candidate_selection::output_cost(&admitted.routed).unwrap();
        assert_eq!((selected[0], selected[2]), (46, 43));
        let initial = [1, 0, 5, 2, 3, 4];
        let final_map = [2, 0, 5, 1, 3, 4];
        let exact = extract_logical_unitary(
            &circuit_to_unitary(&admitted.routed),
            6,
            &initial,
            &final_map,
        );
        assert!((exact - circuit_to_unitary(&source)).norm() < 1e-12);
        let (out, report) = transpile_with_report(&source, Some(cfg)).unwrap();
        let choice = report.phase_tree_difference_depth_choice.unwrap();
        assert!(choice.changed);
        assert_eq!((choice.root, choice.two_qubit_depth), (1, 43));
        assert_eq!(report.phase_tree_difference_cx, Some(46));
        assert_eq!(report.initial_layout.as_deref(), Some(initial.as_slice()));
        assert_eq!(report.final_layout.as_deref(), Some(final_map.as_slice()));
        let mapped = extract_logical_unitary(&circuit_to_unitary(&out), 6, &initial, &final_map);
        assert!((1.0 - unitary_fidelity(&mapped, &circuit_to_unitary(&source))).abs() < 1e-12);
    }

    #[test]
    fn alternative_with_more_cnots_preserves_the_original_tree_and_placement() {
        use super::super::phase_tree_difference;
        let mut metadata = PropertySet::new();
        let input = ExtractOutputPermutationPass.run(&witness(false), &mut metadata);
        let backend = Backend::linear(4);
        let stock = phase_tree_difference::try_route(&input, &backend, false).unwrap();
        let with_depth = phase_tree_difference::try_route(&input, &backend, true).unwrap();
        assert_eq!(with_depth.circuit, stock.circuit);
        assert_eq!(with_depth.layout, stock.layout);
        assert_eq!(with_depth.cx_count, stock.cx_count);
        assert!(stock.depth_choice.is_none());
        let choice = with_depth.depth_choice.unwrap();
        assert!(!choice.changed);
        assert_eq!(choice.root, 0);
    }

    #[test]
    fn difference_requires_a_bidirectional_tree_and_respects_the_per_phase_cap() {
        let source = witness(false);
        let mut prepared = ExtractOutputPermutationPass.run(&source, &mut PropertySet::new());
        let mut directed = Backend::new("one way", 4);
        directed.set_coupling_map([(0, 1), (1, 2), (2, 3)]);
        assert!(
            crate::transpiler::phase_tree_difference::try_route(&prepared, &directed, false)
                .is_none()
        );
        let mut phases = prepared.operations.iter_mut().filter_map(|op| match op {
            Operation::Gate {
                name: GateType::CU1,
                params,
                ..
            } => Some(params),
            _ => None,
        });
        phases.next().unwrap();
        for params in phases {
            params[0] = 0.0;
        }
        assert!(crate::transpiler::phase_tree_difference::try_route(
            &prepared,
            &Backend::linear(4),
            false
        )
        .is_none());
    }

    #[test]
    fn both_over_budget_placements_retain_the_ordinary_compilation() {
        // Two distinct placements both need 46 CX for ten phases on this graph.
        let backend = branch([(1, 3), (3, 4), (4, 0), (4, 2)]);
        let encoded = ordered_witness(&[1, 0, 2, 3, 4], true);
        let mut cfg = config();
        cfg.backend = Some(backend);
        assert!(try_admit(&encoded, &cfg).is_none());
        let (out, report) = transpile_with_report(&encoded, Some(cfg.clone())).unwrap();
        cfg.phase_tree_routing = false;
        let (baseline, original) = transpile_with_report(&encoded, Some(cfg)).unwrap();
        assert!(!report.phase_tree_selected);
        assert_eq!(out, baseline);
        assert_eq!(report.initial_layout, original.initial_layout);
        assert_eq!(report.final_layout, original.final_layout);
        assert_eq!(report.numerical_budget, original.numerical_budget);
    }

    #[test]
    fn rejects_partial_shell_inexact_or_reversed_local_and_inapplicable_target() {
        let src = witness(true);
        let mut cases = Vec::new();
        let mut wrong_order = src.clone();
        wrong_order.operations.swap(0, 1);
        cases.push(wrong_order);
        let mut near_h = src.clone();
        near_h.operations[1] = local_rotation(GateType::RX, 0, f64::from_bits(PI.to_bits() - 1));
        cases.push(near_h);
        let mut near_shell = src.clone();
        if let Operation::Gate { params, .. } = &mut near_shell.operations[4] {
            params[0] = f64::from_bits(params[0].to_bits() + 1);
        }
        cases.push(near_shell);
        let mut incomplete = src.clone();
        incomplete.operations.remove(2);
        cases.push(incomplete);
        for c in cases {
            assert!(try_admit(&c, &config()).is_none());
        }
        let mut disabled = config();
        disabled.encoded_swap_recognition = false;
        assert!(try_admit(&src, &disabled).is_none());
        let mut padded = config();
        padded.backend = Some(Backend::linear(5));
        assert!(try_admit(&src, &padded).is_none());
    }
}
