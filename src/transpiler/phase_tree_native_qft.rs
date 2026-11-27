//! Route ordered Hadamard and controlled-phase networks in the native U/CX
//! spelling. The order constrains phase motion; each signed angle is retained.

use super::encoded_swaps::EncodedSwapRecognitionPass;
use super::numerical_policy;
use super::optimization::ExtractOutputPermutationPass;
use super::pass::Pass;
use super::phase_gadgets::{basis_phase, recover_controlled_phases};
use super::phase_tree_difference::route_sparse_phases;
use super::phase_tree_encoding::{Admission, DensePhases};
use super::property_set::PropertySet;
use super::report::SparseMatchingWitness;
use super::TranspilerConfig;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{FRAC_PI_2, PI};

const MAX_WIDTH: usize = 512;

/// Charge the analytic marker substitutions before the ordinary lowering.
/// For binary64 constants, |PI - pi| < 2^-52 and
/// |FRAC_PI_2 - pi/2| < 2^-53. A U(theta, phi, lambda) perturbation is at most
/// |dtheta|/2 + |dphi| + |dlambda| in operator norm. Thus 2*EPSILON bounds
/// U(FRAC_PI_2, 0, PI) -> H. Twine's two P(FRAC_PI_2)s and one
/// U(FRAC_PI_2, -FRAC_PI_2, FRAC_PI_2) replace H with error below
/// 4*EPSILON. These dimension-independent bounds compose by addition.
fn reserve_marker_normalization(
    properties: &mut PropertySet,
    native_markers: usize,
    twine_markers: usize,
) -> bool {
    if native_markers > MAX_WIDTH || twine_markers > MAX_WIDTH {
        return false;
    }
    let units = 2 * native_markers + 4 * twine_markers;
    if units == 0 {
        return true;
    }
    // Integer multiplication by a power of two is exact in this bounded
    // domain. No floating matrix was evaluated; retain reserve's minimum
    // rounding guard and its unchanged local and circuit allowances.
    numerical_policy::reserve(
        properties,
        units as f64 * f64::EPSILON,
        numerical_policy::LOCAL_REWRITE_LIMIT,
        0,
    )
}

fn ordered_phases(circuit: &Circuit) -> Option<DensePhases> {
    let width = circuit.num_qubits;
    let mut markers = vec![None; width];
    let mut order = Vec::with_capacity(width);
    for (index, op) in circuit.operations.iter().enumerate() {
        if let Operation::Gate {
            name: GateType::H,
            qubits,
            ..
        } = op
        {
            let &[q] = qubits.as_slice() else { return None };
            if markers[q].replace((order.len(), index)).is_some() {
                return None;
            }
            order.push(q);
        }
    }
    if order.len() != width {
        return None;
    }

    let mut halves: Vec<_> = (0..width).map(|rank| vec![None; rank]).collect();
    let mut nonzero = 0;
    for (index, op) in circuit.operations.iter().enumerate() {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        match (name, qubits.as_slice(), params.as_slice()) {
            (GateType::H, &[_], &[]) => (),
            (GateType::CU1, &[a, b], &[angle]) => {
                let ((i, left), (j, right)) = (markers[a]?, markers[b]?);
                let (earlier, later) = (i.min(j), i.max(j));
                let half = angle * 0.5;
                if index <= left.min(right)
                    || index >= left.max(right)
                    || !half.is_finite()
                    || half + half != angle
                    || halves[later][earlier].replace(half).is_some()
                {
                    return None;
                }
                nonzero += usize::from(half != 0.0);
            }
            _ => return None,
        }
    }
    // A banded QFT omits distant pairs but retains neighboring phases. This
    // also keeps the fast path away from unrelated sparse phase circuits.
    if halves
        .iter()
        .skip(1)
        .any(|row| row.last().copied().flatten().unwrap_or(0.0) == 0.0)
    {
        return None;
    }
    Some(DensePhases {
        logical_order: order,
        halves: halves
            .into_iter()
            .map(|row| row.into_iter().map(|s| s.unwrap_or(0.0)).collect())
            .collect(),
        nonzero,
    })
}

pub(super) fn try_admit(source: &Circuit, config: &TranspilerConfig) -> Option<Admission> {
    let backend = config.backend.as_ref()?;
    let width = source.num_qubits;
    if !(3..=MAX_WIDTH).contains(&width)
        || width != backend.num_qubits
        || backend.coupling_map.edge_count() > 8 * width
        || !config.routing_search.elide_output_permutations
    {
        return None;
    }
    let marker_like = |op: &Operation| match op {
        Operation::Gate {
            name: GateType::H, ..
        } => true,
        Operation::Gate {
            name: GateType::U,
            params,
            ..
        } => params == &[FRAC_PI_2, 0.0, PI],
        _ => false,
    };
    if source
        .operations
        .iter()
        .filter(|op| marker_like(op))
        .count()
        != width
    {
        return None;
    }
    let native_markers = source
        .operations
        .iter()
        .filter(|op| {
            matches!(
                op,
                Operation::Gate {
                    name: GateType::U,
                    ..
                }
            ) && marker_like(op)
        })
        .count();
    let (recovered, count) = match recover_controlled_phases(source, basis_phase) {
        Some(result) => result,
        None => (source.clone(), 0),
    };
    let mut prefix_properties = PropertySet::new();
    let mut marked = if config.encoded_swap_recognition {
        EncodedSwapRecognitionPass.run(&recovered, &mut prefix_properties)
    } else {
        recovered
    };
    for operation in &mut marked.operations {
        if marker_like(operation) {
            *operation = Operation::Gate {
                name: GateType::H,
                qubits: operation.qubits().to_vec(),
                params: vec![],
            };
        }
    }
    let mut route_properties = PropertySet::new();
    let prepared = ExtractOutputPermutationPass.run(&marked, &mut route_properties);
    let phases = ordered_phases(&prepared)?;
    let twine = config
        .phase_tree_parity_twine
        .then(|| super::phase_tree_parity_twine::try_route(&prepared, backend, &phases))
        .flatten();
    if !reserve_marker_normalization(
        &mut route_properties,
        native_markers,
        if twine.is_some() { width } else { 0 },
    ) {
        return None;
    }
    let (circuit, initial, final_before_permutation) = if let Some(route) = twine {
        route_properties.insert("phase_tree_parity_twine_pairs", route.pairs);
        (route.circuit, route.initial, route.final_layout)
    } else {
        let route = route_sparse_phases(&prepared, backend, &phases)?;
        route_properties.insert("phase_tree_difference_cx", route.cx_count);
        if let Some(choice) = route.depth_choice {
            route_properties.insert("phase_tree_difference_depth_choice", choice);
        }
        (route.circuit, route.layout.clone(), route.layout)
    };
    route_properties.insert("initial_layout", initial.clone());
    route_properties.insert("final_layout", final_before_permutation.clone());
    route_properties.insert("phase_tree_selected", true);
    route_properties.insert("phase_tree_native_qft_selected", true);
    route_properties.insert("layout_route_evaluations", 0usize);
    route_properties.insert("swaps_inserted", 0usize);
    prefix_properties.insert("phase_gadgets_recovered", count);
    prefix_properties.insert("phase_gadgets_recovered_z_core", count);
    prefix_properties.insert("phase_gadgets_recovered_x_core", 0usize);
    if config.capture_phase_recovery {
        let final_layout = route_properties
            .get::<Vec<usize>>("logical_output_permutation")
            .map_or_else(
                || final_before_permutation.clone(),
                |perm| perm.iter().map(|&q| final_before_permutation[q]).collect(),
            );
        prefix_properties.insert(
            "qft_route_witness",
            SparseMatchingWitness {
                initial_layout: initial,
                final_layout,
                routed_qasm: circuit.to_qasm(None),
            },
        );
    }
    Some(Admission {
        optimized: marked,
        prefix_properties,
        routed: circuit,
        route_properties,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::Backend;
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary, unitary_fidelity};
    use crate::transpiler::transpile_with_report;

    fn gate(name: GateType, wires: &[usize], params: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: wires.to_vec(),
            params: params.to_vec(),
        }
    }

    fn network(bandwidth: usize, encoded: bool) -> Circuit {
        let logical = [3, 0, 4, 5, 2, 1];
        let mut circuit = Circuit::new(logical.len(), 0);
        for (j, &wire) in logical.iter().enumerate() {
            for k in j.saturating_sub(bandwidth)..j {
                let control = logical[k];
                let half = if j % 2 == 0 { 0.125 } else { -0.0625 };
                if encoded {
                    circuit.add_op(gate(GateType::U, &[control], &[0.0, 0.0, half]));
                    circuit.add_op(gate(GateType::CX, &[control, wire], &[]));
                    circuit.add_op(gate(GateType::U, &[wire], &[0.0, 0.0, -half]));
                    circuit.add_op(gate(GateType::CX, &[control, wire], &[]));
                    circuit.add_op(gate(GateType::U, &[wire], &[0.0, 0.0, half]));
                } else {
                    circuit.add_op(gate(GateType::CU1, &[wire, control], &[2.0 * half]));
                }
            }
            circuit.add_op(if encoded {
                gate(GateType::U, &[wire], &[FRAC_PI_2, 0.0, PI])
            } else {
                gate(GateType::H, &[wire], &[])
            });
        }
        if encoded {
            for (a, b) in [(0, 2), (2, 0), (0, 2)] {
                circuit.add_op(gate(GateType::CX, &[a, b], &[]));
            }
        } else {
            circuit.add_op(gate(GateType::SWAP, &[0, 2], &[]));
        }
        circuit
    }

    fn settings() -> TranspilerConfig {
        let mut backend = Backend::new("six-site branch", 6);
        let links = [(0, 4), (4, 1), (1, 2), (1, 3), (3, 5)];
        backend.set_coupling_map(links.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]));
        let mut config = TranspilerConfig::builder()
            .backend(backend)
            .target_basis(["u", "cx"])
            .optimization_level(3)
            .phase_tree_routing(true)
            .phase_tree_native_qft(true)
            .phase_tree_skip_numeric_blocks(true)
            .build();
        config.capture_phase_recovery = true;
        config
    }

    #[test]
    fn preserves_mapped_operator_for_dense_and_banded_sources() {
        for (bandwidth, encoded) in [(5, true), (2, false)] {
            let source = network(bandwidth, encoded);
            let config = settings();
            let admission = try_admit(&source, &config).expect("ordered Fourier pattern");
            let raw = admission
                .prefix_properties
                .get::<SparseMatchingWitness>("qft_route_witness")
                .unwrap();
            let expected = circuit_to_unitary(&source);
            let actual = extract_logical_unitary(
                &circuit_to_unitary(&admission.routed),
                6,
                &raw.initial_layout,
                &raw.final_layout,
            );
            assert!((&actual - &expected).norm() < 1e-10);
            let (output, report) = transpile_with_report(&source, Some(config)).unwrap();
            assert!(report.phase_tree_native_qft_selected);
            assert_eq!(report.initial_layout.unwrap(), raw.initial_layout);
            assert_eq!(report.final_layout.unwrap(), raw.final_layout);
            let lowered = extract_logical_unitary(
                &circuit_to_unitary(&output),
                6,
                &raw.initial_layout,
                &raw.final_layout,
            );
            assert!(unitary_fidelity(&lowered, &expected) > 1.0 - 1e-12);
        }
    }

    #[test]
    fn preserves_encoded_dense_network_on_a_relabelled_bidirectional_line() {
        let source = network(5, true);
        let mut config = settings();
        let mut backend = Backend::new("six-site line", 6);
        let path = [2, 0, 4, 1, 5, 3];
        backend.set_coupling_map(
            path.windows(2)
                .flat_map(|edge| [(edge[0], edge[1]), (edge[1], edge[0])]),
        );
        config.backend = Some(backend.clone());
        config.phase_tree_routing = false;
        config.phase_tree_parity_twine = true;
        let (output, report) = transpile_with_report(&source, Some(config)).unwrap();
        assert_eq!(report.phase_tree_parity_twine_pairs, Some(15));
        assert!(output.operations.iter().all(|op| match op.qubits() {
            [a, b] => backend.has_directed_edge(*a, *b),
            [..] => true,
        }));
        let cnot_count = output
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
        assert!(cnot_count <= 2 * 15 + 5);
        let actual = extract_logical_unitary(
            &circuit_to_unitary(&output),
            6,
            &report.initial_layout.unwrap(),
            &report.final_layout.unwrap(),
        );
        let expected = circuit_to_unitary(&source);
        assert!(unitary_fidelity(&actual, &expected) > 1.0 - 1e-12);
    }

    #[test]
    fn rejects_phases_outside_the_two_markers_and_duplicate_pairs() {
        let source = network(5, false);
        let mut late = source.clone();
        late.operations.insert(
            late.operations.len() - 1,
            gate(GateType::CU1, &[0, 1], &[0.25]),
        );
        assert!(try_admit(&late, &settings()).is_none());
        let mut duplicate = source;
        duplicate
            .operations
            .insert(1, duplicate.operations[1].clone());
        assert!(try_admit(&duplicate, &settings()).is_none());
    }

    #[test]
    fn marker_normalization_uses_the_existing_budget_without_resetting_it() {
        assert_eq!(PI.to_bits(), 0x4009_21fb_5444_2d18);
        assert_eq!(FRAC_PI_2.to_bits(), 0x3ff9_21fb_5444_2d18);
        let mut properties = PropertySet::new();
        assert!(reserve_marker_normalization(&mut properties, 115, 115));
        let first = numerical_policy::snapshot(&properties);
        assert_eq!(first.residual_sum, 690.0 * f64::EPSILON);
        assert!(first.charged_error >= first.residual_sum);
        assert!(first.charged_error < numerical_policy::CIRCUIT_ERROR_ALLOWANCE);
        assert!(numerical_policy::reserve(
            &mut properties,
            9.998e-10,
            1e-9,
            0,
        ));
        let spent = numerical_policy::snapshot(&properties);
        assert!(!reserve_marker_normalization(&mut properties, 256, 256));
        let rejected = numerical_policy::snapshot(&properties);
        assert_eq!(rejected.charged_error, spent.charged_error);
        assert_eq!(rejected.accepted, spent.accepted);
        assert_eq!(rejected.rejected, spent.rejected + 1);
    }
}
