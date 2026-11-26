//! Guarded cleanup of local gates introduced by two-qubit block synthesis.
//!
//! Only adjacent U gates on the same wire are combined. They may be separated
//! by operations on disjoint wires, but never by another operation on that
//! wire. Every non-U/CX operation is a global boundary. The scan and matrix
//! work are linear in the circuit size; no commutation approximation is used.

use super::numerical_policy::{late_fusion_is_prioritized, reserve, reserve_late_fusion};
use super::pass::Pass;
use super::property_set::PropertySet;
use super::synthesis::zyz::zyz_decomposition;
use crate::ir::{Circuit, GateType, Operation};
use num_complex::Complex64;

const RUN_RESIDUAL_LIMIT: f64 = 1e-12;
const CIRCUIT_RESIDUAL_BUDGET: f64 = 1e-10;
const IDENTITY_RESIDUAL_LIMIT: f64 = 1e-14;

type Matrix = [[Complex64; 2]; 2];

/// Cheap counters stored under `post_block_fusion_stats`; no clocks are read.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PostBlockFusionStats {
    pub budget_prioritized: bool,
    pub runs_attempted: usize,
    pub accepted: usize,
    pub u_gates_removed: usize,
    pub exact_phase_gates_removed: usize,
    pub exact_rotation_gates_removed: usize,
    pub rejected_numerical: usize,
    pub rejected_budget: usize,
    pub residual_sum: f64,
    pub max_residual: f64,
}

/// Fuse lowered local runs with independently checked numerical error budgets.
/// Layout metadata and all unsupported operations are preserved.
#[derive(Debug, Clone, Copy)]
pub struct PostBlockFusionPass;

struct LocalRun {
    indices: Vec<usize>,
    matrix: Matrix,
}

fn finite(matrix: &Matrix) -> bool {
    matrix
        .iter()
        .flatten()
        .all(|z| z.re.is_finite() && z.im.is_finite())
}

/// Analytic OpenQASM U matrix, separate from GateDefinition and the shared
/// simulator. In particular, finite parameters need not have a finite sum.
fn analytic_u(params: &[f64]) -> Option<Matrix> {
    if params.len() != 3 || params.iter().any(|p| !p.is_finite()) {
        return None;
    }
    let (sine, cosine) = (params[0] / 2.0).sin_cos();
    let matrix = [
        [
            Complex64::new(cosine, 0.0),
            -Complex64::from_polar(sine, params[2]),
        ],
        [
            Complex64::from_polar(sine, params[1]),
            Complex64::from_polar(cosine, params[1] + params[2]),
        ],
    ];
    finite(&matrix).then_some(matrix)
}

fn multiply(left: &Matrix, right: &Matrix) -> Matrix {
    std::array::from_fn(|row| {
        std::array::from_fn(|col| left[row][0] * right[0][col] + left[row][1] * right[1][col])
    })
}

fn residual(original: &Matrix, candidate: &Matrix) -> Option<f64> {
    if !finite(original) || !finite(candidate) {
        return None;
    }
    let overlap: Complex64 = original
        .iter()
        .flatten()
        .zip(candidate.iter().flatten())
        .map(|(a, b)| a.conj() * b)
        .sum();
    let magnitude = overlap.norm();
    if !magnitude.is_finite() || magnitude <= f64::EPSILON {
        return None;
    }
    let phase = overlap / magnitude;
    let value = original
        .iter()
        .flatten()
        .zip(candidate.iter().flatten())
        .map(|(a, b)| (b - a * phase).norm_sqr())
        .sum::<f64>()
        .sqrt();
    value.is_finite().then_some(value)
}

fn exact_sum(first: f64, second: f64) -> Option<f64> {
    // TwoSum gives the rounding error of a binary64 addition, including
    // cancellation. An overflow or nonzero error leaves the gates separate.
    let sum = first + second;
    let second_part = sum - first;
    let error = (first - (sum - second_part)) + (second - second_part);
    (sum.is_finite() && error == 0.0).then_some(sum)
}

fn fold_phase(first: &Operation, second: &Operation) -> Option<[f64; 3]> {
    let (Operation::Gate { params: a, .. }, Operation::Gate { params: b, .. }) = (first, second)
    else {
        return None;
    };
    let (&[theta_a, phi_a, lambda_a], &[theta_b, phi_b, lambda_b]) = (a.as_slice(), b.as_slice())
    else {
        return None;
    };
    // U(theta, phi, lambda) = P(phi) Ry(theta) P(lambda).
    // Applied in circuit order, P(a) before U increases lambda and P(a)
    // after U increases phi. Each sum must be exact in the stored parameters.
    let combined = if theta_a == 0.0 {
        exact_sum(phi_a, lambda_a)
            .and_then(|angle| exact_sum(lambda_b, angle))
            .map(|lambda| [theta_b, phi_b, lambda])
    } else {
        None
    }
    .or_else(|| {
        if theta_b != 0.0 {
            return None;
        }
        let angle = exact_sum(phi_b, lambda_b)?;
        Some([theta_a, exact_sum(phi_a, angle)?, lambda_a])
    })?;
    (combined[1] + combined[2]).is_finite().then_some(combined)
}

fn fold_exact_run(indices: &[usize], output: &mut [Option<Operation>]) -> usize {
    let mut removed = 0;
    for (&first, &second) in indices.iter().zip(indices.iter().skip(1)) {
        let parameters = fold_phase(
            output[first].as_ref().unwrap(),
            output[second].as_ref().unwrap(),
        );
        if let Some(parameters) = parameters {
            let Some(Operation::Gate { params, .. }) = &mut output[second] else {
                unreachable!("phase absorption only produces another U gate");
            };
            params.copy_from_slice(&parameters);
            output[first] = None;
            removed += 1;
        }
    }
    removed
}

/// Stored-angle algebra only: no comparison to a rounded pi or tolerance.
/// For circuit-order A then B, U_B U_A =
/// P(phi_B) Ry(theta_B) P(lambda_B + phi_A) Ry(theta_A) P(lambda_A).
/// An exactly zero middle phase permits one exact binary64 theta sum.
fn exact_pair(first: &Operation, second: &Operation) -> Option<(Option<[f64; 3]>, bool)> {
    let (
        Operation::Gate {
            name: GateType::U,
            qubits: qa,
            params: a,
        },
        Operation::Gate {
            name: GateType::U,
            qubits: qb,
            params: b,
        },
    ) = (first, second)
    else {
        return None;
    };
    if qa.len() != 1
        || qa != qb
        || a.len() != 3
        || b.len() != 3
        || a.iter().chain(b).any(|x| !x.is_finite())
    {
        return None;
    }
    let (parameters, phase) = if let Some(parameters) = fold_phase(first, second) {
        (parameters, true)
    } else {
        if exact_sum(b[2], a[1]) != Some(0.0) {
            return None;
        }
        ([exact_sum(b[0], a[0])?, b[1], a[2]], false)
    };
    if !(parameters[1] + parameters[2]).is_finite() {
        return None;
    }
    let identity = parameters[0] == 0.0 && exact_sum(parameters[1], parameters[2]) == Some(0.0);
    Some(((!identity).then_some(parameters), phase))
}

fn fold_priority_run(
    indices: &[usize],
    output: &mut [Option<Operation>],
    stats: &mut PostBlockFusionStats,
) {
    let mut surviving: Vec<usize> = Vec::new();
    for &index in indices {
        let mut anchor = Some(index);
        while let (Some(&previous), Some(current)) = (surviving.last(), anchor) {
            let Some((parameters, phase)) = exact_pair(
                output[previous].as_ref().unwrap(),
                output[current].as_ref().unwrap(),
            ) else {
                break;
            };
            surviving.pop();
            output[previous] = None;
            let removed = if let Some(parameters) = parameters {
                let Some(Operation::Gate { params, .. }) = &mut output[current] else {
                    unreachable!("exact local reduction preserves U gates");
                };
                params.copy_from_slice(&parameters);
                1
            } else {
                output[current] = None;
                anchor = None;
                2
            };
            if phase {
                stats.exact_phase_gates_removed += removed;
            } else {
                stats.exact_rotation_gates_removed += removed;
            }
        }
        if let Some(index) = anchor {
            surviving.push(index);
        }
    }
}

fn flush(
    qubit: usize,
    pending: &mut [Option<LocalRun>],
    output: &mut [Option<Operation>],
    stats: &mut PostBlockFusionStats,
    properties: &mut PropertySet,
) {
    let Some(mut run) = pending[qubit].take() else {
        return;
    };
    // Avoid numerical work and representation changes for isolated U gates.
    if run.indices.len() < 2 {
        return;
    }
    stats.runs_attempted += 1;
    let priority = late_fusion_is_prioritized(properties);
    if priority {
        // Exact reductions are independent of the numerical allowance and
        // remain valid even when later approximate fusion is declined.
        fold_priority_run(&run.indices, output, stats);
        run.indices.retain(|&index| output[index].is_some());
        if run.indices.len() < 2 {
            return;
        }
        run.matrix = [
            [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
            [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
        ];
        for &index in &run.indices {
            let Some(Operation::Gate { params, .. }) = &output[index] else {
                unreachable!()
            };
            let Some(matrix) = analytic_u(params) else {
                stats.rejected_numerical += 1;
                return;
            };
            run.matrix = multiply(&matrix, &run.matrix);
        }
    }
    if stats.residual_sum >= CIRCUIT_RESIDUAL_BUDGET {
        stats.rejected_budget += 1;
        return;
    }
    if !finite(&run.matrix) {
        stats.rejected_numerical += 1;
        return;
    }
    let identity = [
        [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
        [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
    ];
    let identity_error = residual(&run.matrix, &identity);
    let (replacement, error) = if identity_error.is_some_and(|error| {
        error <= IDENTITY_RESIDUAL_LIMIT && stats.residual_sum + error <= CIRCUIT_RESIDUAL_BUDGET
    }) {
        (None, identity_error.unwrap())
    } else {
        let (theta, phi, lambda, _) = zyz_decomposition(run.matrix);
        let params = vec![theta, phi, lambda];
        let Some(error) = analytic_u(&params)
            .and_then(|candidate| residual(&run.matrix, &candidate))
            .filter(|&error| error <= RUN_RESIDUAL_LIMIT)
        else {
            stats.rejected_numerical += 1;
            return;
        };
        (
            Some(Operation::Gate {
                name: GateType::U,
                qubits: vec![qubit],
                params,
            }),
            error,
        )
    };
    if stats.residual_sum + error > CIRCUIT_RESIDUAL_BUDGET {
        stats.rejected_budget += 1;
        return;
    }
    let local_limit = if replacement.is_none() {
        IDENTITY_RESIDUAL_LIMIT
    } else {
        RUN_RESIDUAL_LIMIT
    };
    let reserve_run = if priority {
        reserve_late_fusion
    } else {
        reserve
    };
    if !reserve_run(
        properties,
        error,
        local_limit,
        run.indices.len() + usize::from(replacement.is_some()),
    ) {
        stats.rejected_budget += 1;
        // The checked approximation was rejected. Keep the numerical ledger
        // intact and apply only local identities with exactly stored angles.
        stats.exact_phase_gates_removed += fold_exact_run(&run.indices, output);
        return;
    }

    // Materialize at the last U of this run. Earlier U gates move right only
    // across operations disjoint from this wire. No multiwire operation moves.
    let anchor = *run.indices.last().unwrap();
    stats.accepted += 1;
    stats.u_gates_removed += run.indices.len() - usize::from(replacement.is_some());
    stats.residual_sum += error;
    stats.max_residual = stats.max_residual.max(error);
    for index in run.indices {
        output[index] = None;
    }
    output[anchor] = replacement;
}

impl Pass for PostBlockFusionPass {
    fn name(&self) -> &str {
        "PostBlockFusionPass"
    }

    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        let mut pending: Vec<Option<LocalRun>> = (0..circuit.num_qubits).map(|_| None).collect();
        // Stale entries are harmless: each run adds one entry, so all global
        // boundary flushes together cost O(number of operations), not O(n*w).
        let mut active = Vec::new();
        let mut output: Vec<_> = circuit.operations.iter().cloned().map(Some).collect();
        let mut stats = PostBlockFusionStats {
            budget_prioritized: late_fusion_is_prioritized(properties),
            ..Default::default()
        };
        for (index, operation) in circuit.operations.iter().enumerate() {
            match operation {
                Operation::Gate {
                    name: GateType::U,
                    qubits,
                    params,
                } if qubits.len() == 1 && qubits[0] < circuit.num_qubits => {
                    if let Some(matrix) = analytic_u(params) {
                        let qubit = qubits[0];
                        if let Some(run) = &mut pending[qubit] {
                            run.indices.push(index);
                            run.matrix = multiply(&matrix, &run.matrix);
                        } else {
                            pending[qubit] = Some(LocalRun {
                                indices: vec![index],
                                matrix,
                            });
                            active.push(qubit);
                        }
                        continue;
                    }
                }
                Operation::Gate {
                    name: GateType::CX,
                    qubits,
                    params,
                } if qubits.len() == 2
                    && qubits[0] != qubits[1]
                    && qubits.iter().all(|&q| q < circuit.num_qubits)
                    && params.is_empty() =>
                {
                    for &qubit in qubits {
                        flush(qubit, &mut pending, &mut output, &mut stats, properties);
                    }
                    continue;
                }
                _ => {}
            }
            // All non-lowered, malformed, nonfinite or nonunitary operations
            // remain in place and conservatively delimit every pending run.
            while let Some(qubit) = active.pop() {
                flush(qubit, &mut pending, &mut output, &mut stats, properties);
            }
        }
        while let Some(qubit) = active.pop() {
            flush(qubit, &mut pending, &mut output, &mut stats, properties);
        }
        let mut result = circuit.clone();
        result.operations = output.into_iter().flatten().collect();
        properties.insert("post_block_fusion_stats", stats);
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn u(qubit: usize, theta: f64, phi: f64, lambda: f64) -> Operation {
        Operation::Gate {
            name: GateType::U,
            qubits: vec![qubit],
            params: vec![theta, phi, lambda],
        }
    }

    fn exhausted_priority() -> PropertySet {
        use super::super::numerical_policy::{
            prioritize_late_fusion, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };
        let mut properties = PropertySet::new();
        prioritize_late_fusion(&mut properties);
        properties.insert(
            "numerical_budget",
            NumericalBudget {
                charged_error: CIRCUIT_ERROR_ALLOWANCE,
                ..Default::default()
            },
        );
        properties
    }

    #[test]
    fn late_fusion_priority_exact_ry_join_and_inverse_need_no_allowance() {
        use super::super::numerical_policy::snapshot;
        use crate::simulator::circuit_to_unitary;
        let mut circuit = Circuit::new(1, 0);
        circuit.operations = vec![u(0, 0.25, 0.5, 0.125), u(0, 0.5, -0.25, -0.5)];
        let mut properties = exhausted_priority();
        let before = snapshot(&properties);
        let output = PostBlockFusionPass.run(&circuit, &mut properties);
        assert_eq!(output.operations, vec![u(0, 0.75, -0.25, 0.125)]);
        assert!((circuit_to_unitary(&circuit) - circuit_to_unitary(&output)).norm() < 2e-15);
        assert_eq!(snapshot(&properties), before);
        assert_eq!(
            properties
                .get::<PostBlockFusionStats>("post_block_fusion_stats")
                .unwrap()
                .exact_rotation_gates_removed,
            1
        );
        circuit.operations = vec![u(0, 0.25, 0.5, 0.125), u(0, -0.25, -0.125, -0.5)];
        let output = PostBlockFusionPass.run(&circuit, &mut properties);
        assert!(output.operations.is_empty());
        assert!((circuit_to_unitary(&circuit) - circuit_to_unitary(&output)).norm() < 2e-15);
        assert_eq!(snapshot(&properties), before);
    }

    #[test]
    fn late_fusion_priority_exact_algebra_rejects_near_zero_rounding_and_other_wires() {
        let a = u(0, 1.0, 0.5, 0.125);
        assert!(exact_pair(&a, &u(0, f64::EPSILON / 4.0, -0.25, -0.5)).is_none());
        assert!(exact_pair(&a, &u(1, 0.5, -0.25, -0.5)).is_none());
        assert!(exact_pair(&a, &u(0, 0.5, -0.25, -0.5 + f64::EPSILON)).is_none());
        assert!(exact_pair(&u(0, f64::MAX, 0.5, 0.125), &u(0, f64::MAX, -0.25, -0.5)).is_none());
        let mut circuit = Circuit::new(1, 0);
        circuit.operations = vec![a, u(0, 0.5, -0.25, -0.5 + f64::EPSILON)];
        let output = PostBlockFusionPass.run(&circuit, &mut exhausted_priority());
        assert_eq!(output, circuit);
    }

    #[test]
    fn late_fusion_priority_spends_reserved_budget_and_preserves_cx_and_maps() {
        use super::super::numerical_policy::{
            prioritize_late_fusion, snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };
        use crate::simulator::circuit_to_unitary;
        let mut circuit = Circuit::new(4, 0);
        for q in 0..4 {
            circuit.operations.extend([
                u(q, 0.21, -0.37, 0.19),
                u(q, -0.13, 0.29, 0.31),
                u(q, 0.07, -0.11, 0.41),
            ]);
        }
        for pair in [[0, 1], [2, 3]] {
            circuit.operations.push(Operation::Gate {
                name: GateType::CX,
                qubits: pair.to_vec(),
                params: vec![],
            });
        }
        let mut properties = PropertySet::new();
        prioritize_late_fusion(&mut properties);
        properties.insert(
            "numerical_budget",
            NumericalBudget {
                charged_error: CIRCUIT_ERROR_ALLOWANCE / 4.0,
                ..Default::default()
            },
        );
        properties.insert("initial_layout", vec![2usize, 0, 3, 1]);
        properties.insert("final_layout", vec![1usize, 3, 0, 2]);
        let output = PostBlockFusionPass.run(&circuit, &mut properties);
        assert_eq!(output.operations.len(), 6);
        assert_eq!(&output.operations[4..], &circuit.operations[12..]);
        // All input states are covered by this small full-matrix regression oracle.
        let before = circuit_to_unitary(&circuit);
        let after = circuit_to_unitary(&output);
        let overlap: Complex64 = before
            .iter()
            .zip(after.iter())
            .map(|(a, b)| a.conj() * b)
            .sum();
        let phase = overlap / overlap.norm();
        assert!((after - before * phase).norm() < 1e-13);
        assert_eq!(
            properties.get::<Vec<usize>>("initial_layout"),
            Some(&vec![2, 0, 3, 1])
        );
        assert_eq!(
            properties.get::<Vec<usize>>("final_layout"),
            Some(&vec![1, 3, 0, 2])
        );
        let budget = snapshot(&properties);
        assert!(budget.charged_error > CIRCUIT_ERROR_ALLOWANCE / 4.0);
        assert!(budget.charged_error <= CIRCUIT_ERROR_ALLOWANCE);
        assert_eq!(
            properties
                .get::<PostBlockFusionStats>("post_block_fusion_stats")
                .unwrap()
                .accepted,
            4
        );
    }

    #[test]
    fn late_fusion_priority_exact_cancellations_do_not_cross_a_wire_boundary() {
        let a = u(0, 0.25, 0.5, 0.125);
        let b = u(0, -0.25, -0.125, -0.5);
        for boundary in [
            Operation::Gate {
                name: GateType::CX,
                qubits: vec![0, 1],
                params: vec![],
            },
            Operation::Barrier { qubits: vec![1] },
        ] {
            let mut circuit = Circuit::new(2, 0);
            circuit.operations = vec![a.clone(), boundary, b.clone()];
            assert_eq!(
                PostBlockFusionPass.run(&circuit, &mut exhausted_priority()),
                circuit
            );
        }
        let mut circuit = Circuit::new(3, 0);
        let disjoint = Operation::Gate {
            name: GateType::CX,
            qubits: vec![1, 2],
            params: vec![],
        };
        circuit.operations = vec![a, disjoint.clone(), b];
        assert_eq!(
            PostBlockFusionPass
                .run(&circuit, &mut exhausted_priority())
                .operations,
            vec![disjoint]
        );
    }

    #[test]
    fn boundary_fusion_retains_other_wires_and_resets_stats() {
        let mut circuit = Circuit::new(3, 0);
        circuit.operations = vec![
            u(0, 0.2, 0.4, 0.7),
            Operation::Gate {
                name: GateType::CX,
                qubits: vec![1, 2],
                params: vec![],
            },
            u(0, -0.3, 0.1, 0.5),
        ];
        let mut properties = PropertySet::new();
        properties.insert("initial_layout", vec![2_usize, 1, 0]);
        let output = PostBlockFusionPass.run(&circuit, &mut properties);
        assert_eq!(output.operations.len(), 2);
        assert_eq!(output.operations[0], circuit.operations[1]);
        let stats = properties
            .get::<PostBlockFusionStats>("post_block_fusion_stats")
            .unwrap();
        assert_eq!(stats.runs_attempted, 1);
        assert_eq!(stats.accepted, 1);
        assert_eq!(stats.u_gates_removed, 1);
        assert!(stats.max_residual < 2e-15);
        assert_eq!(
            properties.get::<Vec<usize>>("initial_layout"),
            Some(&vec![2, 1, 0])
        );
        PostBlockFusionPass.run(&output, &mut properties);
        assert_eq!(
            properties.get::<PostBlockFusionStats>("post_block_fusion_stats"),
            Some(&PostBlockFusionStats::default())
        );
    }

    #[test]
    fn a_disjoint_barrier_and_overflowing_phase_are_global_boundaries() {
        for boundary in [
            Operation::Barrier { qubits: vec![1] },
            u(1, 0.2, f64::MAX, f64::MAX),
        ] {
            let mut circuit = Circuit::new(2, 0);
            circuit.operations = vec![u(0, 0.2, 0.0, 0.0), boundary, u(0, 0.3, 0.0, 0.0)];
            let output = PostBlockFusionPass.run(&circuit, &mut PropertySet::new());
            assert_eq!(output.operations, circuit.operations);
        }
    }

    #[test]
    fn scalar_identity_is_removed_but_small_rotation_is_kept() {
        let mut circuit = Circuit::new(1, 0);
        circuit.operations = vec![u(0, std::f64::consts::PI, 0.0, 0.0); 2];
        assert!(PostBlockFusionPass
            .run(&circuit, &mut PropertySet::new())
            .operations
            .is_empty());
        circuit.operations = vec![u(0, 4e-11, 0.0, 0.0); 100];
        let output = PostBlockFusionPass.run(&circuit, &mut PropertySet::new());
        assert_eq!(output.operations.len(), 1);
        let Operation::Gate { params, .. } = &output.operations[0] else {
            unreachable!()
        };
        assert!((params[0] - 4e-9).abs() < 1e-22);
    }

    #[test]
    fn exhausted_budget_retains_the_entire_original_run() {
        let operations = vec![u(0, 0.3, -0.2, 0.7), u(0, -0.6, 0.5, -0.1)];
        let mut output: Vec<_> = operations.iter().cloned().map(Some).collect();
        let mut pending = vec![Some(LocalRun {
            indices: vec![0, 1],
            matrix: multiply(
                &analytic_u(&[-0.6, 0.5, -0.1]).unwrap(),
                &analytic_u(&[0.3, -0.2, 0.7]).unwrap(),
            ),
        })];
        let mut stats = PostBlockFusionStats {
            residual_sum: CIRCUIT_RESIDUAL_BUDGET,
            ..PostBlockFusionStats::default()
        };
        flush(
            0,
            &mut pending,
            &mut output,
            &mut stats,
            &mut PropertySet::new(),
        );
        assert_eq!(output.into_iter().flatten().collect::<Vec<_>>(), operations);
        assert_eq!(stats.rejected_budget, 1);
        assert_eq!(stats.accepted, 0);
    }

    #[test]
    fn exhausted_shared_allowance_is_preserved_across_cleanup_passes() {
        use crate::transpiler::block_synthesis::TwoQubitBlockSynthesisPass;
        use crate::transpiler::numerical_policy::{
            snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };
        let mut local = Circuit::new(2, 0);
        local.operations = vec![u(0, 0.3, -0.2, 0.7), u(0, -0.6, 0.5, -0.1)];
        assert_eq!(
            PostBlockFusionPass
                .run(&local, &mut PropertySet::new())
                .operations
                .len(),
            1
        );
        let mut block = Circuit::new(2, 0);
        block.operations = vec![
            Operation::Gate {
                name: GateType::CX,
                qubits: vec![0, 1],
                params: vec![],
            };
            2
        ];
        let mut properties = PropertySet::new();
        properties.insert(
            "numerical_budget",
            NumericalBudget {
                charged_error: CIRCUIT_ERROR_ALLOWANCE,
                ..NumericalBudget::default()
            },
        );
        for _ in 0..3 {
            assert_eq!(PostBlockFusionPass.run(&local, &mut properties), local);
            assert_eq!(
                TwoQubitBlockSynthesisPass.run(&block, &mut properties),
                block
            );
            assert_eq!(
                properties
                    .get::<PostBlockFusionStats>("post_block_fusion_stats")
                    .unwrap()
                    .rejected_budget,
                1
            );
        }
        let budget = snapshot(&properties);
        assert_eq!(budget.charged_error, CIRCUIT_ERROR_ALLOWANCE);
        assert_eq!(budget.accepted, 0);
        assert_eq!(budget.rejected, 6);
    }

    #[test]
    fn exhausted_budget_allows_exact_phase_absorption_without_changing_the_ledger() {
        use crate::simulator::circuit_to_unitary;
        use crate::transpiler::numerical_policy::{
            snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };

        let mut circuit = Circuit::new(3, 0);
        let disjoint_cx = Operation::Gate {
            name: GateType::CX,
            qubits: vec![1, 2],
            params: vec![],
        };
        circuit.operations = vec![
            u(0, 0.0, 0.0, 0.25),
            disjoint_cx.clone(),
            u(0, 0.5, -0.25, 0.125),
            u(0, 0.0, 0.125, 0.125),
        ];
        let mut properties = PropertySet::new();
        properties.insert(
            "numerical_budget",
            NumericalBudget {
                charged_error: CIRCUIT_ERROR_ALLOWANCE,
                ..Default::default()
            },
        );
        let output = PostBlockFusionPass.run(&circuit, &mut properties);
        assert_eq!(output.operations, vec![disjoint_cx, u(0, 0.5, 0.0, 0.375)]);
        let difference = circuit_to_unitary(&output) - circuit_to_unitary(&circuit);
        assert!(difference.norm() < 2e-15);
        let stats = properties
            .get::<PostBlockFusionStats>("post_block_fusion_stats")
            .unwrap();
        assert_eq!(stats.accepted, 0);
        assert_eq!(stats.exact_phase_gates_removed, 2);
        assert_eq!(stats.rejected_budget, 1);
        assert_eq!(snapshot(&properties).charged_error, CIRCUIT_ERROR_ALLOWANCE);
        assert_eq!(snapshot(&properties).rejected, 1);
        assert_eq!(exact_sum(1.0, f64::EPSILON / 4.0), None);
        assert_eq!(exact_sum(f64::MAX, f64::MAX), None);
        assert_eq!(exact_sum(f64::MIN_POSITIVE, -f64::MIN_POSITIVE), Some(0.0));
    }
}
