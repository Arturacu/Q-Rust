//! Recover exact parity-phase interactions before hardware routing.
//!
//! CX(c,t) RZ_t(theta) CX(c,t) = exp(-i theta Z_c Z_t / 2).
//! CX(c,t) RX_c(theta) CX(c,t) = exp(-i theta X_c X_t / 2).
//! A full H-on-both-wires shell exchanges ZZ and XX. Only ZZ is diagonal.
//! Recover the interaction before routing, preserving its signed angle.
//! Phase-gadget representations are established; see Cowtan et al.,
//! "Phase Gadget Synthesis for Shallow Circuits", EPTCS 318 (2020),
//! <https://arxiv.org/abs/1906.01734>. This pass implements the two-wire identity.

use crate::ir::{Circuit, GateType, Operation};
use crate::transpiler::pass::Pass;
use crate::transpiler::property_set::PropertySet;

/// Pre-routing policy for two-wire parity rotations. Each switch controls an
/// exact local identity; downstream routing and decomposition are unchanged.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParityRecoveryPolicy {
    pub recognize_x: bool,
    pub fold_z_shells: bool,
    pub fold_x_shells: bool,
}

impl Default for ParityRecoveryPolicy {
    fn default() -> Self {
        Self {
            recognize_x: true,
            fold_z_shells: false,
            fold_x_shells: true,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RecoverPhaseGadgetsPass;

// Return the nearest operation on each of the first two operands. Record
// every operand of higher-arity gates, and fence every wire at non-gates.
fn advance(nearest: &mut [usize], index: usize, op: &Operation, absent: usize) -> [usize; 2] {
    let mut neighbors = [absent; 2];
    if let Operation::Gate { qubits, .. } = op {
        for (slot, &wire) in qubits.iter().enumerate() {
            if slot < 2 {
                neighbors[slot] = nearest[wire];
            }
            nearest[wire] = index;
        }
    } else {
        nearest.fill(index);
    }
    neighbors
}

/// Exact P(s) spelling in the U basis. Avoid summing two arbitrary floating
/// angles or classifying nearly diagonal rotations as diagonal.
pub(super) fn basis_phase(op: &Operation) -> Option<(usize, f64)> {
    let Operation::Gate {
        name: GateType::U,
        qubits,
        params,
    } = op
    else {
        return None;
    };
    let (&[wire], &[theta, phi, lambda]) = (qubits.as_slice(), params.as_slice()) else {
        return None;
    };
    if theta != 0.0 {
        return None;
    }
    let angle = if phi == 0.0 {
        lambda
    } else if lambda == 0.0 {
        phi
    } else {
        return None;
    };
    angle.is_finite().then_some((wire, angle))
}

fn cx_operands(op: &Operation) -> Option<[usize; 2]> {
    let Operation::Gate {
        name: GateType::CX,
        qubits,
        ..
    } = op
    else {
        return None;
    };
    qubits.as_slice().try_into().ok()
}

/// Invert qelib1's CU1 decomposition on the two dependency chains:
/// P_c(s) CX(c,t) P_t(-s) CX(c,t) P_t(s) = CU1(2s).
/// A basis state |a,b> acquires phase s [a - (a xor b) + b] = 2s ab.
/// For U-basis P gates the identity preserves the full operator. A caller
/// supplying RZ markers must restore the three original RZ scalar factors.
pub(super) fn recover_controlled_phases(
    circuit: &Circuit,
    read_phase: impl Fn(&Operation) -> Option<(usize, f64)> + Copy,
) -> Option<(Circuit, usize)> {
    let ops = &circuit.operations;
    let n = ops.len();
    if n < 5 || !ops.iter().any(|op| read_phase(op).is_some()) {
        return None;
    }
    let mut nearest = vec![n; circuit.num_qubits];
    let mut successors = vec![[n; 2]; n];
    for (index, op) in ops.iter().enumerate().rev() {
        successors[index] = advance(&mut nearest, index, op, n);
    }

    let mut consumed = vec![false; n];
    let mut replacements = vec![None; n];
    let mut count = 0;
    for (start, op) in ops.iter().enumerate() {
        if consumed[start] {
            continue;
        }
        let Some((wire, angle)) = read_phase(op) else {
            continue;
        };
        let opening = successors[start][0];
        let Some([control, target]) = ops.get(opening).and_then(cx_operands) else {
            continue;
        };
        if control != wire || consumed[opening] {
            continue;
        }
        let [closing, middle] = successors[opening];
        if ops.get(middle).and_then(read_phase) != Some((target, -angle))
            || ops.get(closing).and_then(cx_operands) != Some([control, target])
            || successors[middle][0] != closing
        {
            continue;
        }
        let trailing = successors[closing][1];
        let doubled = angle * 2.0;
        if ops.get(trailing).and_then(read_phase) != Some((target, angle))
            || !doubled.is_finite()
            || consumed[middle]
            || consumed[closing]
            || consumed[trailing]
        {
            continue;
        }
        for index in [start, opening, middle, closing, trailing] {
            consumed[index] = true;
        }
        replacements[opening] = Some(doubled);
        count += 1;
    }
    if count == 0 {
        return None;
    }
    let mut output = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    output.custom_gates = circuit.custom_gates.clone();
    output.operations.reserve(n - 4 * count);
    for (index, op) in ops.iter().enumerate() {
        if let Some(theta) = replacements[index] {
            output.add_op(Operation::Gate {
                name: GateType::CU1,
                qubits: op.qubits().to_vec(),
                params: vec![theta],
            });
        } else if !consumed[index] {
            output.add_op(op.clone());
        }
    }
    Some((output, count))
}

impl RecoverPhaseGadgetsPass {
    fn recover_z_parities(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        let n = circuit.operations.len();
        // Next operation on each operand, with every non-gate operation a
        // global fence. Disjoint gates can be skipped without repeated scans.
        let mut next = vec![n; circuit.num_qubits];
        let mut successors = vec![[n; 2]; n];
        for (i, op) in circuit.operations.iter().enumerate().rev() {
            if let Operation::Gate { qubits, .. } = op {
                for (slot, &q) in qubits.iter().take(2).enumerate() {
                    successors[i][slot] = next[q];
                }
                for &q in qubits {
                    next[q] = i;
                }
            } else {
                next.fill(i);
            }
        }
        let mut removed = vec![false; n];
        let mut replacements = vec![None; n];
        let mut recovered = 0usize;
        for (i, op) in circuit.operations.iter().enumerate() {
            if removed[i] {
                continue;
            }
            let Operation::Gate {
                name: GateType::CX,
                qubits: pair,
                ..
            } = op
            else {
                continue;
            };
            if pair.len() != 2 {
                continue;
            }
            let middle = successors[i][0].min(successors[i][1]);
            let Some(Operation::Gate {
                name: GateType::RZ,
                qubits,
                params,
            }) = circuit.operations.get(middle)
            else {
                continue;
            };
            if qubits.as_slice() != [pair[1]] || params.len() != 1 || !params[0].is_finite() {
                continue;
            }
            let end = successors[i][0].min(successors[middle][0]);
            let Some(Operation::Gate {
                name: GateType::CX,
                qubits: closing_pair,
                ..
            }) = circuit.operations.get(end)
            else {
                continue;
            };
            if closing_pair != pair {
                continue;
            }
            replacements[i] = Some(Operation::Gate {
                name: GateType::RZZ,
                qubits: pair.clone(),
                params: params.clone(),
            });
            removed[middle] = true;
            removed[end] = true;
            recovered += 1;
        }
        let mut output = circuit.clone();
        output.operations = circuit
            .operations
            .iter()
            .enumerate()
            .filter_map(|(i, op)| {
                if removed[i] {
                    None
                } else {
                    Some(replacements[i].take().unwrap_or_else(|| op.clone()))
                }
            })
            .collect();
        properties.insert("phase_gadgets_recovered", recovered);
        properties.insert("phase_gadgets_recovered_z_core", recovered);
        properties.insert("phase_gadgets_recovered_x_core", 0usize);
        output
    }

    fn recover(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        let policy = properties
            .get::<ParityRecoveryPolicy>("parity_recovery_policy")
            .copied()
            .unwrap_or_default();
        // Keep the released Z-only implementation for inputs on which the
        // extra X transform cannot fire and Z shells are kept as written.
        if !policy.fold_z_shells
            && (!policy.recognize_x
                || !circuit.operations.iter().any(|op| {
                    matches!(
                        op,
                        Operation::Gate {
                            name: GateType::RX,
                            ..
                        }
                    )
                }))
        {
            return Self::recover_z_parities(circuit, properties);
        }
        let n = circuit.operations.len();
        let mut nearest = vec![n; circuit.num_qubits];
        let mut successors = vec![[n; 2]; n];
        for (i, op) in circuit.operations.iter().enumerate().rev() {
            successors[i] = advance(&mut nearest, i, op, n);
        }
        nearest.fill(n);
        let mut removed = vec![false; n];
        let mut replacements = vec![None; n];
        let mut z_cores = 0usize;
        let mut x_cores = 0usize;
        for (i, op) in circuit.operations.iter().enumerate() {
            let before = advance(&mut nearest, i, op, n);
            if removed[i] {
                continue;
            }
            let Operation::Gate {
                name: GateType::CX,
                qubits: pair,
                ..
            } = op
            else {
                continue;
            };
            if pair.len() != 2 {
                continue;
            }
            let middle = successors[i][0].min(successors[i][1]);
            let Some(Operation::Gate {
                name,
                qubits,
                params,
            }) = circuit.operations.get(middle)
            else {
                continue;
            };
            let rotated = match name {
                GateType::RZ if qubits.as_slice() == [pair[1]] => 1,
                GateType::RX if policy.recognize_x && qubits.as_slice() == [pair[0]] => 0,
                _ => continue,
            };
            // The same CX must follow the rotation on both operand chains.
            let end = successors[i][1 - rotated];
            if end != successors[middle][0] {
                continue;
            }
            let Some(Operation::Gate {
                name: GateType::CX,
                qubits: closing_pair,
                ..
            }) = circuit.operations.get(end)
            else {
                continue;
            };
            if closing_pair != pair {
                continue;
            }
            let shell = [before[0], before[1], successors[end][0], successors[end][1]];
            let fold_shell = if rotated == 1 {
                policy.fold_z_shells
            } else {
                policy.fold_x_shells
            };
            let wrapped = fold_shell
                && shell.iter().all(|&index| {
                    index < n
                        && !removed[index]
                        && matches!(
                            circuit.operations[index],
                            Operation::Gate {
                                name: GateType::H,
                                ..
                            }
                        )
                });
            if wrapped {
                for index in shell {
                    removed[index] = true;
                }
            }
            let z_core = rotated == 1;
            // Name both symmetric interactions in the same wire order for
            // the Z encoding and its H-conjugate, reversed-CX X encoding.
            let wires = if z_core {
                z_cores += 1;
                pair.clone()
            } else {
                x_cores += 1;
                vec![pair[1], pair[0]]
            };
            let interaction = if z_core != wrapped {
                GateType::RZZ
            } else {
                GateType::RXX
            };
            replacements[i] = Some(Operation::Gate {
                name: interaction,
                qubits: wires,
                params: params.clone(),
            });
            removed[middle] = true;
            removed[end] = true;
        }
        let mut output = circuit.clone();
        output.operations = circuit
            .operations
            .iter()
            .enumerate()
            .filter_map(|(i, op)| {
                if removed[i] {
                    None
                } else {
                    Some(replacements[i].take().unwrap_or_else(|| op.clone()))
                }
            })
            .collect();
        properties.insert("phase_gadgets_recovered", z_cores + x_cores);
        properties.insert("phase_gadgets_recovered_z_core", z_cores);
        properties.insert("phase_gadgets_recovered_x_core", x_cores);
        output
    }
}

impl Pass for RecoverPhaseGadgetsPass {
    fn name(&self) -> &str {
        "RecoverPhaseGadgetsPass"
    }

    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        match self.try_run(circuit, properties) {
            Ok(output) => output,
            Err(error) => {
                properties.insert("phase_gadgets_recovered", 0usize);
                properties.insert("phase_gadgets_recovered_z_core", 0usize);
                properties.insert("phase_gadgets_recovered_x_core", 0usize);
                properties.insert("controlled_phases_recovered", 0usize);
                properties.insert("phase_gadget_error", error.to_string());
                circuit.clone()
            }
        }
    }

    fn try_run(
        &self,
        circuit: &Circuit,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        crate::transpiler::validate_circuit_structure(circuit)?;
        properties.remove::<String>("phase_gadget_error");
        let named = recover_controlled_phases(circuit, basis_phase);
        let (source, controlled) = named.as_ref().map_or((circuit, 0), |(c, n)| (c, *n));
        let output = self.recover(source, properties);
        properties.insert("controlled_phases_recovered", controlled);
        if controlled > 0 {
            // Each recovered CU1 contains precisely one CX / diagonal phase / CX core.
            for key in ["phase_gadgets_recovered", "phase_gadgets_recovered_z_core"] {
                let original = properties.get::<usize>(key).copied().unwrap_or(0);
                properties.insert(key, original + controlled);
            }
        }
        if properties.get::<bool>("capture_phase_recovery") == Some(&true) {
            properties.insert("phase_recovery_output_qasm", output.to_qasm(None));
        }
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gate(name: GateType, qubits: &[usize], params: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: qubits.to_vec(),
            params: params.to_vec(),
        }
    }

    #[test]
    fn malformed_direct_run_is_conservative_and_does_not_panic() {
        for operations in [
            vec![gate(GateType::CX, &[0, 9], &[])],
            vec![gate(GateType::CX, &[0, 1], &[0.3])],
            vec![
                gate(GateType::CX, &[0, 1], &[]),
                gate(GateType::RZ, &[1], &[f64::NAN]),
                gate(GateType::CX, &[0, 1], &[]),
            ],
        ] {
            let mut circuit = Circuit::new(2, 0);
            circuit.operations = operations;
            let mut properties = PropertySet::new();
            let output = RecoverPhaseGadgetsPass.run(&circuit, &mut properties);
            assert_eq!(output.operations.len(), circuit.operations.len());
            assert_eq!(properties.get::<usize>("phase_gadgets_recovered"), Some(&0));
            assert!(properties.get::<String>("phase_gadget_error").is_some());
            assert!(RecoverPhaseGadgetsPass
                .try_run(&circuit, &mut properties)
                .is_err());
        }
    }

    #[test]
    fn recovery_skips_only_disjoint_gates_and_preserves_exact_angle() {
        let mut circuit = Circuit::new(3, 0);
        circuit.operations = vec![
            gate(GateType::CX, &[1, 0], &[]),
            gate(GateType::H, &[2], &[]),
            gate(GateType::RZ, &[0], &[-9.1]),
            gate(GateType::CX, &[1, 0], &[]),
        ];
        let mut properties = PropertySet::new();
        let output = RecoverPhaseGadgetsPass.run(&circuit, &mut properties);
        assert_eq!(
            output.operations,
            vec![
                gate(GateType::RZZ, &[1, 0], &[-9.1]),
                gate(GateType::H, &[2], &[])
            ]
        );
        assert_eq!(properties.get::<usize>("phase_gadgets_recovered"), Some(&1));
    }

    #[test]
    fn control_rotation_reversed_cx_third_wire_and_barriers_are_not_recovered() {
        for middle in [
            gate(GateType::RZ, &[0], &[0.31]),
            gate(GateType::RX, &[1], &[0.31]),
            gate(GateType::CX, &[1, 2], &[]),
            Operation::Barrier { qubits: vec![2] },
        ] {
            let mut circuit = Circuit::new(3, 0);
            circuit.operations = vec![
                gate(GateType::CX, &[0, 1], &[]),
                middle,
                gate(GateType::RZ, &[1], &[0.2]),
                gate(GateType::CX, &[0, 1], &[]),
            ];
            assert_eq!(
                RecoverPhaseGadgetsPass
                    .run(&circuit, &mut PropertySet::new())
                    .operations,
                circuit.operations
            );
        }
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![
            gate(GateType::CX, &[0, 1], &[]),
            gate(GateType::RZ, &[1], &[0.2]),
            gate(GateType::CX, &[1, 0], &[]),
        ];
        assert_eq!(
            RecoverPhaseGadgetsPass
                .run(&circuit, &mut PropertySet::new())
                .operations,
            circuit.operations
        );
    }
}
