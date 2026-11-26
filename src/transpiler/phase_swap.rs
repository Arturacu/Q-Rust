//! Joint lowering of a routed controlled phase and a physical SWAP to U and CX.

use super::pass::Pass;
use super::property_set::PropertySet;
use crate::ir::{Circuit, GateType, Operation};

#[derive(Debug, Clone, Copy)]
pub(crate) struct PhaseSwapLoweringPass;

const COUNT: &str = "phase_swap_pairs_lowered";

fn pair_half(previous: &Operation, current: &Operation) -> Option<f64> {
    let (
        Operation::Gate {
            name: left,
            params: p,
            ..
        },
        Operation::Gate {
            name: right,
            params: q,
            ..
        },
    ) = (previous, current)
    else {
        return None;
    };
    let theta = match (left, right, p.as_slice(), q.as_slice()) {
        (GateType::CU1, GateType::SWAP, &[s], &[]) | (GateType::SWAP, GateType::CU1, &[], &[s]) => {
            s
        }
        _ => return None,
    };
    let half = theta * 0.5;
    // Avoid rounding odd subnormal angles when splitting the phase.
    (theta.is_finite() && half + half == theta).then_some(half)
}

fn phase(wire: usize, angle: f64) -> Operation {
    Operation::Gate {
        name: GateType::U,
        qubits: vec![wire],
        params: vec![0.0, 0.0, angle],
    }
}

fn cx(control: usize, target: usize) -> Operation {
    Operation::Gate {
        name: GateType::CX,
        qubits: vec![control, target],
        params: vec![],
    }
}

impl Pass for PhaseSwapLoweringPass {
    fn name(&self) -> &str {
        "PhaseSwapLoweringPass"
    }

    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        self.try_run(circuit, properties)
            .unwrap_or_else(|_| circuit.clone())
    }

    fn try_run(
        &self,
        circuit: &Circuit,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        properties.insert(COUNT, 0usize);
        if !circuit.operations.iter().any(|op| {
            matches!(
                op,
                Operation::Gate {
                    name: GateType::CU1,
                    ..
                }
            )
        }) || !circuit.operations.iter().any(|op| {
            matches!(
                op,
                Operation::Gate {
                    name: GateType::SWAP,
                    ..
                }
            )
        }) {
            return Ok(circuit.clone());
        }
        super::validate_circuit_structure(circuit)?;
        let mut nearest = vec![None; circuit.num_qubits];
        let mut removed = vec![false; circuit.operations.len()];
        let mut halves = vec![None; circuit.operations.len()];
        let mut count = 0;
        for (index, op) in circuit.operations.iter().enumerate() {
            let Operation::Gate { name, qubits, .. } = op else {
                nearest.fill(None);
                continue;
            };
            if matches!(name, GateType::CU1 | GateType::SWAP) {
                let (a, b) = (qubits[0], qubits[1]);
                if let (Some(prev), Some(other)) = (nearest[a], nearest[b]) {
                    if prev == other {
                        if let Some(half) = pair_half(&circuit.operations[prev], op) {
                            removed[prev] = true;
                            halves[index] = Some(half);
                            count += 1;
                            // Both operations have been consumed.
                            nearest[a] = None;
                            nearest[b] = None;
                            continue;
                        }
                    }
                }
                nearest[a] = Some(index);
                nearest[b] = Some(index);
            } else {
                for &q in qubits {
                    nearest[q] = None;
                }
            }
        }
        if count == 0 {
            return Ok(circuit.clone());
        }
        let mut output = Circuit::new(circuit.num_qubits, circuit.num_cbits);
        output.custom_gates = circuit.custom_gates.clone();
        output
            .operations
            .reserve(circuit.operations.len() + 4 * count);
        for (i, op) in circuit.operations.iter().enumerate() {
            if let Some(s) = halves[i] {
                let (a, b) = (op.qubits()[0], op.qubits()[1]);
                // For |a,b>, the three CXs exchange the bits. The phase on
                // the first wire at the end sees b, giving s[a-(a xor b)+b].
                output.operations.extend([
                    phase(a, s),
                    cx(a, b),
                    phase(b, -s),
                    cx(b, a),
                    cx(a, b),
                    phase(a, s),
                ]);
            } else if !removed[i] {
                output.add_op(op.clone());
            }
        }
        properties.insert(COUNT, count);
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    fn two(name: GateType, wires: [usize; 2], params: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: wires.to_vec(),
            params: params.to_vec(),
        }
    }

    // Independent monomial-matrix columns. This reads gate definitions
    // directly as bit actions and phases without invoking compiler lowering.
    fn column(circuit: &Circuit, mut basis: usize) -> (usize, Complex64) {
        let mut coefficient = Complex64::new(1.0, 0.0);
        for op in &circuit.operations {
            let Operation::Gate {
                name,
                qubits,
                params,
            } = op
            else {
                panic!("unexpected operation")
            };
            let bit = |q: usize| 1usize << q;
            match name {
                GateType::CU1 => {
                    if qubits.iter().all(|&q| basis & bit(q) != 0) {
                        coefficient *= Complex64::from_polar(1.0, params[0]);
                    }
                }
                GateType::SWAP => {
                    let (a, b) = (bit(qubits[0]), bit(qubits[1]));
                    if (basis & a == 0) != (basis & b == 0) {
                        basis ^= a | b;
                    }
                }
                GateType::CX => {
                    if basis & bit(qubits[0]) != 0 {
                        basis ^= bit(qubits[1]);
                    }
                }
                GateType::U => {
                    assert_eq!(&params[..2], &[0.0, 0.0]);
                    if basis & bit(qubits[0]) != 0 {
                        coefficient *= Complex64::from_polar(1.0, params[2]);
                    }
                }
                _ => panic!("unexpected gate"),
            }
        }
        (basis, coefficient)
    }

    #[test]
    fn either_order_and_wire_orientation_has_the_full_expected_unitary() {
        for theta in [
            0.0,
            -0.0,
            0.31,
            -1.27,
            1e-16,
            std::f64::consts::PI,
            std::f64::consts::TAU,
        ] {
            for cp_wires in [[0, 2], [2, 0]] {
                for swap_wires in [[0, 2], [2, 0]] {
                    for cp_first in [true, false] {
                        let mut src = Circuit::new(3, 0);
                        let p = two(GateType::CU1, cp_wires, &[theta]);
                        let s = two(GateType::SWAP, swap_wires, &[]);
                        let (first, second) = if cp_first { (p, s) } else { (s, p) };
                        src.operations = vec![first, phase(1, 0.37), second];
                        let mut props = PropertySet::new();
                        let layout = vec![2usize, 0, 1];
                        props.insert("final_layout", layout.clone());
                        let result = PhaseSwapLoweringPass.try_run(&src, &mut props).unwrap();
                        assert_eq!(props.get::<usize>(COUNT), Some(&1));
                        assert_eq!(props.get::<Vec<usize>>("final_layout"), Some(&layout));
                        assert_eq!(result.operations.len(), 7);
                        assert_eq!(
                            result
                                .operations
                                .iter()
                                .filter(|op| matches!(
                                    op,
                                    Operation::Gate {
                                        name: GateType::CX,
                                        ..
                                    }
                                ))
                                .count(),
                            3
                        );
                        for ket in 0..8 {
                            let (old_bits, old_phase) = column(&src, ket);
                            let (new_bits, new_phase) = column(&result, ket);
                            assert_eq!(old_bits, new_bits);
                            assert!((old_phase - new_phase).norm() < 2e-14);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn only_unconsumed_pairs_adjacent_on_both_wires_are_lowered() {
        let p = two(GateType::CU1, [0, 2], &[0.66]);
        let s = two(GateType::SWAP, [2, 0], &[]);
        let mut src = Circuit::new(3, 0);
        let mut props = PropertySet::new();
        for fence in [
            phase(0, 0.2),
            phase(2, 0.3),
            cx(1, 0),
            Operation::Barrier { qubits: vec![1] },
            Operation::Reset { qubit: 1 },
        ] {
            src.operations = vec![p.clone(), fence, s.clone()];
            assert_eq!(PhaseSwapLoweringPass.run(&src, &mut props), src);
            assert_eq!(props.get::<usize>(COUNT), Some(&0));
        }
        src.operations = vec![p.clone(), two(GateType::SWAP, [1, 2], &[])];
        assert_eq!(PhaseSwapLoweringPass.run(&src, &mut props), src);
        src.operations = vec![s.clone(), p, s];
        let result = PhaseSwapLoweringPass.run(&src, &mut props);
        assert_eq!(props.get::<usize>(COUNT), Some(&1));
        for ket in 0..8 {
            let (a, z) = column(&src, ket);
            let (b, w) = column(&result, ket);
            assert_eq!(a, b);
            assert!((z - w).norm() < 2e-14);
        }
    }

    #[test]
    fn unrepresentable_half_or_malformed_gate_cannot_be_lowered() {
        let mut src = Circuit::new(2, 0);
        let mut props = PropertySet::new();
        src.operations = vec![
            two(GateType::CU1, [0, 1], &[f64::from_bits(1)]),
            two(GateType::SWAP, [0, 1], &[]),
        ];
        assert_eq!(
            PhaseSwapLoweringPass.try_run(&src, &mut props).unwrap(),
            src
        );
        src.operations[0] = two(GateType::CU1, [0, 1], &[f64::INFINITY]);
        assert!(PhaseSwapLoweringPass.try_run(&src, &mut props).is_err());
        src.operations[0] = two(GateType::CU1, [0, 2], &[1.0]);
        assert!(PhaseSwapLoweringPass.try_run(&src, &mut props).is_err());
    }
}
