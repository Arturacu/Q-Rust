//! Exact recovery of the binary ripple templates for coined walks on a cycle.
//!
//! The input has a Hadamard on the coin followed by an increment controlled
//! on coin=1 and a decrement controlled on coin=0. We match the complete
//! flattened sequence, including the gate parameters and the operand roles.
//! Fourier diagonalization then puts each shift between the same forward
//! and inverse QFT. The interior QFTs cancel since they act on the position
//! register and therefore commute with the coin Hadamards.

use super::numerical_policy;
use super::phase_tree_line::physical_path;
use super::property_set::PropertySet;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::PI;

const MAX_WIDTH: usize = 24;
const MCX_DATA: &[u8] = include_bytes!("structured_walk_mcx.bin");
const OFFSET_BYTES: usize = (MAX_WIDTH - 1) * 4;
const NO_WIRE: usize = usize::MAX;

pub(super) struct WalkRoute {
    pub circuit: Circuit,
    pub initial: Vec<usize>,
    pub final_layout: Vec<usize>,
    pub steps: usize,
    /// Count of parameterized source/candidate gates whose angle is a
    /// binary64 dyadic multiple of pi. Each differs from its ideal angle
    /// by less than EPSILON, so this bounds the operator error by a sum.
    pub rounded_angles: usize,
}

struct Walk {
    nodes: Vec<usize>,
    coin: usize,
    steps: usize,
}

fn dyadic_pi(shift: usize) -> f64 {
    debug_assert!(shift < 64);
    PI / ((1_u64 << shift) as f64)
}

fn offset(index: usize) -> usize {
    let start = 4 * index;
    u32::from_be_bytes(
        MCX_DATA[start..start + 4]
            .try_into()
            .expect("MCX data offset"),
    ) as usize
}

fn visit_mcx(
    roles: &[usize],
    visitor: &mut impl FnMut(GateType, &[usize], &[f64]) -> Option<()>,
) -> Option<()> {
    let index = roles.len().checked_sub(3)?;
    let body = &MCX_DATA[OFFSET_BYTES + offset(index)..OFFSET_BYTES + offset(index + 1)];
    // Each record is [opcode, operand 0, operand 1 or 255, signed angle].
    // A nonzero angle's low bits are one plus the dyadic denominator power.
    for record in body.chunks_exact(4) {
        let first = roles[record[1] as usize];
        let wires = [
            first,
            if record[2] == 255 {
                NO_WIRE
            } else {
                roles[record[2] as usize]
            },
        ];
        let arity = 1 + usize::from(wires[1] != NO_WIRE);
        let angle = if record[3] == 0 {
            0.0
        } else {
            let magnitude = dyadic_pi((record[3] as usize & 127) - 1);
            if record[3] & 128 == 0 {
                magnitude
            } else {
                -magnitude
            }
        };
        let single = [angle];
        let u = [0.0, 0.0, angle];
        let (kind, params): (GateType, &[f64]) = match record[0] {
            1 => (GateType::H, &[]),
            2 => (GateType::X, &[]),
            3 => (GateType::CX, &[]),
            4 => (GateType::T, &[]),
            5 => (GateType::Tdg, &[]),
            6 => (GateType::RX, &single),
            7 => (GateType::RZ, &single),
            8 => (GateType::U, &u),
            9 => (GateType::S, &[]),
            10 => (GateType::Sdg, &[]),
            11 => (GateType::SX, &[]),
            _ => unreachable!("Invalid built-in MCX template opcode"),
        };
        visitor(kind, &wires[..arity], params)?;
    }
    Some(())
}

fn visit_shift(
    nodes: usize,
    visitor: &mut impl FnMut(GateType, &[usize], &[f64]) -> Option<()>,
) -> Option<()> {
    for target in 0..nodes - 1 {
        let mut rung = [0; MAX_WIDTH];
        rung[0] = nodes; // Coin control.
        let len = nodes - target + 1;
        for (slot, control) in rung[1..len - 1].iter_mut().zip(target + 1..nodes) {
            *slot = control;
        }
        rung[len - 1] = target;
        visit_mcx(&rung[..len], visitor)?;
    }
    visitor(GateType::CX, &[nodes, nodes - 1], &[])
}

fn visit_step(
    nodes: usize,
    visitor: &mut impl FnMut(GateType, &[usize], &[f64]) -> Option<()>,
) -> Option<()> {
    visitor(GateType::H, &[nodes], &[])?;
    visit_shift(nodes, visitor)?;
    visitor(GateType::X, &[nodes], &[])?;
    for role in 1..nodes {
        visitor(GateType::X, &[role], &[])?;
    }
    visit_shift(nodes, visitor)?;
    for role in 1..=nodes {
        visitor(GateType::X, &[role], &[])?;
    }
    Some(())
}

fn recognize(source: &Circuit) -> Option<Walk> {
    let width = source.num_qubits;
    if !(3..=MAX_WIDTH).contains(&width) || source.operations.is_empty() {
        return None;
    }
    let mut unmatched = source.operations.as_slice();
    let mut roles = [NO_WIRE; MAX_WIDTH];
    let mut occupied = [false; MAX_WIDTH];
    let mut steps = 0;
    while !unmatched.is_empty() {
        visit_step(width - 1, &mut |kind, wires, angles| {
            let Some((
                Operation::Gate {
                    name,
                    qubits,
                    params,
                },
                tail,
            )) = unmatched.split_first()
            else {
                return None;
            };
            if *name != kind
                || qubits.len() != wires.len()
                || params.len() != angles.len()
                || params
                    .iter()
                    .zip(angles)
                    .any(|(actual, expected)| actual.to_bits() != expected.to_bits())
            {
                return None;
            }
            for (&expect, &actual) in wires.iter().zip(qubits) {
                if actual >= width {
                    return None;
                }
                let binding = &mut roles[expect];
                if *binding == NO_WIRE && !occupied[actual] {
                    *binding = actual;
                    occupied[actual] = true;
                } else if *binding != actual {
                    return None;
                }
            }
            unmatched = tail;
            Some(())
        })?;
        steps += 1;
    }
    let (coin, nodes) = roles[..width].split_last()?;
    Some(Walk {
        nodes: nodes.to_vec(),
        coin: *coin,
        steps,
    })
}

fn gate(kind: GateType, wires: &[usize], params: &[f64]) -> Operation {
    Operation::Gate {
        name: kind,
        qubits: wires.to_vec(),
        params: params.to_vec(),
    }
}

fn h(out: &mut Vec<Operation>, wire: usize) {
    out.push(gate(GateType::H, &[wire], &[]));
}

fn rz(out: &mut Vec<Operation>, wire: usize, angle: f64) {
    out.push(gate(GateType::RZ, &[wire], &[angle]));
}

fn cx(out: &mut Vec<Operation>, control: usize, target: usize) {
    out.push(gate(GateType::CX, &[control, target], &[]));
}

fn controlled_phase(out: &mut Vec<Operation>, control: usize, target: usize, phase: f64) {
    let half = phase * 0.5;
    rz(out, control, half);
    rz(out, target, half);
    cx(out, control, target);
    rz(out, target, -half);
    cx(out, control, target);
}

fn crossing(out: &mut Vec<Operation>, left: usize, right: usize, phase: f64) {
    // The middle rotation sees a XOR b. After three CXs the left wire
    // contains b. Together the three rotations implement e^(i phase*a*b)
    // up to a scalar, while the CXs exchange a and b.
    let half = phase * 0.5;
    if half != 0.0 {
        rz(out, left, half);
    }
    cx(out, left, right);
    if half != 0.0 {
        rz(out, right, -half);
    }
    cx(out, right, left);
    cx(out, left, right);
    if half != 0.0 {
        rz(out, left, half);
    }
}

fn inverse(gates: Vec<Operation>) -> impl Iterator<Item = Operation> {
    gates.into_iter().rev().map(|mut gate| {
        // The constructed Fourier circuit contains only H, RZ and CX.
        if let Operation::Gate { params, .. } = &mut gate {
            for angle in params {
                *angle = -*angle;
            }
        }
        gate
    })
}

fn complete(walk: &Walk, out: &mut Vec<Operation>) {
    for (high, &wire) in walk.nodes.iter().enumerate() {
        h(out, wire);
        for (relative, &other) in walk.nodes[high + 1..].iter().enumerate() {
            controlled_phase(out, wire, other, dyadic_pi(relative + 1));
        }
    }
    let forward = out.clone();
    let count = walk.nodes.len();
    for _ in 0..walk.steps {
        h(out, walk.coin);
        for (role, &wire) in walk.nodes.iter().enumerate() {
            let angle = dyadic_pi(count - 1 - role);
            rz(out, wire, -angle);
            // The highest Fourier bit has a conditional phase of 2π.
            if role != count - 1 {
                controlled_phase(out, walk.coin, wire, 2.0 * angle);
            }
        }
    }
    out.extend(inverse(forward));
}

fn line_qft(path: &[usize], out: &mut Vec<Operation>) {
    let count = path.len();
    // As in the nearest-neighbor phase-tree route, rank i and rank j cross
    // at wave i+j. The Hadamard on rank i fits at the idle left endpoint
    // at wave 2i, between its incoming and outgoing crossings.
    for wave in 0..2 * count - 1 {
        if wave % 2 == 0 {
            h(out, path[0]);
        }
        for i in wave.saturating_sub(count - 1)..wave.div_ceil(2) {
            let edge = wave - 2 * i;
            crossing(out, path[edge - 1], path[edge], dyadic_pi(edge));
        }
    }
}

fn linear(walk: &Walk, path: &[usize], out: &mut Vec<Operation>) -> (Vec<usize>, Vec<usize>) {
    let count = walk.nodes.len();
    let mut initial = vec![0; path.len()];
    let mut final_layout = vec![0; path.len()];
    for (role, &wire) in walk.nodes.iter().enumerate() {
        initial[wire] = path[role];
    }
    initial[walk.coin] = path[count];
    line_qft(&path[..count], out);
    let mut coin = count;
    for _ in 0..walk.steps {
        h(out, path[coin]);
        let coin_at_right = coin == count;
        for _ in 0..count {
            let (neighbor, rank) = if coin_at_right {
                (coin - 1, coin - 1)
            } else {
                (coin + 1, coin)
            };
            // The QFT crossing network reverses the position labels. The
            // coin sweep shifts them together without reordering them.
            let angle = dyadic_pi(rank);
            rz(out, path[neighbor], -angle);
            let phase = if rank == 0 { 0.0 } else { 2.0 * angle };
            crossing(out, path[coin], path[neighbor], phase);
            coin = neighbor;
        }
    }
    let offset = usize::from(coin == 0);
    let mut forward = Vec::new();
    line_qft(&path[offset..offset + count], &mut forward);
    out.extend(inverse(forward));
    for (role, &wire) in walk.nodes.iter().enumerate() {
        final_layout[wire] = path[role + offset];
    }
    final_layout[walk.coin] = path[coin];
    (initial, final_layout)
}

pub(super) fn try_route(source: &Circuit, backend: &Backend) -> Option<WalkRoute> {
    let width = source.num_qubits;
    if backend.num_qubits != width {
        return None;
    }
    let walk = recognize(source)?;
    let mut circuit = Circuit::new(width, source.num_cbits);
    let (initial, final_layout) = if let Some(path) = physical_path(backend) {
        linear(&walk, &path, &mut circuit.operations)
    } else if (0..width).all(|a| (0..width).all(|b| a == b || backend.has_directed_edge(a, b))) {
        complete(&walk, &mut circuit.operations);
        let initial: Vec<_> = (0..width).collect();
        (initial.clone(), initial)
    } else {
        return None;
    };
    let rounded_angles = source
        .operations
        .iter()
        .chain(&circuit.operations)
        .filter(|gate| matches!(gate, Operation::Gate { params, .. } if !params.is_empty()))
        .count();
    Some(WalkRoute {
        circuit,
        initial,
        final_layout,
        steps: walk.steps,
        rounded_angles,
    })
}

pub(super) fn try_admit(source: &Circuit, backend: &Backend) -> Option<(Circuit, PropertySet)> {
    if source.num_qubits < 6 {
        return None;
    }
    let route = try_route(source, backend)?;
    let cx_count = |circuit: &Circuit| {
        circuit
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
    };
    if cx_count(&route.circuit).checked_mul(3)? >= cx_count(source) {
        return None;
    }
    let mut properties = PropertySet::new();
    // The angles are powers-of-two scalings of the usual binary64 pi.
    // A parameter perturbation of one EPSILON also bounds the operator
    // error of the corresponding RZ (or diagonal U gate). Charge the
    // aggregate perturbation in pieces within the existing local limit.
    if !numerical_policy::reserve_rotation_units(&mut properties, route.rounded_angles) {
        return None;
    }
    properties.insert("initial_layout", route.initial);
    properties.insert("final_layout", route.final_layout);
    properties.insert("structured_walk_steps", route.steps);
    properties.insert("layout_route_evaluations", 0usize);
    Some((route.circuit, properties))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulator::{try_circuit_to_unitary, try_extract_logical_unitary};
    use nalgebra::DMatrix;
    use num_complex::Complex64;

    fn expanded(roles: &[usize], steps: usize) -> Circuit {
        let mut circuit = Circuit::new(roles.len(), 0);
        for _ in 0..steps {
            visit_step(roles.len() - 1, &mut |kind, wires, angles| {
                let mapped: Vec<_> = wires.iter().map(|&wire| roles[wire]).collect();
                circuit.add_op(gate(kind, &mapped, angles));
                Some(())
            })
            .unwrap();
        }
        circuit
    }

    fn reference(roles: &[usize], steps: usize) -> DMatrix<Complex64> {
        let (&coin, nodes) = roles.split_last().unwrap();
        let width = roles.len();
        let dimension = 1 << width;
        let cycle_length = 1 << nodes.len();
        let mut one_step = DMatrix::zeros(dimension, dimension);
        let factor = std::f64::consts::FRAC_1_SQRT_2;
        for word in 0..dimension {
            let position = nodes
                .iter()
                .fold(0, |rank, wire| rank * 2 + ((word >> wire) & 1));
            for branch in 0..2 {
                let increment = if branch == 0 { cycle_length - 1 } else { 1 };
                let next = (position + increment) % cycle_length;
                let image = nodes
                    .iter()
                    .rev()
                    .enumerate()
                    .fold(branch << coin, |basis, (rank, wire)| {
                        basis | (((next >> rank) & 1) << wire)
                    });
                let sign = if word >> coin & branch == 1 {
                    -1.0
                } else {
                    1.0
                };
                one_step[(image, word)] = Complex64::new(sign * factor, 0.0);
            }
        }
        let mut result = DMatrix::identity(dimension, dimension);
        for _ in 0..steps {
            result = &one_step * result;
        }
        result
    }

    #[test]
    fn both_topologies_preserve_mapped_walk_operator() {
        for width in 3..=5 {
            let roles: Vec<_> = (0..width).rev().collect();
            for steps in 1..=4 {
                let original = expanded(&roles, steps);
                let expected = reference(&roles, steps);
                let raw = try_circuit_to_unitary(&original).unwrap();
                assert!(
                    super::super::numerical_policy::phase_residual(&expected, &raw)
                        .is_some_and(|distance| distance < 1e-7)
                );
                for backend in [Backend::linear(width), Backend::all_to_all(width)] {
                    let got = try_route(&original, &backend).unwrap();
                    assert_eq!(got.steps, steps);
                    assert!(got.rounded_angles > 0);
                    for op in &got.circuit.operations {
                        if let Operation::Gate {
                            name: GateType::CX,
                            qubits,
                            ..
                        } = op
                        {
                            assert!(backend.has_directed_edge(qubits[0], qubits[1]));
                        }
                    }
                    let physical = try_circuit_to_unitary(&got.circuit).unwrap();
                    let logical = try_extract_logical_unitary(
                        &physical,
                        width,
                        &got.initial,
                        &got.final_layout,
                    )
                    .unwrap();
                    assert!(
                        super::super::numerical_policy::phase_residual(&expected, &logical)
                            .is_some_and(|distance| distance < 1e-7)
                    );
                }
            }
        }
    }

    #[test]
    fn rejects_angle_drift_and_incomplete_or_unsupported_walk() {
        let width = 4;
        let source = expanded(&[0, 1, 2, 3], 3);
        let backend = Backend::linear(width);
        let expected = try_route(&source, &backend).unwrap();
        assert_eq!(expected.initial, [0, 1, 2, 3]);
        assert_eq!(expected.final_layout, [1, 2, 3, 0]);
        assert!(try_route(&source, &Backend::ring(width)).is_none());
        let mut changed = source.clone();
        for op in &mut changed.operations {
            if let Operation::Gate { params, .. } = op {
                if let Some(value) = params.iter_mut().find(|x| **x != 0.0) {
                    *value = f64::from_bits(value.to_bits() ^ 1);
                    break;
                }
            }
        }
        assert!(try_route(&changed, &backend).is_none());
        let mut cut = source;
        cut.operations.pop();
        assert!(try_route(&cut, &backend).is_none());
    }

    #[test]
    fn configured_compilation_keeps_the_mapped_walk_and_readout() {
        use crate::transpiler::{transpile_with_report, TranspilerConfig};

        let width = 6;
        let roles: Vec<_> = (0..width).collect();
        let source = expanded(&roles, 3);
        let qasm = source.to_qasm(None).replace("\nu(", "\nu3(");
        let mut parsed = crate::parser::parse_qasm(&qasm).unwrap();
        parsed.num_cbits = 1;
        parsed.add_op(Operation::Measure { qubit: 0, cbit: 0 });
        let config = TranspilerConfig::builder()
            .optimization_level(3)
            .backend(Backend::linear(width))
            .recover_phase_gadgets(false)
            .structured_walk(true)
            .build();
        let (mut output, report) = transpile_with_report(&parsed, Some(config)).unwrap();
        assert_eq!(report.structured_walk_steps, Some(3));
        assert_eq!(report.phase_gadgets_recovered, Some(0));
        assert_eq!(report.phase_gadgets_recovered_z_core, Some(0));
        assert_eq!(report.phase_gadgets_recovered_x_core, Some(0));
        let final_layout = report.final_layout.unwrap();
        assert!(matches!(
            output.operations.pop(),
            Some(Operation::Measure { qubit, cbit: 0 }) if qubit == final_layout[0]
        ));
        let physical = try_circuit_to_unitary(&output).unwrap();
        let logical = try_extract_logical_unitary(
            &physical,
            width,
            &report.initial_layout.unwrap(),
            &final_layout,
        )
        .unwrap();
        assert!(
            numerical_policy::phase_residual(&reference(&roles, 3), &logical)
                .is_some_and(|distance| distance < 1e-7)
        );
    }
}
