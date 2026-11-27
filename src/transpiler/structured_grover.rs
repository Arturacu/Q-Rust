//! Compress repeated Grover reflection pairs using their two-dimensional action.
//!
//! A reversible basis change fixes the marked state and packs the uniform
//! state into the span of two basis states. The iterate acts as one rotation
//! on that span when the flag is set, and as one reflection when the flag is
//! clear. All remaining basis states are fixed (up to one global phase).

use super::phase_tree_line::physical_path;
use super::{numerical_policy, property_set::PropertySet};
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{PI, TAU};

const MIN_WIDTH: usize = 3;
const MAX_WIDTH: usize = 24;
const DATA: &[u8] = include_bytes!("structured_grover_patterns.bin");
const DIRTY_DATA: &[u8] = include_bytes!("structured_grover_dirty.bin");
const DIRTY_MAX_CONTROLS: usize = 12;
const MAX_POWER: usize = 4096;

struct PatternGate {
    kind: GateType,
    wires: [usize; 2],
    arity: usize,
    angles: [f64; 3],
    angle_count: usize,
}

fn integer(bytes: &[u8]) -> usize {
    bytes
        .iter()
        .fold(0, |word, &byte| (word << 8) | usize::from(byte))
}

fn pattern(data: &'static [u8], count: usize, index: usize) -> impl Iterator<Item = PatternGate> {
    let start = 2 + 4 * index;
    let offset = integer(&data[start..start + 4]);
    let end = integer(&data[start + 4..start + 8]);
    let header = 2 + 4 * (count + 1);
    let body_start = header + 8 * integer(&data[..2]);
    gates(
        &data[body_start + offset..body_start + end],
        &data[header..body_start],
    )
}

fn reflection_pattern(width: usize, synthesis: bool) -> impl Iterator<Item = PatternGate> {
    let count = 2 * (MAX_WIDTH - MIN_WIDTH + 1);
    pattern(
        DATA,
        count,
        2 * (width - MIN_WIDTH) + usize::from(synthesis),
    )
}

fn gates<'a>(bytes: &'a [u8], palette: &'a [u8]) -> impl Iterator<Item = PatternGate> + 'a {
    let mut remaining = bytes;
    std::iter::from_fn(move || {
        let &[opcode, first, second] = remaining.first_chunk()?;
        let (kind, angle_count) = match opcode {
            0 => (GateType::H, 0),
            1 => (GateType::X, 0),
            2 => (GateType::CX, 0),
            3 => (GateType::T, 0),
            4 => (GateType::Tdg, 0),
            5 => (GateType::RX, 1),
            6 => (GateType::RY, 1),
            7 => (GateType::RZ, 1),
            8 => (GateType::U, 3),
            9 => (GateType::S, 0),
            10 => (GateType::Sdg, 0),
            11 => (GateType::SX, 0),
            12 => (GateType::Z, 0),
            _ => unreachable!("Invalid Grover pattern opcode"),
        };
        let mut angles = [0.0; 3];
        for (i, angle) in angles[..angle_count].iter_mut().enumerate() {
            let index = 8 * integer(&remaining[3 + 2 * i..5 + 2 * i]);
            let bits = u64::from_be_bytes(palette[index..index + 8].try_into().unwrap());
            *angle = f64::from_bits(bits);
        }
        remaining = &remaining[3 + 2 * angle_count..];
        Some(PatternGate {
            kind,
            wires: [usize::from(first), usize::from(second)],
            arity: 1 + usize::from(second != 255),
            angles,
            angle_count,
        })
    })
}

fn gate(kind: GateType, wires: &[usize], params: &[f64]) -> Operation {
    Operation::Gate {
        name: kind,
        qubits: wires.to_vec(),
        params: params.to_vec(),
    }
}

fn expand<'a>(
    pattern: impl Iterator<Item = PatternGate> + 'a,
    roles: &'a [usize],
) -> impl Iterator<Item = Operation> + 'a {
    pattern.map(move |op| {
        let mut wires = [0; 2];
        for (wire, &role) in wires.iter_mut().zip(&op.wires[..op.arity]) {
            *wire = roles[role];
        }
        gate(op.kind, &wires[..op.arity], &op.angles[..op.angle_count])
    })
}

struct Reflection {
    roles: Vec<usize>,
    iterations: usize,
    source_cx: usize,
    source_angle_count: usize,
}

fn recognize(source: &Circuit) -> Option<Reflection> {
    let width = source.num_qubits;
    if !(MIN_WIDTH..=MAX_WIDTH).contains(&width) {
        return None;
    }
    let (prefix, tail) = source.operations.split_at_checked(width)?;
    let mut roles = Vec::with_capacity(width);
    let mut occupied = [false; MAX_WIDTH];
    for (rank, op) in prefix.iter().enumerate() {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        let &[wire] = qubits.as_slice() else {
            return None;
        };
        let expected = if rank == width - 1 {
            GateType::X
        } else {
            GateType::H
        };
        if *name != expected || !params.is_empty() || wire >= width || occupied[wire] {
            return None;
        }
        roles.push(wire);
        occupied[wire] = true;
    }
    let step: Vec<_> = reflection_pattern(width, false).skip(width).collect();
    let n = step.len();
    let iterations = tail.len() / n;
    if iterations == 0 || iterations > MAX_POWER || tail.len() % n != 0 {
        return None;
    }
    for block in tail.chunks_exact(n) {
        for (actual, expected) in block.iter().zip(&step) {
            let Operation::Gate {
                name,
                qubits,
                params,
            } = actual
            else {
                return None;
            };
            if *name != expected.kind
                || qubits.len() != expected.arity
                || params.len() != expected.angle_count
                || qubits
                    .iter()
                    .zip(&expected.wires)
                    .any(|(&q, &r)| q != roles[r])
                || params
                    .iter()
                    .zip(&expected.angles)
                    .any(|(&a, &b)| a.to_bits() != b.to_bits())
            {
                return None;
            }
        }
    }
    Some(Reflection {
        roles,
        iterations,
        source_cx: iterations * step.iter().filter(|op| op.kind == GateType::CX).count(),
        source_angle_count: iterations * step.iter().map(|op| op.angle_count).sum::<usize>(),
    })
}

fn ry(out: &mut Vec<Operation>, wire: usize, theta: f64) {
    out.push(gate(GateType::RY, &[wire], &[theta]));
}

fn x(out: &mut Vec<Operation>, wire: usize) {
    out.push(gate(GateType::X, &[wire], &[]));
}

fn cx(out: &mut Vec<Operation>, control: usize, target: usize) {
    out.push(gate(GateType::CX, &[control, target], &[]));
}

fn cry(out: &mut Vec<Operation>, control: usize, target: usize, theta: f64) {
    ry(out, target, 0.5 * theta);
    cx(out, control, target);
    ry(out, target, -0.5 * theta);
    cx(out, control, target);
}

fn basis_change(data: &[usize]) -> Vec<Operation> {
    let mut out = Vec::new();
    let pivot = data[0];
    for &wire in data {
        x(&mut out, wire);
    }
    for (i, &wire) in data.iter().enumerate().skip(1) {
        let alpha_sq = 0.5_f64.powi(i as i32);
        let beta = (1.0 - alpha_sq).sqrt();
        cry(&mut out, wire, pivot, 2.0 * alpha_sq.sqrt().atan2(beta));
        cry(&mut out, pivot, wire, -2.0 * 1.0_f64.atan2(beta));
    }
    out
}

fn borrowed_mcx(controls: &[usize], target: usize, borrowed: &[usize]) -> Vec<Operation> {
    if controls.len() == 1 {
        return vec![gate(GateType::CX, &[controls[0], target], &[])];
    }
    let mut roles = controls.to_vec();
    roles.push(target);
    roles.extend_from_slice(borrowed);
    let pattern = pattern(DIRTY_DATA, DIRTY_MAX_CONTROLS - 1, controls.len() - 2);
    expand(pattern, &roles).collect()
}

fn controlled_plane_rotation(
    out: &mut Vec<Operation>,
    controls: &[usize],
    pivot: usize,
    angle: f64,
) {
    // Split the condition in two. Each multi-controlled X restores all
    // borrowed wires, so each half can borrow from the other. Under the
    // two predicates a,b, the four quarter rotations have signs
    // -(-1)^a, (-1)^(a+b), -(-1)^b, +1. Their sum is four only for
    // a=b=1, and zero otherwise. See Vale et al., arXiv:2302.06377.
    let (first, second) = controls.split_at(controls.len().div_ceil(2));
    let first_x = borrowed_mcx(first, pivot, second);
    let second_x = borrowed_mcx(second, pivot, first);
    out.extend(first_x.iter().cloned());
    ry(out, pivot, -0.25 * angle);
    out.extend(second_x.iter().cloned());
    ry(out, pivot, 0.25 * angle);
    out.extend(first_x);
    ry(out, pivot, -0.25 * angle);
    out.extend(second_x);
    ry(out, pivot, 0.25 * angle);
}

fn compressed(reflection: &Reflection) -> Option<Vec<Operation>> {
    let (&flag, data) = reflection.roles.split_last()?;
    let (&pivot, other_data) = data.split_first()?;
    let alpha = 0.5_f64.powi(data.len() as i32).sqrt();
    let odd = !reflection.iterations.is_multiple_of(2);
    // 4k acos(alpha) is congruent to 2π(k mod 2) - 4k asin(alpha)
    // modulo 4π. Retaining the parity term preserves relative phase between
    // the plane and the states outside it, including the other flag sector.
    let reduced = if odd { TAU } else { 0.0 };
    let angle = reduced - 4.0 * reflection.iterations as f64 * alpha.asin();
    if !angle.is_finite() || angle.abs() > 2.0 * TAU {
        return None;
    }
    let mut out: Vec<_> = data.iter().map(|&q| gate(GateType::H, &[q], &[])).collect();
    x(&mut out, flag);
    let basis = basis_change(data);
    out.extend(basis.iter().cloned());
    let mut mcx_wires = other_data.to_vec();
    mcx_wires.extend([flag, pivot]);
    for &q in other_data {
        x(&mut out, q);
    }
    controlled_plane_rotation(&mut out, &mcx_wires[..mcx_wires.len() - 1], pivot, angle);
    if odd {
        let theta = PI - 2.0 * alpha.asin();
        x(&mut out, flag);
        ry(&mut out, pivot, -theta);
        x(&mut out, pivot);
        out.push(gate(GateType::H, &[pivot], &[]));
        out.extend(expand(
            reflection_pattern(reflection.roles.len(), true),
            &mcx_wires,
        ));
        out.push(gate(GateType::H, &[pivot], &[]));
        x(&mut out, pivot);
        ry(&mut out, pivot, theta);
        x(&mut out, flag);
    }
    for &q in other_data {
        x(&mut out, q);
    }
    out.extend(basis.into_iter().rev().map(|mut op| {
        if let Operation::Gate { params, .. } = &mut op {
            for angle in params {
                *angle = -*angle;
            }
        }
        op
    }));
    Some(out)
}

fn bridge(out: &mut Vec<Operation>, positions: &[usize], from: usize, to: usize) {
    let distance = from.abs_diff(to);
    let position = |offset| {
        if from < to {
            from + offset
        } else {
            from - offset
        }
    };
    let mut apply = |offset| {
        cx(
            out,
            positions[position(offset)],
            positions[position(offset + 1)],
        )
    };
    if distance == 1 {
        apply(0);
        return;
    }
    // Propagate the control parity forward, restore intermediate wires,
    // then cancel their contribution at the target by repeating the sweep
    // without the first edge. The resulting linear map changes just target.
    for offset in 0..distance {
        apply(offset);
    }
    for offset in (0..distance - 1).rev() {
        apply(offset);
    }
    for offset in 1..distance {
        apply(offset);
    }
    for offset in (1..distance - 1).rev() {
        apply(offset);
    }
}

fn bridge_cost(ops: &[Operation], placement: &[usize]) -> usize {
    ops.iter()
        .filter_map(|op| match op {
            Operation::Gate {
                name: GateType::CX,
                qubits,
                ..
            } => {
                let distance = placement[qubits[0]].abs_diff(placement[qubits[1]]);
                Some(if distance == 1 { 1 } else { 4 * (distance - 1) })
            }
            _ => None,
        })
        .sum()
}

pub(super) fn try_admit(
    source: &Circuit,
    backend: &Backend,
) -> Option<(Circuit, Circuit, PropertySet)> {
    let width = source.num_qubits;
    if backend.num_qubits != width || !(6..=MAX_WIDTH).contains(&width) {
        return None;
    }
    let reflection = recognize(source)?;
    let logical = compressed(&reflection)?;
    // This charges source-angle encoding and analytic synthesis separately.
    // Constants are deliberately conservative engineering bounds in binary64.
    let rounding_units = 4 * reflection.source_angle_count
        + 32 * logical
            .iter()
            .map(|op| match op {
                Operation::Gate { params, .. } => params.len(),
                _ => 0,
            })
            .sum::<usize>();
    let mut properties = PropertySet::new();
    if !numerical_policy::reserve_rotation_units(&mut properties, rounding_units) {
        return None;
    }
    let mut circuit = Circuit::new(width, source.num_cbits);
    circuit.custom_gates = source.custom_gates.clone();
    let layout = if let Some(path) = physical_path(backend) {
        let mut placement: Vec<_> = (0..width).collect();
        let mut centered = placement.clone();
        centered.swap(reflection.roles[0], width / 2);
        if bridge_cost(&logical, &centered) < bridge_cost(&logical, &placement) {
            placement = centered;
        }
        // Protect short powers on the line, where distant CNOTs cost more
        // than on a complete target. Require headroom against the actual
        // input count after accounting for every local CNOT in the bridges.
        if bridge_cost(&logical, &placement) >= 3 * reflection.source_cx / 4 {
            return None;
        }
        for op in &logical {
            let Operation::Gate {
                name,
                qubits,
                params,
            } = op
            else {
                unreachable!()
            };
            if *name == GateType::CX {
                bridge(
                    &mut circuit.operations,
                    &path,
                    placement[qubits[0]],
                    placement[qubits[1]],
                );
            } else {
                circuit.add_op(gate(name.clone(), &[path[placement[qubits[0]]]], params));
            }
        }
        placement.iter().map(|&rank| path[rank]).collect()
    } else if (0..width).all(|a| (0..width).all(|b| a == b || backend.has_directed_edge(a, b))) {
        let placement: Vec<_> = (0..width).collect();
        if logical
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
            >= reflection.source_cx / 3
        {
            return None;
        }
        circuit.operations.clone_from(&logical);
        placement
    } else {
        return None;
    };
    properties.insert("initial_layout", layout.clone());
    properties.insert("final_layout", layout);
    properties.insert("structured_grover_iterations", reflection.iterations);
    properties.insert("layout_route_evaluations", 0usize);
    let mut optimized = Circuit::new(width, source.num_cbits);
    optimized.custom_gates = source.custom_gates.clone();
    optimized.operations = logical;
    Some((optimized, circuit, properties))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulator::try_circuit_to_unitary;

    fn expanded(roles: &[usize], iterations: usize) -> Circuit {
        let width = roles.len();
        let mut circuit = Circuit::new(width, 0);
        circuit
            .operations
            .extend(expand(reflection_pattern(width, false).take(width), roles));
        for _ in 0..iterations {
            circuit
                .operations
                .extend(expand(reflection_pattern(width, false).skip(width), roles));
        }
        circuit
    }

    #[test]
    fn both_flag_sectors_and_odd_even_powers_match_the_original_operator() {
        for width in 3..=5 {
            let roles: Vec<_> = (0..width).rev().collect();
            for iterations in 1..=4 {
                let source = expanded(&roles, iterations);
                let recognized = recognize(&source).unwrap();
                assert_eq!(recognized.roles, roles);
                assert_eq!(recognized.iterations, iterations);
                let mut target = Circuit::new(width, 0);
                target.operations = compressed(&recognized).unwrap();
                let before = try_circuit_to_unitary(&source).unwrap();
                let after = try_circuit_to_unitary(&target).unwrap();
                assert!(numerical_policy::phase_residual(&before, &after).unwrap() < 1e-10);
            }
        }
    }

    #[test]
    fn template_rejects_altered_gate_parameters() {
        let mut source = expanded(&[1, 0, 2, 3, 4], 3);
        for operation in &mut source.operations {
            if let Operation::Gate { params, .. } = operation {
                if let Some(angle) = params.first_mut() {
                    *angle = f64::from_bits(angle.to_bits() ^ 1);
                    assert!(recognize(&source).is_none());
                    return;
                }
            }
        }
        panic!("Fixture had no parameterized gates");
    }

    #[test]
    fn distant_cnot_leaves_intermediate_wires_unchanged_on_all_basis_words() {
        let path = [2, 0, 4, 1, 3];
        for from in 0..path.len() {
            for to in 0..path.len() {
                if from == to {
                    continue;
                }
                let mut out = Vec::new();
                bridge(&mut out, &path, from, to);
                for word in 0..(1 << path.len()) {
                    let mut mapped = word;
                    for gate in &out {
                        let qubits = gate.qubits();
                        mapped ^= (mapped >> qubits[0] & 1) << qubits[1];
                    }
                    assert_eq!(mapped, word ^ ((word >> path[from] & 1) << path[to]));
                }
            }
        }
    }
}
