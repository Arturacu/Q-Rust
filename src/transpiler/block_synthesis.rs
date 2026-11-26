//! Conservative resynthesis of two-wire blocks in the lowered U/CX circuit.
//!
//! A block follows both wire dependencies and ends at the first interaction
//! with a third wire. Disjoint U/CX operations may be passed because they
//! commute with the entire block. Every other operation, including a barrier
//! on disjoint wires, is a global collection boundary. Layouts are untouched.
//! Unclaimed leading U runs on either wire move forward to the first CX;
//! the joint replacement is never moved before that CX's dependencies.
//!
//! Replacement requires fewer CX gates and an independently reconstructed,
//! phase-aligned matrix residual. The unnormalized Frobenius norm bounds the
//! operator norm; summing accepted residuals bounds composition error for
//! unitary blocks in exact arithmetic. Accepted replacements additionally use
//! the shared pipeline allowance, so separate passes cannot reset the budget.
//! This is a numerical guard, not a proof covering all floating-point error.
//!
//! Entirely gatewise Clifford pass inputs retain that representation. A
//! numerical classifier only vetoes candidates that introduce non-Clifford
//! local factors; it never snaps gates or authorizes a replacement. Mixed
//! circuits keep unrestricted block resynthesis because their whole-circuit
//! stabilizer representation is already absent. Barriers do not change this
//! classification and remain global collection boundaries.

use super::decomposition::BasisDecompositionPass;
use super::numerical_policy::reserve;
use super::optimization::GateFusionPass;
use super::pass::Pass;
use super::property_set::PropertySet;
use super::synthesis::kak::KakSynthesizer;
use super::synthesis::Synthesizer;
use crate::ir::{Circuit, GateType, Operation};
use nalgebra::DMatrix;
use num_complex::Complex;
use std::borrow::Cow;
use std::collections::{hash_map::Entry, HashMap};

const BLOCK_RESIDUAL_LIMIT: f64 = 1e-10;
const SCHMIDT_PURITY_MARGIN: f64 = 108.0 * BLOCK_RESIDUAL_LIMIT + 1e-6;
const CIRCUIT_RESIDUAL_BUDGET: f64 = 1e-9;
const CLIFFORD_AXIS_TOLERANCE: f64 = 1e-12;
const SYNTHESIS_CACHE_CAPACITY: usize = 1_024;

/// Lightweight counters, written to `two_qubit_block_stats` after each run.
/// No clocks or dense matrices larger than four by four are used by this pass.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TwoQubitBlockStats {
    pub blocks_considered: usize,
    /// Numerical proposals requested, including exact-matrix cache hits.
    pub synthesis_attempted: usize,
    pub pure_cx_fast_paths: usize,
    /// Subset of `rejected_no_cx_improvement` certified before numerical synthesis.
    pub two_cx_certified_irreducible: usize,
    /// Mixed blocks left intact by the optional parity-tree lowering policy.
    pub skipped_tree_numeric_blocks: usize,
    pub accepted: usize,
    pub cx_removed: usize,
    pub rejected_numerical: usize,
    pub rejected_no_cx_improvement: usize,
    pub rejected_non_clifford_representation: usize,
    pub residual_sum: f64,
    pub max_residual: f64,
}

/// Consolidate dependency-safe U/CX blocks and accept strict CX reductions.
/// Numerical failures retain the original block without changing metadata.
#[derive(Debug, Clone, Copy)]
pub struct TwoQubitBlockSynthesisPass;

/// Only well-formed finite lowered operations can participate. Unsupported or
/// malformed operations are retained and act as boundaries, rather than being
/// interpreted using a shared named-gate decomposition oracle.
fn lowered_wires(op: &Operation, width: usize) -> Option<&[usize]> {
    match op {
        Operation::Gate {
            name,
            qubits,
            params,
        } if qubits.iter().all(|&q| q < width) && params.iter().all(|p| p.is_finite()) => {
            match name {
                GateType::U if qubits.len() == 1 && params.len() == 3 => Some(qubits),
                GateType::CX
                    if qubits.len() == 2 && qubits[0] != qubits[1] && params.is_empty() =>
                {
                    Some(qubits)
                }
                _ => None,
            }
        }
        _ => None,
    }
}

fn is_cx(op: &Operation) -> bool {
    matches!(
        op,
        Operation::Gate {
            name: GateType::CX,
            ..
        }
    )
}

/// Recognition is used only to retain the original operations. A false
/// positive can reject an optimization, but cannot introduce an approximation
/// or bypass the candidate's matrix-residual and shared-budget checks.
fn has_clifford_local_factors(ops: &[Operation]) -> bool {
    fn signed_coordinate(axis: [f64; 3]) -> Option<usize> {
        for coordinate in 0..3 {
            for sign in [-1.0, 1.0] {
                let residual_squared: f64 = axis
                    .iter()
                    .enumerate()
                    .map(|(index, value)| {
                        let expected = if index == coordinate { sign } else { 0.0 };
                        (value - expected).powi(2)
                    })
                    .sum();
                if residual_squared <= CLIFFORD_AXIS_TOLERANCE.powi(2) {
                    return Some(coordinate);
                }
            }
        }
        None
    }

    ops.iter().all(|op| match op {
        Operation::Gate {
            name: GateType::CX,
            qubits,
            params,
        } => qubits.len() == 2 && qubits[0] != qubits[1] && params.is_empty(),
        Operation::Gate {
            name: GateType::U,
            qubits,
            params,
        } if qubits.len() == 1 && params.len() == 3 && params.iter().all(|p| p.is_finite()) => {
            // Up to global phase, U(theta,phi,lambda) = Rz(phi) Ry(theta)
            // Rz(lambda). The X and Z columns of its SO(3) action must be
            // distinct signed coordinate axes. This recognizes the matrix,
            // including noncanonical Euler parameters that cancel each other.
            let (st, ct) = params[0].sin_cos();
            let (sp, cp) = params[1].sin_cos();
            let (sl, cl) = params[2].sin_cos();
            let x = [cp * ct * cl - sp * sl, sp * ct * cl + cp * sl, -st * cl];
            let z = [cp * st, sp * st, ct];
            match (signed_coordinate(x), signed_coordinate(z)) {
                (Some(x), Some(z)) => x != z,
                _ => false,
            }
        }
        _ => false,
    })
}

/// Construct next-on-wire dependencies once, avoiding repeated scans through
/// unrelated gates. A non-U/CX operation clears every wire's dependency tail.
fn wire_successors(circuit: &Circuit) -> Vec<[Option<usize>; 2]> {
    let mut successors = vec![[None, None]; circuit.operations.len()];
    let mut next = vec![None; circuit.num_qubits];
    for (index, op) in circuit.operations.iter().enumerate().rev() {
        if let Some(wires) = lowered_wires(op, circuit.num_qubits) {
            for (operand, &wire) in wires.iter().enumerate() {
                successors[index][operand] = next[wire];
                next[wire] = Some(index);
            }
        } else {
            next.fill(None);
        }
    }
    successors
}

fn wire_predecessors(circuit: &Circuit) -> Vec<[Option<usize>; 2]> {
    let mut predecessors = vec![[None, None]; circuit.operations.len()];
    let mut previous = vec![None; circuit.num_qubits];
    for (index, op) in circuit.operations.iter().enumerate() {
        if let Some(wires) = lowered_wires(op, circuit.num_qubits) {
            for (operand, &wire) in wires.iter().enumerate() {
                predecessors[index][operand] = previous[wire];
                previous[wire] = Some(index);
            }
        } else {
            previous.fill(None);
        }
    }
    predecessors
}

/// Absorb only local runs that have not already belonged to another block.
/// Each U moves forward across operations disjoint from its own wire. The
/// replacement must still be emitted at `start`, not the earliest U: the
/// other block wire may have an intervening interaction with a third wire.
fn leading_u_indices(
    circuit: &Circuit,
    predecessors: &[[Option<usize>; 2]],
    start: usize,
    processed: &[bool],
) -> Vec<usize> {
    let mut indices = Vec::new();
    for mut previous in predecessors[start] {
        while let Some(index) = previous {
            if processed[index]
                || !matches!(
                    circuit.operations[index],
                    Operation::Gate {
                        name: GateType::U,
                        ..
                    }
                )
            {
                break;
            }
            indices.push(index);
            previous = predecessors[index][0];
        }
    }
    indices.sort_unstable();
    indices
}

fn collect_block(
    circuit: &Circuit,
    successors: &[[Option<usize>; 2]],
    start: usize,
    pair: [usize; 2],
) -> Vec<usize> {
    let mut indices = Vec::new();
    let mut pending = [Some(start), Some(start)];
    while let Some(index) = pending.iter().flatten().copied().min() {
        let Some(wires) = lowered_wires(&circuit.operations[index], circuit.num_qubits) else {
            break;
        };
        if wires.iter().any(|q| !pair.contains(q)) {
            break;
        }
        indices.push(index);
        for (operand, &wire) in wires.iter().enumerate() {
            let local = usize::from(wire == pair[1]);
            pending[local] = successors[index][operand];
        }
    }
    indices
}

/// Direct OpenQASM U/CX matrices in little-endian order, independent of the
/// compiler's gate-definition, decomposition and simulator implementations.
fn block_matrix(ops: &[Operation], pair: [usize; 2]) -> Option<DMatrix<Complex<f64>>> {
    let mut matrix = DMatrix::<Complex<f64>>::identity(4, 4);
    for op in ops {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        if params.iter().any(|p| !p.is_finite()) || qubits.iter().any(|q| !pair.contains(q)) {
            return None;
        }
        match name {
            GateType::U if qubits.len() == 1 && params.len() == 3 => {
                let bit = usize::from(qubits[0] == pair[1]);
                let mask = 1 << bit;
                let (sin, cos) = (params[0] / 2.0).sin_cos();
                let one = Complex::new(cos, 0.0);
                let a01 = -Complex::from_polar(sin, params[2]);
                let a10 = Complex::from_polar(sin, params[1]);
                let a11 = Complex::from_polar(cos, params[1] + params[2]);
                for row in (0..4).filter(|r| r & mask == 0) {
                    for col in 0..4 {
                        let low = matrix[(row, col)];
                        let high = matrix[(row | mask, col)];
                        matrix[(row, col)] = one * low + a01 * high;
                        matrix[(row | mask, col)] = a10 * low + a11 * high;
                    }
                }
            }
            GateType::CX if qubits.len() == 2 && qubits[0] != qubits[1] && params.is_empty() => {
                let control = 1 << usize::from(qubits[0] == pair[1]);
                let target = 1 << usize::from(qubits[1] == pair[1]);
                for row in (0..4).filter(|r| r & control != 0 && r & target == 0) {
                    matrix.swap_rows(row, row | target);
                }
            }
            _ => return None,
        }
    }
    matrix
        .iter()
        .all(|z| z.re.is_finite() && z.im.is_finite())
        .then_some(matrix)
}

fn phase_aligned_residual(
    original: &DMatrix<Complex<f64>>,
    candidate: &DMatrix<Complex<f64>>,
) -> Option<f64> {
    let inner: Complex<f64> = original
        .iter()
        .zip(candidate.iter())
        .map(|(a, b)| a.conj() * b)
        .sum();
    let magnitude = inner.norm();
    if !magnitude.is_finite() || magnitude <= f64::EPSILON {
        return None;
    }
    let residual = (candidate - original * (inner / magnitude)).norm();
    residual.is_finite().then_some(residual)
}

/// For zero or one CX, the squared operator-Schmidt coefficients are
/// (4,0,0,0) or (2,2,0,0). Local unitaries on either end and global phase
/// preserve them. Thus P = tr[(R†R)²] is respectively 16 or 8, where R
/// realigns the two input/output indices belonging to each wire.
///
/// Realignment preserves the Frobenius norm. Within the norm-3 ball the
/// gradient of P has norm at most 4 ||R||³ <= 108. The margin includes the
/// maximum change at the pass's acceptance tolerance plus a separate f64
/// allowance for these 4x4 calculations. Values near either model, including
/// overlaps with other circuit classes, leave the proposal path open.
fn rules_out_zero_or_one_cx(matrix: &DMatrix<Complex<f64>>) -> bool {
    // Each vectorized 2x2 quadrant fixes both indices of the high wire
    // and ranges over both indices of the low wire, giving one column of R.
    let columns = [(0, 0), (2, 0), (0, 2), (2, 2)].map(|(row, col)| {
        [
            matrix[(row, col)],
            matrix[(row + 1, col)],
            matrix[(row, col + 1)],
            matrix[(row + 1, col + 1)],
        ]
    });
    let mut norm_squared = 0.0;
    let mut purity = 0.0;
    for (j, column) in columns.iter().enumerate() {
        let diagonal: f64 = column.iter().map(|z| z.norm_sqr()).sum();
        norm_squared += diagonal;
        purity += diagonal * diagonal;
        for prior in &columns[..j] {
            let inner: Complex<f64> = prior.iter().zip(column).map(|(a, b)| a.conj() * b).sum();
            purity += 2.0 * inner.norm_sqr();
        }
    }
    norm_squared <= 9.0
        && (purity - 16.0).abs() > SCHMIDT_PURITY_MARGIN
        && (purity - 8.0).abs() > SCHMIDT_PURITY_MARGIN
}

fn cx_op(control: usize, target: usize) -> Operation {
    Operation::Gate {
        name: GateType::CX,
        qubits: vec![control, target],
        params: vec![],
    }
}

/// GL(2,2) has only six elements. Enumerating zero to three CX gates avoids
/// numerical synthesis of cancellation chains and irreducible SWAPs.
fn pure_cx_candidate(ops: &[Operation], pair: [usize; 2]) -> Vec<Operation> {
    fn permutation(ops: &[Operation], pair: [usize; 2]) -> [usize; 4] {
        let mut perm = [0, 1, 2, 3];
        for op in ops {
            let Operation::Gate { qubits, .. } = op else {
                unreachable!()
            };
            let control = 1 << usize::from(qubits[0] == pair[1]);
            let target = 1 << usize::from(qubits[1] == pair[1]);
            for value in &mut perm {
                if *value & control != 0 {
                    *value ^= target;
                }
            }
        }
        perm
    }
    let desired = permutation(ops, pair);
    for count in 0..=3 {
        for word in 0..(1 << count) {
            let candidate: Vec<_> = (0..count)
                .map(|index| {
                    let reverse = (word >> index) & 1;
                    cx_op(pair[reverse], pair[1 - reverse])
                })
                .collect();
            if permutation(&candidate, pair) == desired {
                return candidate;
            }
        }
    }
    // Unreachable for well-formed CX gates, but retaining the original is safe.
    ops.to_vec()
}

fn local_candidate(matrix: &DMatrix<Complex<f64>>) -> Option<Vec<Operation>> {
    let synthesized = KakSynthesizer.synthesize(matrix, &[GateType::U, GateType::CX])?;
    if synthesized.num_qubits != 2 || synthesized.num_cbits != 0 {
        return None;
    }
    let mut properties = PropertySet::new();
    let lowered = BasisDecompositionPass.run(&synthesized, &mut properties);
    let fused = GateFusionPass.run(&lowered, &mut properties);
    fused
        .operations
        .into_iter()
        .map(|op| {
            lowered_wires(&op, 2)?;
            Some(op)
        })
        .collect()
}

#[derive(Default)]
struct SynthesisCache {
    entries: HashMap<[u64; 32], Option<Vec<Operation>>>,
}

impl SynthesisCache {
    fn candidate(&mut self, matrix: &DMatrix<Complex<f64>>) -> Option<Cow<'_, [Operation]>> {
        let mut key = [0; 32];
        for (slot, value) in key.chunks_exact_mut(2).zip(matrix.iter()) {
            slot.copy_from_slice(&[value.re.to_bits(), value.im.to_bits()]);
        }
        let full = self.entries.len() >= SYNTHESIS_CACHE_CAPACITY;
        match self.entries.entry(key) {
            Entry::Occupied(entry) => entry.into_mut().as_deref().map(Cow::Borrowed),
            Entry::Vacant(_) if full => local_candidate(matrix).map(Cow::Owned),
            Entry::Vacant(entry) => entry
                .insert(local_candidate(matrix))
                .as_deref()
                .map(Cow::Borrowed),
        }
    }
}

fn remap_candidate(ops: &mut [Operation], pair: [usize; 2]) {
    for op in ops {
        if let Operation::Gate { qubits, .. } = op {
            for wire in qubits {
                *wire = pair[*wire];
            }
        }
    }
}

impl Pass for TwoQubitBlockSynthesisPass {
    fn name(&self) -> &str {
        "TwoQubitBlockSynthesisPass"
    }

    fn run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Circuit {
        let skip_numeric =
            property_set.get::<bool>("phase_tree_skip_numeric_blocks") == Some(&true);
        // Decide once from the whole pass input, not separately for each block.
        // A Clifford region within a non-Clifford routine must not constrain
        // otherwise valid numerical resynthesis of that mixed circuit.
        let preserve_clifford_representation = circuit.operations.iter().all(|op| match op {
            Operation::Barrier { qubits } => qubits.iter().all(|&q| q < circuit.num_qubits),
            _ => {
                lowered_wires(op, circuit.num_qubits).is_some()
                    && has_clifford_local_factors(std::slice::from_ref(op))
            }
        });
        let successors = wire_successors(circuit);
        let predecessors = wire_predecessors(circuit);
        let mut processed = vec![false; circuit.operations.len()];
        let mut removed = vec![false; circuit.operations.len()];
        let mut replacements: Vec<Option<Vec<Operation>>> = vec![None; circuit.operations.len()];
        let mut stats = TwoQubitBlockStats::default();
        // Cache only numerical proposals on local wires. Each physical block
        // still passes its own residual, representation and error-budget checks.
        let mut synthesis = SynthesisCache::default();
        for (index, op) in circuit.operations.iter().enumerate() {
            if processed[index] || !is_cx(op) {
                continue;
            }
            let Some(wires) = lowered_wires(op, circuit.num_qubits) else {
                continue;
            };
            let pair = [wires[0].min(wires[1]), wires[0].max(wires[1])];
            let body = collect_block(circuit, &successors, index, pair);
            for &i in &body {
                processed[i] = true;
            }
            let cx_before = body
                .iter()
                .filter(|&&i| is_cx(&circuit.operations[i]))
                .count();
            if cx_before < 2 || stats.residual_sum >= CIRCUIT_RESIDUAL_BUDGET {
                continue;
            }
            // A pure CX body keeps its leading U operations verbatim. A mixed
            // body otherwise invokes general KAK synthesis on both wires.
            stats.blocks_considered += 1;
            let pure_cx = cx_before == body.len();
            if skip_numeric && !pure_cx {
                stats.skipped_tree_numeric_blocks += 1;
                continue;
            }
            let mut indices = leading_u_indices(circuit, &predecessors, index, &processed);
            for &i in &indices {
                processed[i] = true;
            }
            let prefix_len = indices.len();
            indices.extend(body);
            let original: Vec<_> = indices
                .iter()
                .map(|&i| circuit.operations[i].clone())
                .collect();
            let Some(matrix) = block_matrix(&original, pair) else {
                stats.rejected_numerical += 1;
                continue;
            };
            let candidate = if pure_cx {
                stats.pure_cx_fast_paths += 1;
                let mut candidate = original[..prefix_len].to_vec();
                candidate.extend(pure_cx_candidate(&original[prefix_len..], pair));
                Some(Cow::Owned(candidate))
            } else {
                if cx_before == 2 && rules_out_zero_or_one_cx(&matrix) {
                    stats.two_cx_certified_irreducible += 1;
                    stats.rejected_no_cx_improvement += 1;
                    continue;
                }
                stats.synthesis_attempted += 1;
                synthesis.candidate(&matrix)
            };
            let Some(candidate) = candidate else {
                stats.rejected_numerical += 1;
                continue;
            };
            let cx_after = candidate.iter().filter(|op| is_cx(op)).count();
            if cx_after >= cx_before {
                stats.rejected_no_cx_improvement += 1;
                continue;
            }
            let mut candidate = candidate.into_owned();
            if !pure_cx {
                remap_candidate(&mut candidate, pair);
            }
            if preserve_clifford_representation && !has_clifford_local_factors(&candidate) {
                stats.rejected_non_clifford_representation += 1;
                continue;
            }
            let residual = block_matrix(&candidate, pair)
                .and_then(|out| phase_aligned_residual(&matrix, &out));
            let Some(residual) = residual.filter(|r| {
                *r <= BLOCK_RESIDUAL_LIMIT && stats.residual_sum + r <= CIRCUIT_RESIDUAL_BUDGET
            }) else {
                stats.rejected_numerical += 1;
                continue;
            };
            if !reserve(
                property_set,
                residual,
                BLOCK_RESIDUAL_LIMIT,
                original.len() + candidate.len(),
            ) {
                stats.rejected_numerical += 1;
                continue;
            }
            stats.accepted += 1;
            stats.cx_removed += cx_before - cx_after;
            stats.residual_sum += residual;
            stats.max_residual = stats.max_residual.max(residual);
            for i in indices {
                removed[i] = true;
            }
            replacements[index] = Some(candidate);
        }
        let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
        out.custom_gates = circuit.custom_gates.clone();
        for (index, op) in circuit.operations.iter().enumerate() {
            if let Some(replacement) = replacements[index].take() {
                out.operations.extend(replacement);
            }
            if !removed[index] {
                out.operations.push(op.clone());
            }
        }
        property_set.insert("two_qubit_block_stats", stats);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn u_op(qubit: usize, theta: f64, phi: f64, lambda: f64) -> Operation {
        Operation::Gate {
            name: GateType::U,
            qubits: vec![qubit],
            params: vec![theta, phi, lambda],
        }
    }

    fn clifford_synthesis_witness() -> Circuit {
        use std::f64::consts::{FRAC_PI_2, PI};
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![
            cx_op(0, 1),
            cx_op(1, 0),
            u_op(1, FRAC_PI_2, 0.0, PI),
            u_op(0, 0.0, 0.0, FRAC_PI_2),
            cx_op(1, 0),
            u_op(0, 0.0, 0.0, -FRAC_PI_2),
            u_op(1, 0.0, 0.0, FRAC_PI_2),
        ];
        circuit
    }

    #[test]
    fn schmidt_filter_leaves_dressed_local_and_cx_blocks_to_synthesis() {
        for middle in [vec![], vec![cx_op(0, 1)], vec![cx_op(1, 0)]] {
            let mut ops = vec![u_op(1, 0.63, -0.14, 1.31), u_op(0, 2.17, -0.53, -0.9)];
            ops.extend(middle);
            ops.extend([u_op(0, -0.48, 0.92, 0.33), u_op(1, -1.36, 2.12, 0.42)]);
            let exact = block_matrix(&ops, [0, 1]).unwrap() * Complex::from_polar(1.0, -0.77);
            assert!(!rules_out_zero_or_one_cx(&exact));
            let mut close = exact;
            close[(2, 3)].im += 0.9 * BLOCK_RESIDUAL_LIMIT;
            assert!(!rules_out_zero_or_one_cx(&close));
        }
    }

    #[test]
    fn schmidt_filter_leaves_both_ambiguity_bands_open() {
        // The controlled-phase family has P = 12 + 4 cos(theta).
        for center in [0.0, std::f64::consts::PI] {
            for (offset, reject) in [(0.00025, false), (0.002, true)] {
                let mut phase = DMatrix::identity(4, 4);
                phase[(3, 3)] = Complex::from_polar(1.0, center + offset);
                assert_eq!(rules_out_zero_or_one_cx(&phase), reject);
            }
        }
        let mut outside_norm_bound = DMatrix::identity(4, 4);
        outside_norm_bound[(0, 0)] = Complex::new(4.0, 0.0);
        assert!(!rules_out_zero_or_one_cx(&outside_norm_bound));
        outside_norm_bound[(0, 0)].re = f64::NAN;
        assert!(!rules_out_zero_or_one_cx(&outside_norm_bound));
    }

    #[test]
    fn certified_two_cx_block_retains_operations_and_shared_budget() {
        use crate::transpiler::numerical_policy::snapshot;
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![cx_op(0, 1), u_op(1, 0.0, 0.0, 0.37), cx_op(0, 1)];
        let matrix = block_matrix(&circuit.operations, [0, 1]).unwrap();
        assert!(rules_out_zero_or_one_cx(&matrix));
        let mut properties = PropertySet::new();
        let before = snapshot(&properties);
        let output = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
        assert_eq!(output, circuit);
        assert_eq!(snapshot(&properties), before);
        let stats = properties
            .get::<TwoQubitBlockStats>("two_qubit_block_stats")
            .unwrap();
        assert_eq!(stats.two_cx_certified_irreducible, 1);
        assert_eq!(stats.rejected_no_cx_improvement, 1);
        assert_eq!(stats.synthesis_attempted, 0);
        assert_eq!(stats.accepted, 0);
    }

    #[test]
    fn cached_synthesis_uses_exact_local_matrix_and_remaps_accepted_blocks() {
        let original = clifford_synthesis_witness();
        let matrix = block_matrix(&original.operations, [0, 1]).unwrap();
        let reference = local_candidate(&matrix).unwrap();
        let mut cache = SynthesisCache::default();

        for pair in [[0, 1], [3, 7]] {
            let mut input = original.operations.clone();
            remap_candidate(&mut input, pair);
            let local_matrix = block_matrix(&input, pair).unwrap();
            let mut from_cache = cache.candidate(&local_matrix).unwrap().into_owned();
            assert_eq!(from_cache, reference);
            remap_candidate(&mut from_cache, pair);
            let result = block_matrix(&from_cache, pair).unwrap();
            assert!(phase_aligned_residual(&local_matrix, &result).unwrap() < 1e-10);
        }
        assert_eq!(cache.entries.len(), 1);

        let mut signed = DMatrix::identity(4, 4);
        let _ = cache.candidate(&signed);
        let entries = cache.entries.len();
        signed[(0, 0)].im = -0.0_f64;
        let _ = cache.candidate(&signed);
        assert_eq!(cache.entries.len(), entries + 1);
    }

    #[test]
    fn clifford_veto_recognizes_matrices_not_individual_euler_angles() {
        use std::f64::consts::{FRAC_PI_2, PI};
        for theta in -2..=2 {
            for phi in -2..=2 {
                for lambda in -2..=2 {
                    assert!(has_clifford_local_factors(&[u_op(
                        0,
                        f64::from(theta) * FRAC_PI_2,
                        f64::from(phi) * FRAC_PI_2,
                        f64::from(lambda) * FRAC_PI_2,
                    )]));
                }
            }
        }
        // Both Euler degeneracies represent a Clifford with arbitrary angles.
        assert!(has_clifford_local_factors(&[u_op(0, 0.0, 0.371, -0.371)]));
        assert!(has_clifford_local_factors(&[u_op(0, PI, 0.371, 0.371)]));
        assert!(!has_clifford_local_factors(&[u_op(0, 0.0, 0.0, PI / 7.0)]));
        assert!(!has_clifford_local_factors(&[u_op(0, 0.0, 0.0, 1e-9)]));
        assert!(!has_clifford_local_factors(&[u_op(0, f64::NAN, 0.0, 0.0)]));
        assert!(!has_clifford_local_factors(&[u_op(
            0,
            0.0,
            f64::INFINITY,
            0.0
        )]));
        assert!(!has_clifford_local_factors(&[Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![0.0, 0.0],
        }]));
    }

    #[test]
    fn non_clifford_factors_are_vetoed_without_charging_or_rewriting_input() {
        use crate::transpiler::numerical_policy::snapshot;
        let circuit = clifford_synthesis_witness();
        let matrix = block_matrix(&circuit.operations, [0, 1]).unwrap();
        let candidate = local_candidate(&matrix).unwrap();
        assert_eq!(candidate.iter().filter(|op| is_cx(op)).count(), 2);
        assert!(has_clifford_local_factors(&circuit.operations));
        assert!(!has_clifford_local_factors(&candidate));
        assert!(
            phase_aligned_residual(&matrix, &block_matrix(&candidate, [0, 1]).unwrap()).unwrap()
                < BLOCK_RESIDUAL_LIMIT
        );
        let mut properties = PropertySet::new();
        let before = snapshot(&properties);
        let output = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
        assert_eq!(output, circuit);
        assert_eq!(snapshot(&properties), before);
        let stats = properties
            .get::<TwoQubitBlockStats>("two_qubit_block_stats")
            .unwrap();
        assert_eq!(stats.rejected_non_clifford_representation, 1);
        assert_eq!(stats.accepted, 0);
        assert_eq!(stats.rejected_numerical, 0);
    }

    #[test]
    fn whole_input_clifford_preservation_handles_barriers_and_mixed_routines() {
        use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        let witness = clifford_synthesis_witness();
        let expected_matrix = block_matrix(&witness.operations, [0, 1]).unwrap();
        for (angle, mixed) in [(FRAC_PI_2, false), (FRAC_PI_4, true)] {
            for external_first in [false, true] {
                let barrier = Operation::Barrier { qubits: vec![2] };
                let external = u_op(2, 0.0, 0.0, angle);
                let mut circuit = witness.clone();
                circuit.num_qubits = 3;
                if external_first {
                    circuit
                        .operations
                        .splice(0..0, [external.clone(), barrier.clone()]);
                } else {
                    circuit
                        .operations
                        .extend([barrier.clone(), external.clone()]);
                }
                let mut properties = PropertySet::new();
                let output = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
                let stats = properties
                    .get::<TwoQubitBlockStats>("two_qubit_block_stats")
                    .unwrap();
                assert_eq!(stats.accepted, usize::from(mixed));
                assert_eq!(
                    stats.rejected_non_clifford_representation,
                    usize::from(!mixed)
                );
                assert_eq!(
                    output.operations.iter().filter(|op| is_cx(op)).count(),
                    if mixed { 2 } else { 3 }
                );
                // The other wire and the boundary remain byte-for-byte intact;
                // the independent four-by-four oracle covers the entire block.
                assert!(output.operations.contains(&external));
                assert_eq!(
                    output
                        .operations
                        .iter()
                        .filter(|op| **op == barrier)
                        .count(),
                    1
                );
                let block: Vec<_> = output.operations.iter().filter(|op| {
                    matches!(op, Operation::Gate { qubits, .. } if qubits.iter().all(|q| *q != 2))
                }).cloned().collect();
                assert!(
                    phase_aligned_residual(
                        &expected_matrix,
                        &block_matrix(&block, [0, 1]).unwrap()
                    )
                    .unwrap()
                        < BLOCK_RESIDUAL_LIMIT
                );
                if !mixed {
                    assert_eq!(output, circuit);
                }
            }
        }
    }

    #[test]
    fn non_clifford_input_still_allows_verified_block_reductions() {
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![cx_op(0, 1), u_op(0, 0.0, 0.0, 0.317), cx_op(0, 1)];
        assert!(!has_clifford_local_factors(&circuit.operations));
        let mut properties = PropertySet::new();
        let output = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
        assert_eq!(output.operations.iter().filter(|op| is_cx(op)).count(), 0);
        assert!(!has_clifford_local_factors(&output.operations));
        assert!(
            phase_aligned_residual(
                &block_matrix(&circuit.operations, [0, 1]).unwrap(),
                &block_matrix(&output.operations, [0, 1]).unwrap(),
            )
            .unwrap()
                < BLOCK_RESIDUAL_LIMIT
        );
        let stats = properties
            .get::<TwoQubitBlockStats>("two_qubit_block_stats")
            .unwrap();
        assert_eq!(stats.accepted, 1);
        assert_eq!(stats.rejected_non_clifford_representation, 0);
    }

    #[test]
    fn tree_policy_keeps_mixed_blocks_and_exact_cx_cancellation() {
        let mut mixed = Circuit::new(2, 0);
        mixed.operations = vec![cx_op(0, 1), u_op(0, 0.0, 0.0, 0.317), cx_op(0, 1)];
        let mut props = PropertySet::new();
        props.insert("phase_tree_skip_numeric_blocks", true);
        assert_eq!(TwoQubitBlockSynthesisPass.run(&mixed, &mut props), mixed);
        let stats = props
            .get::<TwoQubitBlockStats>("two_qubit_block_stats")
            .unwrap();
        assert_eq!(stats.skipped_tree_numeric_blocks, 1);
        assert_eq!(stats.synthesis_attempted, 0);
        assert_eq!(super::super::numerical_policy::snapshot(&props).accepted, 0);

        let mut exact = Circuit::new(2, 0);
        let prefix = u_op(1, 0.0, 0.0, -0.625);
        exact.operations = vec![prefix.clone(), cx_op(1, 0), cx_op(1, 0)];
        assert_eq!(
            TwoQubitBlockSynthesisPass
                .run(&exact, &mut props)
                .operations,
            vec![prefix]
        );
        let stats = props
            .get::<TwoQubitBlockStats>("two_qubit_block_stats")
            .unwrap();
        assert_eq!(stats.pure_cx_fast_paths, 1);
        assert_eq!(stats.synthesis_attempted, 0);
    }

    #[test]
    fn exhausted_shared_allowance_cannot_be_reset_by_repeated_block_passes() {
        use crate::transpiler::numerical_policy::{
            snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![cx_op(0, 1), cx_op(0, 1)];
        assert!(TwoQubitBlockSynthesisPass
            .run(&circuit, &mut PropertySet::new())
            .operations
            .is_empty());
        let mut properties = PropertySet::new();
        properties.insert(
            "numerical_budget",
            NumericalBudget {
                charged_error: CIRCUIT_ERROR_ALLOWANCE,
                ..NumericalBudget::default()
            },
        );
        for rejected in 1..=3 {
            let output = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
            assert_eq!(output, circuit);
            let budget = snapshot(&properties);
            assert_eq!(budget.charged_error, CIRCUIT_ERROR_ALLOWANCE);
            assert_eq!(budget.accepted, 0);
            assert_eq!(budget.rejected, rejected);
        }
    }

    #[test]
    fn pure_cx_group_fast_path_is_exact_and_avoids_kak() {
        for word in 0..64 {
            let mut circuit = Circuit::new(2, 0);
            for index in 0..6 {
                let reverse = (word >> index) & 1;
                circuit.add_op(cx_op(reverse, 1 - reverse));
            }
            let mut properties = PropertySet::new();
            let out = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
            assert_eq!(
                block_matrix(&circuit.operations, [0, 1]),
                block_matrix(&out.operations, [0, 1])
            );
            assert!(out.operations.len() <= 3);
            assert_eq!(
                properties
                    .get::<TwoQubitBlockStats>("two_qubit_block_stats")
                    .unwrap()
                    .synthesis_attempted,
                0
            );
        }
    }

    #[test]
    fn block_collection_respects_third_wire_and_global_boundaries() {
        let mut circuit = Circuit::new(4, 0);
        circuit.operations = vec![
            cx_op(0, 1),
            cx_op(2, 3),
            cx_op(0, 1),
            cx_op(1, 2),
            cx_op(0, 1),
            Operation::Barrier { qubits: vec![3] },
            cx_op(0, 1),
        ];
        let successors = wire_successors(&circuit);
        assert_eq!(collect_block(&circuit, &successors, 0, [0, 1]), vec![0, 2]);
        assert_eq!(collect_block(&circuit, &successors, 4, [0, 1]), vec![4]);
        let out = TwoQubitBlockSynthesisPass.run(&circuit, &mut PropertySet::new());
        assert_eq!(
            out.operations,
            circuit.operations[1..]
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != 1)
                .map(|(_, op)| op.clone())
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn residual_checks_phase_and_coherent_error_not_fidelity_only() {
        let identity = DMatrix::<Complex<f64>>::identity(4, 4);
        let phased = &identity * Complex::from_polar(1.0, 0.71);
        assert!(phase_aligned_residual(&identity, &phased).unwrap() < 1e-14);
        let mut wrong = identity.clone();
        wrong[(3, 3)] = Complex::from_polar(1.0, 1e-6);
        assert!(phase_aligned_residual(&identity, &wrong).unwrap() > BLOCK_RESIDUAL_LIMIT);
    }

    #[test]
    fn leading_runs_move_to_first_cx_without_crossing_other_wire_dependencies() {
        let u = |q| Operation::Gate {
            name: GateType::U,
            qubits: vec![q],
            params: vec![0.23, 0.41, -0.37],
        };
        let mut circuit = Circuit::new(3, 0);
        circuit.operations = vec![u(0), cx_op(1, 2), u(1), cx_op(0, 1), cx_op(0, 1)];
        let predecessors = wire_predecessors(&circuit);
        let mut processed = vec![false; circuit.operations.len()];
        assert_eq!(
            leading_u_indices(&circuit, &predecessors, 3, &processed),
            vec![0, 2]
        );
        processed[0] = true;
        assert_eq!(
            leading_u_indices(&circuit, &predecessors, 3, &processed),
            vec![2]
        );
        let mut properties = PropertySet::new();
        let out = TwoQubitBlockSynthesisPass.run(&circuit, &mut properties);
        // U(1) already belongs to the earlier one-CX block and stays in place.
        // The unclaimed U(0) moves to the original first CX at index 3.
        assert_eq!(out.operations, vec![cx_op(1, 2), u(1), u(0)]);
        assert_eq!(
            properties
                .get::<TwoQubitBlockStats>("two_qubit_block_stats")
                .unwrap()
                .synthesis_attempted,
            0
        );
        circuit
            .operations
            .insert(2, Operation::Barrier { qubits: vec![2] });
        assert_eq!(
            leading_u_indices(
                &circuit,
                &wire_predecessors(&circuit),
                4,
                &vec![false; circuit.operations.len()]
            ),
            vec![3]
        );
    }

    #[test]
    fn public_toggle_only_enables_level_three_lowered_cleanup() {
        use crate::transpiler::{transpile_with_report, TranspilerConfig};
        let mut circuit = Circuit::new(2, 0);
        circuit.add_op(cx_op(0, 1));
        let configurations = [
            (TranspilerConfig::default(), false),
            (
                TranspilerConfig::builder().optimization_level(2).build(),
                false,
            ),
            (
                TranspilerConfig::builder().optimization_level(3).build(),
                true,
            ),
            (
                TranspilerConfig::builder()
                    .optimization_level(3)
                    .two_qubit_block_synthesis(false)
                    .build(),
                false,
            ),
            (
                TranspilerConfig::builder()
                    .optimization_level(3)
                    .post_routing_cleanup(false)
                    .build(),
                false,
            ),
            (
                TranspilerConfig::builder()
                    .optimization_level(3)
                    .decompose_basis(false)
                    .build(),
                false,
            ),
        ];
        for (config, enabled) in configurations {
            let (_, report) = transpile_with_report(&circuit, Some(config)).unwrap();
            assert_eq!(report.two_qubit_block_stats.is_some(), enabled);
            assert!(report.pass_diagnostics.is_empty());
        }
    }
}
