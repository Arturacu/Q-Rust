//! Shared numerical acceptance policy for optimization replacements.
//!
//! A local phase-aligned Frobenius residual bounds the local operator norm.
//! For unitary replacements the sum bounds composition error in exact
//! arithmetic, including when the local operation is embedded on more wires.
//! We additionally charge a floating-point guard per evaluated operation.
//! This is a conservative engineering check, not an interval-arithmetic proof
//! of transcendental functions, every analytic decomposition, or the verifier.
//! Never interpret this ledger as a certificate of circuit equivalence.

use super::property_set::PropertySet;
use crate::ir::{GateDefinition, Operation};
use nalgebra::DMatrix;
use num_complex::Complex64;

pub const CIRCUIT_ERROR_ALLOWANCE: f64 = 1e-9;
pub(crate) const LOCAL_REWRITE_LIMIT: f64 = 1e-12;
const KEY: &str = "numerical_budget";
const LATE_FUSION_PRIORITY: &str = "numerical_late_fusion_priority";
/// Keep the original total allowance; defer three quarters of it to the
/// dependency-local cleanup which can replace a whole run in one operation.
const ORDINARY_ALLOWANCE_WITH_LATE_FUSION: f64 = CIRCUIT_ERROR_ALLOWANCE / 4.0;

/// Cumulative numerical replacements across passes and both pipeline stages.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NumericalBudget {
    pub accepted: usize,
    pub rejected: usize,
    pub residual_sum: f64,
    /// Residuals plus a guard for floating-point matrix work.
    pub charged_error: f64,
}

pub(crate) fn snapshot(properties: &PropertySet) -> NumericalBudget {
    properties
        .get::<NumericalBudget>(KEY)
        .cloned()
        .unwrap_or_default()
}

/// Fork the common-prefix ledger for an alternative compilation. Each branch
/// starts with the same spent budget; only the selected branch is reported.
pub(crate) fn fork(source: &PropertySet, destination: &mut PropertySet) {
    destination.insert(KEY, snapshot(source));
    destination.remove::<bool>(LATE_FUSION_PRIORITY);
    if late_fusion_is_prioritized(source) {
        prioritize_late_fusion(destination);
    }
}

/// Opt-in allocation for an already admitted sparse route. This does not
/// restore spent budget, reduce rounding charges, or change any tolerance.
pub(crate) fn prioritize_late_fusion(properties: &mut PropertySet) {
    properties.insert(LATE_FUSION_PRIORITY, true);
}

pub(crate) fn late_fusion_is_prioritized(properties: &PropertySet) -> bool {
    properties.get::<bool>(LATE_FUSION_PRIORITY) == Some(&true)
}

pub(crate) fn reserve(
    properties: &mut PropertySet,
    residual: f64,
    local_limit: f64,
    evaluated_operations: usize,
) -> bool {
    let allowance = if late_fusion_is_prioritized(properties) {
        ORDINARY_ALLOWANCE_WITH_LATE_FUSION
    } else {
        CIRCUIT_ERROR_ALLOWANCE
    };
    reserve_with_allowance(
        properties,
        residual,
        local_limit,
        evaluated_operations,
        allowance,
    )
}

/// Account for a sum of analytic rotation perturbations in units of binary64
/// epsilon, using the same local limit and the same cumulative allowance.
pub(super) fn reserve_rotation_units(properties: &mut PropertySet, mut remaining: usize) -> bool {
    let batch_size = (LOCAL_REWRITE_LIMIT / f64::EPSILON) as usize;
    while remaining > 0 {
        let size = remaining.min(batch_size);
        if !reserve(
            properties,
            size as f64 * f64::EPSILON,
            LOCAL_REWRITE_LIMIT,
            0,
        ) {
            return false;
        }
        remaining -= size;
    }
    true
}

/// The final local-run pass may use the held-back portion of the same ledger.
pub(crate) fn reserve_late_fusion(
    properties: &mut PropertySet,
    residual: f64,
    local_limit: f64,
    evaluated_operations: usize,
) -> bool {
    reserve_with_allowance(
        properties,
        residual,
        local_limit,
        evaluated_operations,
        CIRCUIT_ERROR_ALLOWANCE,
    )
}

fn reserve_with_allowance(
    properties: &mut PropertySet,
    residual: f64,
    local_limit: f64,
    evaluated_operations: usize,
    allowance: f64,
) -> bool {
    let mut budget = snapshot(properties);
    let guard = 32.0 * f64::EPSILON * evaluated_operations.max(1) as f64;
    let charge = residual + guard;
    let next = budget.charged_error + charge;
    let accept = residual.is_finite()
        && residual >= 0.0
        && residual <= local_limit
        && next.is_finite()
        && next <= allowance;
    if accept {
        budget.accepted += 1;
        budget.residual_sum += residual;
        budget.charged_error = next;
    } else {
        budget.rejected += 1;
    }
    properties.insert(KEY, budget);
    accept
}

pub(crate) fn phase_residual(
    original: &DMatrix<Complex64>,
    candidate: &DMatrix<Complex64>,
) -> Option<f64> {
    if original.shape() != candidate.shape()
        || original
            .iter()
            .chain(candidate.iter())
            .any(|z| !z.re.is_finite() || !z.im.is_finite())
    {
        return None;
    }
    let overlap: Complex64 = original
        .iter()
        .zip(candidate.iter())
        .map(|(a, b)| a.conj() * b)
        .sum();
    let magnitude = overlap.norm();
    if !magnitude.is_finite() || magnitude <= f64::EPSILON {
        return None;
    }
    let phase = overlap / magnitude;
    let residual = original
        .iter()
        .zip(candidate.iter())
        .map(|(a, b)| (b - a * phase).norm_sqr())
        .sum::<f64>()
        .sqrt();
    residual.is_finite().then_some(residual)
}

/// Only called for supported named gates on the same ordered one/two wires.
/// The independent regression oracle does not reuse these gate definitions.
pub(crate) fn accept_rewrite(
    properties: &mut PropertySet,
    originals: &[&Operation],
    replacement: Option<&Operation>,
) -> bool {
    let Some(first) = originals.first() else {
        return false;
    };
    let wires = first.qubits();
    if !(1..=2).contains(&wires.len()) {
        return false;
    }
    let dimension = 1 << wires.len();
    let matrix = |op: &Operation| {
        if let Operation::Gate {
            name,
            params,
            qubits,
        } = op
        {
            if qubits == wires && params.iter().all(|p| p.is_finite()) {
                let value = name.unitary(params);
                return (value.shape() == (dimension, dimension)).then_some(value);
            }
        }
        None
    };
    let mut original = DMatrix::identity(dimension, dimension);
    for op in originals {
        let Some(value) = matrix(op) else {
            return false;
        };
        original = value * original;
    }
    let candidate = match replacement {
        Some(op) => {
            let Some(value) = matrix(op) else {
                return false;
            };
            value
        }
        None => DMatrix::identity(dimension, dimension),
    };
    let residual = phase_residual(&original, &candidate).unwrap_or(f64::INFINITY);
    reserve(
        properties,
        residual,
        LOCAL_REWRITE_LIMIT,
        originals.len() + 1,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn late_fusion_priority_reserves_allowance_without_increasing_total() {
        let mut properties = PropertySet::new();
        prioritize_late_fusion(&mut properties);
        assert!(reserve(&mut properties, 1e-10, 1e-10, 1));
        assert!(reserve(&mut properties, 1e-10, 1e-10, 1));
        assert!(!reserve(&mut properties, 1e-10, 1e-10, 1));
        let before = snapshot(&properties);
        for _ in 0..7 {
            assert!(reserve_late_fusion(&mut properties, 1e-10, 1e-10, 1));
        }
        assert!(!reserve_late_fusion(&mut properties, 1e-10, 1e-10, 1));
        let after = snapshot(&properties);
        assert!(after.charged_error < CIRCUIT_ERROR_ALLOWANCE);
        assert_eq!(after.accepted, before.accepted + 7);
        assert_eq!(after.rejected, before.rejected + 1);
        for bad in [f64::NAN, f64::INFINITY, -1.0] {
            assert!(!reserve_late_fusion(&mut properties, bad, 1e-10, 1));
        }
        assert!(!reserve_late_fusion(&mut properties, 2e-12, 1e-12, 1));
    }

    #[test]
    fn late_fusion_priority_is_forked_and_never_resets_spending() {
        let mut prefix = PropertySet::new();
        assert!(reserve(&mut prefix, 4e-10, 4e-10, 1));
        let spent = snapshot(&prefix);
        prioritize_late_fusion(&mut prefix);
        assert_eq!(snapshot(&prefix), spent);
        assert!(!reserve(&mut prefix, 0.0, 1e-12, 1));
        let mut branch = PropertySet::new();
        fork(&prefix, &mut branch);
        assert!(late_fusion_is_prioritized(&branch));
        assert_eq!(snapshot(&prefix), snapshot(&branch));
        assert!(reserve_late_fusion(&mut branch, 0.0, 1e-12, 1));
        assert_eq!(snapshot(&prefix).charged_error, spent.charged_error);
        assert!(snapshot(&branch).charged_error > spent.charged_error);
        fork(&PropertySet::new(), &mut branch);
        assert!(!late_fusion_is_prioritized(&branch));
        assert_eq!(snapshot(&branch), NumericalBudget::default());
    }

    #[test]
    fn allowance_is_shared_and_nonfinite_or_exhausted_requests_fail_closed() {
        let mut properties = PropertySet::new();
        for _ in 0..9 {
            assert!(reserve(&mut properties, 1e-10, 1e-10, 1));
        }
        assert!(!reserve(&mut properties, 1e-10, 1e-10, 1));
        for bad in [f64::NAN, f64::INFINITY, -1.0] {
            assert!(!reserve(&mut properties, bad, 1e-10, 1));
        }
        let mut lower = PropertySet::new();
        let before = snapshot(&properties);
        fork(&properties, &mut lower);
        assert_eq!(snapshot(&lower), before);
        assert_eq!(snapshot(&properties), before);
        assert!(!reserve(&mut lower, 1e-10, 1e-10, 1));
    }

    #[test]
    fn alternative_branches_retain_prefix_spending_without_sharing_new_debits() {
        let mut prefix = PropertySet::new();
        for _ in 0..8 {
            assert!(reserve(&mut prefix, 1e-10, 1e-10, 1));
        }
        let common = snapshot(&prefix);
        let mut first = PropertySet::new();
        let mut second = PropertySet::new();
        fork(&prefix, &mut first);
        fork(&prefix, &mut second);
        assert_eq!(snapshot(&prefix), common);
        assert_eq!(snapshot(&first), common);
        assert_eq!(snapshot(&second), common);

        assert!(reserve(&mut first, 1e-10, 1e-10, 1));
        assert!(!reserve(&mut first, 1e-10, 1e-10, 1));
        assert_eq!(snapshot(&first).accepted, common.accepted + 1);
        assert_eq!(snapshot(&first).rejected, common.rejected + 1);
        // Trying and rejecting the first branch cannot spend the second
        // branch's allowance, or reset the common prefix's earlier charge.
        assert_eq!(snapshot(&second), common);
        assert!(reserve(&mut second, 1e-10, 1e-10, 1));
        assert!(!reserve(&mut second, 1e-10, 1e-10, 1));
        assert_eq!(snapshot(&first), snapshot(&second));
        assert_eq!(snapshot(&prefix), common);
    }

    #[test]
    fn fork_replaces_only_the_destination_budget_even_for_an_unspent_prefix() {
        let prefix = PropertySet::new();
        let mut destination = PropertySet::new();
        destination.insert("initial_layout", vec![2usize, 0, 1]);
        assert!(reserve(&mut destination, 1e-10, 1e-10, 1));
        fork(&prefix, &mut destination);
        assert_eq!(snapshot(&destination), NumericalBudget::default());
        assert_eq!(
            destination.get::<Vec<usize>>("initial_layout"),
            Some(&vec![2, 0, 1])
        );
        assert!(prefix.get::<NumericalBudget>(KEY).is_none());
    }
}
