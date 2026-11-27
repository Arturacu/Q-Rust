//! Per-stage transpilation report.
//!
//! Tracks gate count, two-qubit gate count, depth, and (when routing runs)
//! the initial/final logical-to-physical layouts.
//!
//! Stage names are stable strings (`"1. parsed"`, `"2. optimized"`,
//! `"3. routed+decomposed"` or `"3. decomposed"`) so the CLI smoke
//! tests and downstream consumers can pin against them.

use crate::ir::{Circuit, GateType, Operation};

/// A snapshot of circuit metrics at a single pipeline stage.
#[derive(Debug, Clone, PartialEq)]
pub struct StageSnapshot {
    pub stage: String,
    pub num_ops: usize,
    pub num_2q_gates: usize,
    pub num_swaps: usize,
    pub depth: usize,
}

impl StageSnapshot {
    pub fn capture(stage: impl Into<String>, circuit: &Circuit) -> Self {
        let mut num_2q_gates = 0usize;
        let mut num_swaps = 0usize;
        for op in &circuit.operations {
            if let Operation::Gate { name, qubits, .. } = op {
                if qubits.len() >= 2 {
                    num_2q_gates += 1;
                    if matches!(name, GateType::SWAP) {
                        num_swaps += 1;
                    }
                }
            }
        }
        Self {
            stage: stage.into(),
            num_ops: circuit.operations.len(),
            num_2q_gates,
            num_swaps,
            depth: circuit.depth(),
        }
    }
}

/// Optional per-pass evidence. Timing excludes the following metric capture.
#[derive(Debug, Clone, PartialEq)]
pub struct PassDiagnostic {
    pub elapsed_ns: u64,
    pub layout_route_evaluations: Option<usize>,
    pub output: StageSnapshot,
}

/// Final-output protection for Clifford rewrites before or after routing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CliffordRetentionStats {
    /// Costs are [two-qubit gates, total depth, two-qubit depth] after all
    /// lowering, direction repair and terminal readout restoration.
    /// This is the winner of the original routing portfolio, which can itself
    /// retain an unrewritten local routing candidate.
    pub rewritten_output_cost: [usize; 3],
    pub retained_output_cost: Option<[usize; 3]>,
    pub selected_output_cost: [usize; 3],
    pub selected_retained_input: bool,
    /// An unavailable optional continuation cannot certify nonregression.
    pub retained_compilation_failed: bool,
    /// Exact rewrites from the original portfolio winner, or the first changed
    /// candidate if the winner had none. Includes work later discarded.
    pub attempted_simplification: super::clifford_simplification::CliffordSimplificationStats,
}

/// Raw routing diagnostics before local fusion and common-basis lowering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PhaseTreeDepthChoice {
    pub changed: bool,
    pub root: usize,
    pub two_qubit_depth: usize,
}

/// One analytic controlled-phase fanout, captured only for an independent replay.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseStarStep {
    pub source_start: usize,
    pub source_end: usize,
    pub output_start: usize,
    pub output_end: usize,
    pub pivot: usize,
    pub halves: Vec<(usize, f64)>,
    pub tree: Vec<(usize, usize)>,
}

/// Exact phase-estimation route before generic native lowering. The maps of
/// the physical route are equal; lowering composes the source permutation.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseStarWitness {
    pub recovered_qasm: String,
    pub prepared_qasm: String,
    pub ordered_qasm: String,
    pub placed_qasm: String,
    pub initial_layout: Vec<usize>,
    pub final_layout_before_permutation: Vec<usize>,
    pub routed_qasm: String,
    pub target: usize,
    pub logical_output_permutation: Vec<usize>,
    pub steps: Vec<PhaseStarStep>,
}

/// Optional replay evidence for a matching route before common-basis lowering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MatchingLineWitness {
    /// Physical labels in path order.
    pub physical_path: Vec<usize>,
    /// Logical token at each path position, once per matching layer.
    pub layer_tokens: Vec<Vec<usize>>,
    /// Logical-to-physical maps at entry and exit of the routing stage.
    pub initial_layout: Vec<usize>,
    pub final_layout: Vec<usize>,
    /// Expanded physical stream; every inserted adjacent exchange uses three CX gates.
    pub routed_qasm: String,
}

/// Physical stream and logical-to-physical maps of a branching-graph routing witness.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SparseMatchingWitness {
    pub initial_layout: Vec<usize>,
    pub final_layout: Vec<usize>,
    pub routed_qasm: String,
}

/// Traversals beyond the ordinary single adjoint search on a sparse matching circuit.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AdjointRefinement {
    pub reverse_attempts: usize,
    pub completed_rounds: usize,
    /// Zero retains the ordinary route. Positive values are the selected extra round.
    pub selected_round: usize,
}

/// Fixed-order and two-layer adaptive SWAP-cost routing audit.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SwapCostSearch {
    pub attempted: bool,
    pub completed: usize,
    pub raw_policy: usize,
    pub lowered: bool,
    pub selected_policy: usize,
}

/// Completed raw search and native acceptance are separate outcomes.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CarriedBeamSearch {
    pub attempted: bool,
    pub completed: bool,
    pub timed_out: bool,
    pub transitions: usize,
    pub finalists: usize,
    pub raw_rank: Option<usize>,
    pub history: Vec<usize>,
    pub lowered: bool,
    pub selected: bool,
}

/// Separate raw-screen, native-lowering and selection evidence.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NativeDepthTransfer {
    pub attempted: bool,
    pub screened: bool,
    pub eligible: usize,
    pub rank: Option<usize>,
    pub history: Vec<usize>,
    pub raw_reference: Option<[usize; 3]>,
    pub raw_challenger: Option<[usize; 3]>,
    pub replayed: bool,
    pub timed_out: bool,
    pub lowered: bool,
    pub selected: bool,
    pub native_reference: Option<[usize; 3]>,
    pub native_challenger: Option<[usize; 3]>,
}

/// Full transpilation report.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TranspilationReport {
    /// Exact encoded-SWAP recognition counters, when enabled.
    pub encoded_swap_stats: Option<super::encoded_swaps::EncodedSwapStats>,
    /// Exact cross-block Clifford simplification counters, when enabled.
    pub clifford_simplification_stats:
        Option<super::clifford_simplification::CliffordSimplificationStats>,
    /// Final-output comparison with an independently lowered pre-Clifford input.
    pub clifford_retention_stats: Option<CliffordRetentionStats>,
    /// Shared numerical replacement ledger; not a proof of equivalence.
    pub numerical_budget: super::numerical_policy::NumericalBudget,
    pub stages: Vec<StageSnapshot>,
    pub pass_diagnostics: Vec<PassDiagnostic>,
    /// Physical location of each logical input qubit, when routing ran.
    pub initial_layout: Option<Vec<usize>>,
    /// Physical location of each logical output qubit, when routing ran.
    pub final_layout: Option<Vec<usize>>,
    /// Number of matching layers and adjacent exchanges, when this router was used.
    pub layered_matching_line: Option<(usize, usize)>,
    /// Diagnostic capture requested separately from formal timing.
    pub layered_matching_line_witness: Option<MatchingLineWitness>,
    /// Matching layers and adjacent exchanges from an admitted branching target.
    pub partial_matching_sparse: Option<(usize, usize)>,
    /// A strict raw improvement selected the reverse-derived sparse start.
    pub partial_matching_adjoint_selected: bool,
    pub partial_matching_adjoint_refinement: Option<AdjointRefinement>,
    pub partial_matching_swap_cost: Option<SwapCostSearch>,
    pub partial_matching_carried_beam: Option<CarriedBeamSearch>,
    pub native_depth_transfer: Option<NativeDepthTransfer>,
    /// Captured before native lowering when the caller requests a replay.
    pub partial_matching_sparse_witness: Option<SparseMatchingWitness>,
    /// The winning route used a phase-tree specialization, including its optional line schedule.
    pub phase_tree_selected: bool,
    /// The selected route used the native-spelling Fourier recognizer.
    pub phase_tree_native_qft_selected: bool,
    /// Number of recovered steps when the exact coined-walk route is selected.
    pub structured_walk_steps: Option<usize>,
    pub structured_grover_iterations: Option<usize>,
    /// Number of exact controlled phases covered by a selected Parity Twine route.
    pub phase_tree_parity_twine_pairs: Option<usize>,
    /// Raw CNOT count if the line crossing schedule won the depth comparison.
    pub phase_tree_line_cx: Option<usize>,
    /// CNOT count before lowering when the persistent edge-difference route won.
    pub phase_tree_difference_cx: Option<usize>,
    /// Selected root and CNOT depth when the optional placement comparison was requested.
    pub phase_tree_difference_depth_choice: Option<PhaseTreeDepthChoice>,
    /// Cheap block-synthesis counters, when that cleanup pass ran. These do
    /// not enable per-pass clocks or diagnostic circuit captures.
    pub two_qubit_block_stats: Option<super::block_synthesis::TwoQubitBlockStats>,
    /// Exact two-wire rotation patterns recovered before routing, when enabled.
    pub phase_gadgets_recovered: Option<usize>,
    /// Optional diagnostic from the actual recovery pass, before crystallization.
    pub phase_recovery_output_qasm: Option<String>,
    pub phase_estimation_star_witness: Option<PhaseStarWitness>,
    /// Pre-lowering U/CX gates and maps, including the source terminal permutation.
    pub qft_route_witness: Option<SparseMatchingWitness>,
    /// Recovered patterns whose central rotation was RZ on the CX target.
    pub phase_gadgets_recovered_z_core: Option<usize>,
    /// Recovered patterns whose central rotation was RX on the CX control.
    pub phase_gadgets_recovered_x_core: Option<usize>,
    /// Numerical local-fusion counters, without detailed profiling clocks.
    pub post_block_fusion_stats: Option<super::local_cleanup::PostBlockFusionStats>,
}

impl TranspilationReport {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn push(&mut self, snapshot: StageSnapshot) {
        self.stages.push(snapshot);
    }

    /// Renders the report as a list of human-readable lines (one per stage,
    /// plus a header row).
    pub fn format_lines(&self) -> Vec<String> {
        let mut out = Vec::with_capacity(self.stages.len() + 1);
        out.push(format!(
            "{:<28} {:>8} {:>8} {:>8} {:>8}",
            "stage", "ops", "2q", "swaps", "depth"
        ));
        for s in &self.stages {
            out.push(format!(
                "{:<28} {:>8} {:>8} {:>8} {:>8}",
                s.stage, s.num_ops, s.num_2q_gates, s.num_swaps, s.depth
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_snapshot_captures_2q_gates_and_swaps() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        let snap = StageSnapshot::capture("test", &c);
        assert_eq!(snap.num_ops, 3);
        assert_eq!(snap.num_2q_gates, 2);
        assert_eq!(snap.num_swaps, 1);
    }

    #[test]
    fn test_format_lines_has_header_plus_one_per_stage() {
        let mut r = TranspilationReport::new();
        let c = Circuit::new(1, 0);
        r.push(StageSnapshot::capture("parsed", &c));
        r.push(StageSnapshot::capture("optimized", &c));
        let lines = r.format_lines();
        assert_eq!(lines.len(), 3);
    }
}
