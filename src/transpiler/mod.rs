//! Transpiler: optimization, decomposition, layout, and routing.
//!
//! See [`transpile`] for the canonical entry point and
//! [`TranspilerConfig::builder`] for configuring the pipeline.

pub mod block_synthesis;
mod candidate_selection;
pub mod clifford_simplification;
pub mod dag;
pub mod decomposition;
pub mod encoded_swaps;
mod layered_matching_line;
pub mod layout;
pub mod local_cleanup;
pub mod numerical_policy;
pub mod optimization;
pub mod pass;
pub mod pauli_tracker;
pub mod phase_gadgets;
mod phase_star;
mod phase_swap;
mod phase_tree;
mod phase_tree_difference;
mod phase_tree_encoding;
mod phase_tree_line;
mod phase_tree_native_qft;
mod phase_tree_parity_twine;
pub mod profiler;
pub mod property_set;
pub mod report;
pub mod routing;
mod routing_counts;
mod routing_lookahead;
mod structured_grover;
mod structured_walk;
mod swap_scoring;
pub mod synthesis;
pub mod target_basis;

pub use report::{PassDiagnostic, StageSnapshot, TranspilationReport};

use crate::error::{QRustError, Result};
use crate::ir::{Circuit, GateDefinition, GateType, Operation};
use pass::{Pass, PassManager};
use std::cell::OnceCell;
use std::collections::HashSet;
use std::num::NonZeroUsize;

/// Count maximal, uniquely linked runs on the same wire pair as one future
/// interaction in beam search, or in both beam search and initial placement.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RoutingBlockLookahead {
    Beam,
    Both,
}

/// Independently configurable routing policies for reproducible search ablations.
#[derive(Clone, Debug)]
pub struct RoutingSearchConfig {
    /// Override the optimization-level layout trial budget.
    pub layout_trials: Option<usize>,
    /// Override the optimization-level forward/backward layout iterations.
    pub layout_iterations: Option<usize>,
    /// Number of successor interactions in the extended layer. The static
    /// heuristic normalizes each layer by its size. Zero selects the legacy
    /// immediate-successor layer and unnormalized score for ablations.
    pub lookahead_size: usize,
    /// Rank beam survivors by executed gates and remaining distance, after
    /// duplicate routing states have been collapsed.
    pub rank_progress: bool,
    /// Absorb logical SWAPs into relabeled operands and the output mapping.
    pub elide_output_permutations: bool,
    /// Orient equivalent SWAP decompositions to expose adjacent CX cancellation.
    pub orient_swaps: bool,
    /// At level 3, allow diagonal interactions to commute through diagonal
    /// wire segments while retaining non-diagonal and barrier dependencies.
    pub commute_diagonal: bool,
}

impl Default for RoutingSearchConfig {
    fn default() -> Self {
        Self {
            layout_trials: None,
            layout_iterations: None,
            lookahead_size: 20,
            rank_progress: true,
            elide_output_permutations: true,
            orient_swaps: true,
            commute_diagonal: true,
        }
    }
}

/// Top-level transpiler configuration.
///
/// Construct via [`TranspilerConfig::builder`]. All fields are individually
/// addressable on the builder; defaults follow [`Default`].
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct TranspilerConfig {
    /// If `true`, decompose to the internal `{U, CX}` representation and
    /// enforce exact closure over the resolved target basis.
    pub decompose_basis: bool,
    /// Collect per-pass timings and output metrics in `transpile_with_report`.
    /// Disabled for normal compilation and performance measurements.
    pub profile_passes: bool,
    pub routing_search: RoutingSearchConfig,
    /// Route repeated pair matchings on a bidirectional line with a bounded placement beam.
    pub layered_matching_line: bool,
    /// Capture the raw layout schedule and physical gate stream for an independent replay.
    pub capture_layered_matching_line: bool,
    /// Route repeated pair matchings by disjoint exchanges on branching subcubic graphs.
    pub partial_matching_sparse: bool,
    /// Break equally improving sparse exchanges by distances in the next two matching layers.
    pub partial_matching_next2: bool,
    /// Compare the identity start with one map obtained by routing the exact adjoint.
    pub partial_matching_adjoint: bool,
    /// Test two more reverse/forward placements, starting at the prior forward endpoint.
    pub partial_matching_adjoint_refinement: bool,
    /// Search four additional fixed-layout routing policies and compare the lowered winner.
    pub partial_matching_swap_cost: bool,
    /// Compare the bounded six-layout continuation with the complete previous native portfolio.
    pub partial_matching_carried_beam: bool,
    pub partial_matching_native_depth_transfer: bool,
    /// Include the expanded physical stream and its two maps when this route is selected.
    pub capture_partial_matching_sparse: bool,
    /// Try exact parity-tree routing on structured controlled-phase circuits.
    /// This is experimental, opt-in, and falls back to the configured router.
    pub phase_tree_routing: bool,
    /// Route ordered U-basis Fourier phase networks before the general optimizer.
    /// An unrecognized circuit falls through to the configured general route.
    pub phase_tree_native_qft: bool,
    /// Route a dense Fourier phase network using Parity Twine on a reciprocal
    /// line or the supported heavy-hex topology.
    pub phase_tree_parity_twine: bool,
    /// Recover an exact flattened coined walk and synthesize its Fourier form.
    /// This opt-in fast path supports complete and bidirectional line targets.
    pub structured_walk: bool,
    /// Compress a verified pair of repeated Grover reflections without ancillas.
    pub structured_grover: bool,
    /// Offer a persistent edge-difference encoding on admitted dense RZ phase networks.
    pub phase_tree_difference: bool,
    /// Compare one center-rooted, depth-prioritized tree to the ordinary difference encoding.
    pub phase_tree_difference_depth: bool,
    /// Compare the published phase-and-exchange schedule on a bidirectional
    /// line. Prefer shorter raw depth. Exceed the ordinary CNOT cap only if
    /// at least half the phases are nonzero and raw depth falls by at least half.
    pub phase_tree_line_schedule: bool,
    /// On a selected parity-tree route, keep exact CX-only block cleanup
    /// but skip numerical synthesis of mixed U/CX blocks. Default: false.
    pub phase_tree_skip_numeric_blocks: bool,
    /// Cap forward sweeps in bidirectional beam routing. The default uses the
    /// optimization level's budget. Greedy layout discovery has its own budget.
    pub routing_forward_sweep_limit: Option<NonZeroUsize>,
    /// Optional interaction-block scoring. Absent uses the original gate lookahead.
    pub routing_block_lookahead: Option<RoutingBlockLookahead>,
    /// At level 3, retain a bounded set of routing alternatives and accept
    /// only final-output Pareto improvements in two-qubit count and depths.
    /// When cross-block Clifford rewrites run before routing, also retain one
    /// separately lowered continuation without those rewrites. Identical
    /// prepared routing inputs may reuse one immutable routing checkpoint.
    /// Disable for a matched comparison with the single-route pipeline.
    pub retain_routing_candidates: bool,

    /// Run the level-3 post-routing optimization passes. Disable for cleanup
    /// ablations without changing the canonical lowering/validation pipeline.
    pub post_routing_cleanup: bool,
    /// Resynthesize dependency-safe two-qubit U/CX blocks during level-3
    /// post-routing cleanup. Accept only strict CX reductions within a
    /// phase-aligned numerical error budget. Disable for matched ablations.
    pub two_qubit_block_synthesis: bool,
    /// Recover exact lowered CX-RZ-CX parity rotations before level-3
    /// optimization when a backend is present. Disable for routing ablations.
    pub recover_phase_gadgets: bool,
    /// Which parity rotations and local basis changes to recover.
    pub parity_recovery_policy: phase_gadgets::ParityRecoveryPolicy,
    /// Capture the unitary prefix immediately after the pre-routing parity pass.
    pub capture_phase_recovery: bool,
    /// Fuse checked local U runs after level-3 two-qubit block synthesis.
    /// Disable to isolate the local-gate and depth cost of block replacements.
    pub post_block_fusion: bool,
    /// Reserve most of the existing numerical budget for final local-run
    /// fusion, only on admitted sparse-matching U/CX routes. Opt-in.
    pub prioritize_late_fusion: bool,
    /// Recognize exact named-Clifford encodings of SWAP at level 3.
    pub encoded_swap_recognition: bool,
    /// Simplify commuting Clifford interactions across block boundaries at level 3.
    pub clifford_simplification: bool,
    /// Optimization level (clamped to `[0, 3]` by the builder).
    /// - 0: no optimization passes.
    /// - 1: peephole crystallization + parameter simplification.
    /// - 2: + rotation merging, cross-conjugation, inverse cancellation,
    ///   commutation cancellation, layout (10 trials × 3 iters), routing.
    /// - 3: exact encoded-SWAP recognition and bounded cross-block Clifford
    ///   simplification, layout (10 trials × 3 iters), harder routing (beam=8,
    ///   branch=5, 4 bidirectional iterations), post-routing fusion, and
    ///   conservative two-qubit block resynthesis when basis lowering is on.
    ///   Use `routing_search` to increase the layout search budget.
    pub optimization_level: u8,
    /// Optional hardware backend. When set, layout, routing, and CX-direction
    /// passes are added to the pipeline.
    pub backend: Option<crate::backend::Backend>,
    /// Target gate set to translate into after all other passes complete.
    /// When `None`, falls back to the backend's `basis_gates` if any. Exact
    /// closure currently supports `U`, `RZ+RX`, `RZ+SX`, or `RZ+H` with CX
    /// or CZ; unsupported universal sets return an error rather than leaking
    /// gates.
    pub target_basis: Option<HashSet<String>>,
    /// Routing lookahead heuristic. Defaults to classical SABRE
    /// (`Static { weight: 0.5 }`); `DynamicV2` enables the SABRE-v2
    /// max-rule scoring (Li et al. 2023, arXiv:2210.12922).
    pub lookahead_strategy: routing::LookaheadStrategy,
}

impl Default for TranspilerConfig {
    fn default() -> Self {
        Self {
            decompose_basis: true,
            profile_passes: false,
            routing_search: RoutingSearchConfig::default(),
            layered_matching_line: false,
            capture_layered_matching_line: false,
            partial_matching_sparse: false,
            partial_matching_next2: false,
            partial_matching_adjoint: false,
            partial_matching_adjoint_refinement: false,
            partial_matching_swap_cost: false,
            partial_matching_carried_beam: false,
            partial_matching_native_depth_transfer: false,
            capture_partial_matching_sparse: false,
            phase_tree_routing: false,
            phase_tree_native_qft: false,
            phase_tree_parity_twine: false,
            structured_walk: false,
            structured_grover: false,
            phase_tree_difference: false,
            phase_tree_difference_depth: false,
            phase_tree_line_schedule: false,
            phase_tree_skip_numeric_blocks: false,
            routing_forward_sweep_limit: None,
            routing_block_lookahead: None,
            retain_routing_candidates: true,
            post_routing_cleanup: true,
            two_qubit_block_synthesis: true,
            recover_phase_gadgets: true,
            parity_recovery_policy: phase_gadgets::ParityRecoveryPolicy::default(),
            capture_phase_recovery: false,
            post_block_fusion: true,
            prioritize_late_fusion: false,
            encoded_swap_recognition: true,
            clifford_simplification: true,
            optimization_level: 1,
            backend: None,
            target_basis: None,
            lookahead_strategy: routing::LookaheadStrategy::default(),
        }
    }
}

impl TranspilerConfig {
    /// Returns a fresh [`TranspilerConfigBuilder`].
    pub fn builder() -> TranspilerConfigBuilder {
        TranspilerConfigBuilder::default()
    }
}

/// Builder for [`TranspilerConfig`]. Method chaining is the intended idiom.
#[derive(Clone, Debug, Default)]
pub struct TranspilerConfigBuilder {
    decompose_basis: Option<bool>,
    profile_passes: Option<bool>,
    routing_search: Option<RoutingSearchConfig>,
    layered_matching_line: bool,
    partial_matching_sparse: bool,
    partial_matching_next2: bool,
    partial_matching_adjoint: bool,
    partial_matching_adjoint_refinement: bool,
    partial_matching_swap_cost: bool,
    partial_matching_carried_beam: bool,
    partial_matching_native_depth_transfer: bool,
    phase_tree_routing: bool,
    phase_tree_native_qft: bool,
    phase_tree_parity_twine: bool,
    structured_walk: bool,
    structured_grover: bool,
    phase_tree_difference: bool,
    phase_tree_difference_depth: bool,
    phase_tree_line_schedule: bool,
    phase_tree_skip_numeric_blocks: bool,
    routing_forward_sweep_limit: Option<NonZeroUsize>,
    routing_block_lookahead: Option<RoutingBlockLookahead>,
    retain_routing_candidates: Option<bool>,
    post_routing_cleanup: Option<bool>,
    two_qubit_block_synthesis: Option<bool>,
    recover_phase_gadgets: Option<bool>,
    post_block_fusion: Option<bool>,
    prioritize_late_fusion: bool,
    encoded_swap_recognition: Option<bool>,
    clifford_simplification: Option<bool>,
    optimization_level: Option<u8>,
    backend: Option<crate::backend::Backend>,
    target_basis: Option<HashSet<String>>,
    lookahead_strategy: Option<routing::LookaheadStrategy>,
}

impl TranspilerConfigBuilder {
    /// Enable or disable decomposition and target-basis closure. Default:
    /// `true`.
    pub fn decompose_basis(mut self, v: bool) -> Self {
        self.decompose_basis = Some(v);
        self
    }
    /// Configure independent routing search policies and budgets.
    pub fn routing_search(mut self, options: RoutingSearchConfig) -> Self {
        self.routing_search = Some(options);
        self
    }
    /// Try exact placement of a repeated pair-matching stream on a strict path.
    pub fn layered_matching_line(mut self, enabled: bool) -> Self {
        self.layered_matching_line = enabled;
        self
    }
    /// Try partial matching layers on an undirected, branching target of maximum degree three.
    pub fn partial_matching_sparse(mut self, enabled: bool) -> Self {
        self.partial_matching_sparse = enabled;
        self
    }
    /// Prefer exchanges that shorten upcoming pair distances when current progress ties.
    pub fn partial_matching_next2(mut self, enabled: bool) -> Self {
        self.partial_matching_next2 = enabled;
        self
    }
    /// Try two further reverse/forward placements from the preceding forward endpoint.
    pub fn partial_matching_adjoint_refinement(mut self, enabled: bool) -> Self {
        self.partial_matching_adjoint_refinement = enabled;
        self
    }

    /// Explore four routing policies at the independently acquired incumbent layout.
    pub fn partial_matching_swap_cost(mut self, enabled: bool) -> Self {
        self.partial_matching_swap_cost = enabled;
        self
    }

    /// Lower at most one previously rejected near-depth finalist and protect the full native incumbent.
    pub fn partial_matching_native_depth_transfer(mut self, enabled: bool) -> Self {
        self.partial_matching_native_depth_transfer = enabled;
        self
    }

    /// Keep up to six placements across successive pairs of matching layers.
    pub fn partial_matching_carried_beam(mut self, enabled: bool) -> Self {
        self.partial_matching_carried_beam = enabled;
        self
    }

    /// Try a reverse-derived placement with next-two-layer sparse matching.
    pub fn partial_matching_adjoint(mut self, enabled: bool) -> Self {
        self.partial_matching_adjoint = enabled;
        self
    }
    /// Try the experimental parity tree on admissible controlled-phase circuits.
    pub fn phase_tree_routing(mut self, enabled: bool) -> Self {
        self.phase_tree_routing = enabled;
        self
    }

    pub fn phase_tree_native_qft(mut self, enabled: bool) -> Self {
        self.phase_tree_native_qft = enabled;
        self
    }

    pub fn phase_tree_parity_twine(mut self, enabled: bool) -> Self {
        self.phase_tree_parity_twine = enabled;
        self
    }

    /// Try exact Fourier synthesis of supported coined walks.
    pub fn structured_walk(mut self, enabled: bool) -> Self {
        self.structured_walk = enabled;
        self
    }

    pub fn structured_grover(mut self, enabled: bool) -> Self {
        self.structured_grover = enabled;
        self
    }

    /// Enable the dense encoded-phase challenger together with phase-tree routing.
    pub fn phase_tree_difference(mut self, enabled: bool) -> Self {
        self.phase_tree_difference = enabled;
        self
    }
    /// Try the optional center-rooted difference encoding with a bounded CNOT count.
    pub fn phase_tree_difference_depth(mut self, enabled: bool) -> Self {
        self.phase_tree_difference_depth = enabled;
        self
    }
    /// Offer a depth-oriented crossing schedule on an admitted line phase network.
    pub fn phase_tree_line_schedule(mut self, enabled: bool) -> Self {
        self.phase_tree_line_schedule = enabled;
        self
    }
    /// Omit numerical two-wire synthesis only if parity-tree routing succeeds.
    pub fn phase_tree_skip_numeric_blocks(mut self, enabled: bool) -> Self {
        self.phase_tree_skip_numeric_blocks = enabled;
        self
    }
    /// Limit forward beam sweeps independently of layout and optimization.
    pub fn routing_forward_sweep_limit(mut self, limit: NonZeroUsize) -> Self {
        self.routing_forward_sweep_limit = Some(limit);
        self
    }

    /// Score future two-wire interaction blocks in the selected routing searches.
    pub fn routing_block_lookahead(mut self, scope: RoutingBlockLookahead) -> Self {
        self.routing_block_lookahead = Some(scope);
        self
    }
    /// Compare bounded routing alternatives after lowering (default: true).
    pub fn retain_routing_candidates(mut self, enabled: bool) -> Self {
        self.retain_routing_candidates = Some(enabled);
        self
    }
    /// Enable per-pass diagnostic capture (default: false).
    pub fn profile_passes(mut self, enabled: bool) -> Self {
        self.profile_passes = Some(enabled);
        self
    }
    /// Enable level-3 post-routing cleanup (default: true).
    pub fn post_routing_cleanup(mut self, enabled: bool) -> Self {
        self.post_routing_cleanup = Some(enabled);
        self
    }
    /// Enable two-qubit block resynthesis in level-3 cleanup (default: true).
    pub fn two_qubit_block_synthesis(mut self, enabled: bool) -> Self {
        self.two_qubit_block_synthesis = Some(enabled);
        self
    }
    /// Recover exact phase gadgets before level-3 routing (default: true).
    pub fn recover_phase_gadgets(mut self, enabled: bool) -> Self {
        self.recover_phase_gadgets = Some(enabled);
        self
    }
    /// Fuse adjacent local runs after block synthesis (default: true).
    pub fn post_block_fusion(mut self, enabled: bool) -> Self {
        self.post_block_fusion = Some(enabled);
        self
    }
    /// Defer numerical spending to final local fusion on admitted sparse routes.
    /// Keeps the original global and local error allowances unchanged.
    pub fn prioritize_late_fusion(mut self, enabled: bool) -> Self {
        self.prioritize_late_fusion = enabled;
        self
    }
    /// Recognize exact encoded SWAPs at level 3 (default: true).
    pub fn encoded_swap_recognition(mut self, enabled: bool) -> Self {
        self.encoded_swap_recognition = Some(enabled);
        self
    }
    /// Simplify cross-block Clifford interactions at level 3 (default: true).
    pub fn clifford_simplification(mut self, enabled: bool) -> Self {
        self.clifford_simplification = Some(enabled);
        self
    }
    /// Set the optimization level. Clamped to `[0, 3]` at `build()` time.
    pub fn optimization_level(mut self, level: u8) -> Self {
        self.optimization_level = Some(level);
        self
    }
    /// Attach a hardware backend (enables layout + routing).
    pub fn backend(mut self, backend: crate::backend::Backend) -> Self {
        self.backend = Some(backend);
        self
    }
    /// Set the target basis explicitly, overriding the backend's `basis_gates`.
    /// See [`target_basis::BasisClosurePass`] for exact supported families.
    pub fn target_basis(mut self, basis: impl IntoIterator<Item = impl Into<String>>) -> Self {
        self.target_basis = Some(basis.into_iter().map(|s| s.into()).collect());
        self
    }
    /// Override the routing lookahead strategy.
    pub fn lookahead_strategy(mut self, s: routing::LookaheadStrategy) -> Self {
        self.lookahead_strategy = Some(s);
        self
    }
    /// Finalize the builder.
    pub fn build(self) -> TranspilerConfig {
        let default = TranspilerConfig::default();
        let level = self
            .optimization_level
            .unwrap_or(default.optimization_level)
            .min(3);
        TranspilerConfig {
            decompose_basis: self.decompose_basis.unwrap_or(default.decompose_basis),
            profile_passes: self.profile_passes.unwrap_or(false),
            routing_search: self.routing_search.unwrap_or_default(),
            layered_matching_line: self.layered_matching_line,
            capture_layered_matching_line: false,
            partial_matching_sparse: self.partial_matching_sparse,
            partial_matching_next2: self.partial_matching_next2,
            partial_matching_adjoint: self.partial_matching_adjoint,
            partial_matching_adjoint_refinement: self.partial_matching_adjoint_refinement,
            partial_matching_swap_cost: self.partial_matching_swap_cost,
            partial_matching_carried_beam: self.partial_matching_carried_beam,
            partial_matching_native_depth_transfer: self.partial_matching_native_depth_transfer,
            capture_partial_matching_sparse: false,
            phase_tree_routing: self.phase_tree_routing,
            phase_tree_native_qft: self.phase_tree_native_qft,
            phase_tree_parity_twine: self.phase_tree_parity_twine,
            structured_walk: self.structured_walk,
            structured_grover: self.structured_grover,
            phase_tree_difference: self.phase_tree_difference,
            phase_tree_difference_depth: self.phase_tree_difference_depth,
            phase_tree_line_schedule: self.phase_tree_line_schedule,
            phase_tree_skip_numeric_blocks: self.phase_tree_skip_numeric_blocks,
            routing_forward_sweep_limit: self.routing_forward_sweep_limit,
            routing_block_lookahead: self.routing_block_lookahead,
            retain_routing_candidates: self
                .retain_routing_candidates
                .unwrap_or(default.retain_routing_candidates),
            post_routing_cleanup: self
                .post_routing_cleanup
                .unwrap_or(default.post_routing_cleanup),
            two_qubit_block_synthesis: self
                .two_qubit_block_synthesis
                .unwrap_or(default.two_qubit_block_synthesis),
            parity_recovery_policy: default.parity_recovery_policy,
            capture_phase_recovery: default.capture_phase_recovery,
            recover_phase_gadgets: self
                .recover_phase_gadgets
                .unwrap_or(default.recover_phase_gadgets),
            post_block_fusion: self.post_block_fusion.unwrap_or(default.post_block_fusion),
            prioritize_late_fusion: self.prioritize_late_fusion,
            encoded_swap_recognition: self
                .encoded_swap_recognition
                .unwrap_or(default.encoded_swap_recognition),
            clifford_simplification: self
                .clifford_simplification
                .unwrap_or(default.clifford_simplification),
            optimization_level: level,
            backend: self.backend,
            target_basis: self.target_basis,
            lookahead_strategy: self
                .lookahead_strategy
                .unwrap_or(default.lookahead_strategy),
        }
    }
}

fn diagnostics_enabled() -> bool {
    use std::sync::OnceLock;
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| match std::env::var("Q_RUST_LOG") {
        Ok(v) => !v.is_empty() && v != "0" && !v.eq_ignore_ascii_case("off"),
        Err(_) => false,
    })
}

#[doc(hidden)]
pub(crate) fn warn_diagnostic(msg: std::fmt::Arguments<'_>) {
    if diagnostics_enabled() {
        eprintln!("[Q-Rust][warn] {msg}");
    }
}

#[derive(Debug, Clone, Copy)]
pub struct KakSynthesisPass;

impl Pass for KakSynthesisPass {
    fn name(&self) -> &str {
        "KakSynthesisPass"
    }

    fn run(&self, circuit: &Circuit, property_set: &mut property_set::PropertySet) -> Circuit {
        use crate::ir::GateDefinition;
        use crate::transpiler::synthesis::kak::KakSynthesizer;
        use crate::transpiler::synthesis::Synthesizer;

        let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
        out.custom_gates = circuit.custom_gates.clone();
        let mut kak_invocations: usize = 0;
        let mut analytic_contract_violations: usize = 0;

        for op in &circuit.operations {
            match op {
                Operation::Gate {
                    name,
                    qubits,
                    params,
                } if qubits.len() == 2 && !matches!(name, GateType::CX) => {
                    if let Some(decomp_ops) = name.decompose(qubits, params) {
                        let n = circuit.num_qubits;
                        let invalid = decomp_ops.iter().any(|op| {
                            if let Operation::Gate { qubits: dq, .. } = op {
                                dq.iter().any(|&q| q >= n)
                            } else {
                                false
                            }
                        });
                        if invalid {
                            analytic_contract_violations += 1;
                            warn_diagnostic(format_args!(
                                "KakSynthesisPass: decompose() emitted out-of-range qubit \
                                 indices for gate {name:?} on qubits {qubits:?} (n={n}); \
                                 falling back to KAK"
                            ));
                        } else {
                            for sub in decomp_ops {
                                out.add_op(sub);
                            }
                            continue;
                        }
                    }

                    let u = name.unitary(params);
                    if u.nrows() == 4 && u.ncols() == 4 {
                        if let Some(sub) = KakSynthesizer.synthesize(&u, &[]) {
                            // KAK validates every returned reconstruction at
                            // 1e-10. Reserve that conservative bound across
                            // all invocations instead of resetting per gate.
                            if !numerical_policy::reserve(
                                property_set,
                                1e-10,
                                1e-10,
                                sub.operations.len() + 1,
                            ) {
                                out.add_op(op.clone());
                                continue;
                            }
                            kak_invocations += 1;
                            for sop in sub.operations {
                                if let Operation::Gate {
                                    name: sn,
                                    qubits: sq,
                                    params: sp,
                                } = sop
                                {
                                    let remapped: Vec<usize> =
                                        sq.iter().map(|&q| qubits[q]).collect();
                                    out.add_op(Operation::Gate {
                                        name: sn,
                                        qubits: remapped,
                                        params: sp,
                                    });
                                }
                            }
                            continue;
                        }
                    }
                    out.add_op(op.clone());
                }
                other => out.add_op(other.clone()),
            }
        }

        property_set.insert("kak_fallback_invocations", kak_invocations);
        if analytic_contract_violations > 0 {
            property_set.insert(
                "kak_analytic_contract_violations",
                analytic_contract_violations,
            );
        }

        if kak_invocations > 0 {
            warn_diagnostic(format_args!(
                "KakSynthesisPass: {kak_invocations} expensive KAK fallback(s) invoked"
            ));
        }
        out
    }
}

#[derive(Debug, Clone)]
/// Compatibility wrapper that closes a circuit over a backend's basis.
///
/// New code should prefer [`target_basis::BasisClosurePass::new`], whose
/// constructor is fallible. Because [`Pass::run`] cannot return an error, this
/// wrapper leaves unsupported input unchanged and records the error string as
/// `"native_basis_translation_error"` in the property set.
pub struct NativeBasisTranslationPass {
    pub backend: crate::backend::Backend,
}

impl Pass for NativeBasisTranslationPass {
    fn name(&self) -> &str {
        "NativeBasisTranslationPass"
    }

    fn run(&self, circuit: &Circuit, property_set: &mut property_set::PropertySet) -> Circuit {
        match target_basis::BasisClosurePass::new(self.backend.basis_gates.clone()) {
            Ok(pass) => pass.run(circuit, property_set),
            Err(error) => {
                property_set.insert("native_basis_translation_error", error.to_string());
                circuit.clone()
            }
        }
    }

    fn try_run(
        &self,
        circuit: &Circuit,
        property_set: &mut property_set::PropertySet,
    ) -> Result<Circuit> {
        target_basis::BasisClosurePass::new(self.backend.basis_gates.clone())?
            .try_run(circuit, property_set)
    }
}

/// Stage groups that the pipeline is partitioned into. This split is what
/// lets [`transpile_with_report`] capture an intermediate snapshot without
/// re-running the optimization pipeline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// Optimization passes (levels 1–2 entries).
    Optimize,
    /// Logical permutations, exact Clifford rewrites and high-arity expansion.
    PrepareRouting,
    /// Original unsplit path when no continuation can reuse routing.
    PrepareAndRoute,
    /// Layout and routing, stopping before output-permutation composition.
    LayoutAndRoute,
    /// Final maps, basis translation, decomposition and post-routing cleanup.
    Lower,
}

fn resolved_target_basis(config: &TranspilerConfig) -> Option<HashSet<String>> {
    config.target_basis.clone().or_else(|| {
        config
            .backend
            .as_ref()
            .filter(|backend| !backend.basis_gates.is_empty())
            .map(|backend| backend.basis_gates.clone())
    })
}

fn phase_tree_context_supported(config: &TranspilerConfig) -> bool {
    config.backend.is_some()
        && config.optimization_level >= 3
        && config.decompose_basis
        && resolved_target_basis(config)
            .is_some_and(|basis| basis.len() == 2 && basis.contains("u") && basis.contains("cx"))
}

fn phase_tree_enabled(config: &TranspilerConfig) -> bool {
    config.phase_tree_routing && phase_tree_context_supported(config)
}

struct PhaseTreeAttempt {
    backend: crate::backend::Backend,
}

impl Pass for PhaseTreeAttempt {
    fn name(&self) -> &str {
        "PhaseTreeAttempt"
    }

    fn run(&self, circuit: &Circuit, properties: &mut property_set::PropertySet) -> Circuit {
        let routed = phase_tree::try_route(circuit, &self.backend);
        properties.insert("phase_tree_selected", routed.is_some());
        if let Some(output) = routed {
            let identity: Vec<usize> = (0..circuit.num_qubits).collect();
            properties.insert("initial_layout", identity.clone());
            properties.insert("final_layout", identity);
            properties.insert("layout_route_evaluations", 0usize);
            properties.insert("swaps_inserted", 0usize);
            output
        } else {
            circuit.clone()
        }
    }
}

/// Validate public, mutable IR before any pass can index operands or use
/// default values for missing parameters. This is also used by simulation.
pub(crate) fn validate_circuit_structure(circuit: &Circuit) -> Result<()> {
    fn check_gate(
        circuit: &Circuit,
        name: &GateType,
        qubits: &[usize],
        params: &[f64],
        active_custom: &mut HashSet<String>,
    ) -> Result<()> {
        let (arity, parameter_count) = match name {
            GateType::Custom(name) => {
                let def = circuit
                    .custom_gates
                    .get(name)
                    .ok_or_else(|| QRustError::UnknownGate(name.clone()))?;
                (def.qubits.len(), def.params.len())
            }
            GateType::Barrier => {
                return Err(QRustError::InvalidConfig(
                    "represent barriers as Operation::Barrier, not as a gate".into(),
                ))
            }
            GateType::U => (1, 3),
            GateType::RX
            | GateType::RY
            | GateType::RZ
            | GateType::CRX
            | GateType::CRY
            | GateType::CRZ
            | GateType::CU1
            | GateType::RXX
            | GateType::RYY
            | GateType::RZZ => (name.num_qubits(), 1),
            _ => (name.num_qubits(), 0),
        };
        if qubits.len() != arity || params.len() != parameter_count {
            return Err(QRustError::InvalidConfig(format!(
                "gate {name} requires {arity} qubits and {parameter_count} parameters; got {} and {}",
                qubits.len(), params.len()
            )));
        }
        if params.iter().any(|v| !v.is_finite()) {
            return Err(QRustError::InvalidConfig(format!(
                "gate {name} has non-finite parameters"
            )));
        }
        if qubits.iter().any(|&q| q >= circuit.num_qubits)
            || match qubits {
                [] | [_] => false,
                [a, b] => a == b,
                [a, b, c] => a == b || a == c || b == c,
                _ => qubits.iter().copied().collect::<HashSet<_>>().len() != qubits.len(),
            }
        {
            return Err(QRustError::InvalidConfig(format!(
                "gate {name} has invalid or repeated qubits"
            )));
        }
        if let GateType::Custom(custom) = name {
            if !active_custom.insert(custom.clone()) {
                return Err(QRustError::Decomposition(format!(
                    "recursive custom gate {custom}"
                )));
            }
            let def = circuit
                .custom_gates
                .get(custom)
                .expect("definition checked above");
            if def.qubits.iter().collect::<HashSet<_>>().len() != def.qubits.len()
                || def.params.iter().collect::<HashSet<_>>().len() != def.params.len()
            {
                return Err(QRustError::Decomposition(format!(
                    "duplicate formal arguments in custom gate {custom}"
                )));
            }
            let scope = def
                .params
                .iter()
                .cloned()
                .zip(params.iter().copied())
                .collect();
            for statement in &def.body {
                let crate::ir::ast::ParsedStatement::Gate(subname, operands, expressions) =
                    statement
                else {
                    return Err(QRustError::Unsupported(format!(
                        "non-gate statement in custom gate {custom}"
                    )));
                };
                let mut subqubits = Vec::with_capacity(operands.len());
                for (formal, index) in operands {
                    if index.is_some() {
                        return Err(QRustError::Decomposition(format!(
                            "indexed formal qubit in custom gate {custom}"
                        )));
                    }
                    let position = def
                        .qubits
                        .iter()
                        .position(|q| q == formal)
                        .ok_or_else(|| QRustError::Undefined(formal.clone()))?;
                    subqubits.push(qubits[position]);
                }
                let subparams: Vec<f64> = expressions
                    .iter()
                    .map(|e| e.evaluate_with_scope(&scope))
                    .collect::<Result<_>>()?;
                let subgate = subname
                    .parse::<GateType>()
                    .unwrap_or_else(|_| GateType::Custom(subname.clone()));
                check_gate(circuit, &subgate, &subqubits, &subparams, active_custom)?;
            }
            active_custom.remove(custom);
        }
        Ok(())
    }

    fn check_op(circuit: &Circuit, op: &Operation) -> Result<()> {
        if op.qubits().iter().any(|&q| q >= circuit.num_qubits) {
            return Err(QRustError::InvalidConfig(
                "operation qubit index exceeds circuit width".into(),
            ));
        }
        match op {
            Operation::Gate {
                name,
                qubits,
                params,
            } => check_gate(circuit, name, qubits, params, &mut HashSet::new()),
            Operation::Measure { cbit, .. } if *cbit >= circuit.num_cbits => {
                Err(QRustError::InvalidConfig(
                    "measurement classical index exceeds circuit width".into(),
                ))
            }
            Operation::Conditional { op, .. } => check_op(circuit, op),
            _ => Ok(()),
        }
    }
    for op in &circuit.operations {
        check_op(circuit, op)?;
    }
    Ok(())
}

/// Supported compilation domain: gates/barriers followed by terminal readout.
/// Reject unsupported dynamics before optimization can erase their effects.
pub(crate) fn validate_static_semantics(circuit: &Circuit) -> Result<()> {
    let mut measured = false;
    for op in &circuit.operations {
        match op {
            Operation::Measure { .. } => measured = true,
            Operation::Gate { .. } if measured => {
                return Err(QRustError::Unsupported(
                    "mid-circuit measurement: compilation supports terminal measurements only"
                        .into(),
                ))
            }
            Operation::Reset { .. } | Operation::Conditional { .. } => {
                return Err(QRustError::Unsupported(
                    "reset and classical conditional operations are not supported by the compiler"
                        .into(),
                ))
            }
            _ => {}
        }
    }
    Ok(())
}

fn validate_input(circuit: &Circuit, config: &TranspilerConfig) -> Result<()> {
    validate_circuit_structure(circuit)?;
    validate_static_semantics(circuit)?;
    if config.phase_tree_parity_twine && !config.phase_tree_native_qft {
        return Err(QRustError::Unsupported(
            "phase_tree_parity_twine requires phase_tree_native_qft".into(),
        ));
    }
    if config.phase_tree_line_schedule && !config.phase_tree_routing {
        return Err(QRustError::Unsupported(
            "phase_tree_line_schedule requires phase_tree_routing".to_string(),
        ));
    }
    if config.partial_matching_native_depth_transfer && !config.partial_matching_carried_beam {
        return Err(QRustError::Unsupported(
            "partial_matching_native_depth_transfer requires partial_matching_carried_beam".into(),
        ));
    }
    if config.partial_matching_carried_beam && !config.partial_matching_swap_cost {
        return Err(QRustError::Unsupported(
            "partial_matching_carried_beam requires partial_matching_swap_cost".into(),
        ));
    }
    if config.partial_matching_swap_cost && !config.partial_matching_adjoint_refinement {
        return Err(QRustError::Unsupported(
            "partial_matching_swap_cost requires partial_matching_adjoint_refinement".into(),
        ));
    }
    if config.partial_matching_adjoint_refinement && !config.partial_matching_adjoint {
        return Err(QRustError::Unsupported(
            "partial_matching_adjoint_refinement requires partial_matching_adjoint".into(),
        ));
    }
    if config.partial_matching_adjoint && !config.partial_matching_next2 {
        return Err(QRustError::Unsupported(
            "partial_matching_adjoint requires partial_matching_next2".into(),
        ));
    }
    if config.partial_matching_next2 && !config.partial_matching_sparse {
        return Err(QRustError::Unsupported(
            "partial_matching_next2 requires partial_matching_sparse".into(),
        ));
    }
    if config.capture_partial_matching_sparse && !config.partial_matching_sparse {
        return Err(QRustError::Unsupported(
            "capture_partial_matching_sparse requires partial_matching_sparse".into(),
        ));
    }
    if config.capture_layered_matching_line && !config.layered_matching_line {
        return Err(QRustError::Unsupported(
            "capture_layered_matching_line requires layered_matching_line".into(),
        ));
    }
    if config.phase_tree_difference_depth && !config.phase_tree_difference {
        return Err(QRustError::Unsupported(
            "phase_tree_difference_depth requires phase_tree_difference".to_string(),
        ));
    }
    if config.phase_tree_difference && !config.phase_tree_routing {
        return Err(QRustError::Unsupported(
            "phase_tree_difference requires phase_tree_routing".to_string(),
        ));
    }
    if let Some(backend) = &config.backend {
        if circuit.num_qubits > backend.num_qubits {
            return Err(QRustError::InsufficientQubits {
                circuit: circuit.num_qubits,
                backend: backend.num_qubits,
            });
        }
    }
    Ok(())
}

/// Independent postcondition after every pass, including basis closure.
fn validate_output(circuit: &Circuit, config: &TranspilerConfig) -> Result<()> {
    validate_input(circuit, config)?;
    if let Some(backend) = &config.backend {
        for op in &circuit.operations {
            if let Operation::Gate { name, qubits, .. } = op {
                if qubits.len() > 2 || matches!(name, GateType::Custom(_)) {
                    return Err(QRustError::Unsupported(format!(
                        "hardware output contains unresolved gate {name}"
                    )));
                }
                if qubits.len() == 2 {
                    if !backend.is_adjacent(qubits[0], qubits[1]) {
                        return Err(QRustError::Routing(format!(
                            "output gate {name} uses nonadjacent qubits {} and {}",
                            qubits[0], qubits[1]
                        )));
                    }
                    // Symmetric gates can use either orientation. Directed
                    // controlled gates must match the ordered hardware edge.
                    if !matches!(
                        name,
                        GateType::CZ
                            | GateType::SWAP
                            | GateType::RXX
                            | GateType::RYY
                            | GateType::RZZ
                            | GateType::ISwap
                    ) && !backend.has_directed_edge(qubits[0], qubits[1])
                    {
                        return Err(QRustError::Routing(format!(
                            "output gate {name} uses unsupported direction {} -> {}",
                            qubits[0], qubits[1]
                        )));
                    }
                }
            }
        }
    }
    // A disabled lowering pass is no permission to return an illegal gate set.
    if config.decompose_basis || config.backend.is_some() {
        if let Some(basis) = resolved_target_basis(config) {
            target_basis::validate_circuit_basis(circuit, &basis)?;
        }
    }
    Ok(())
}

fn split_terminal_readout(circuit: &Circuit) -> (Circuit, &[Operation]) {
    let split = circuit
        .operations
        .iter()
        .position(|op| matches!(op, Operation::Measure { .. }))
        .unwrap_or(circuit.operations.len());
    let mut prefix = circuit.clone();
    prefix.operations.truncate(split);
    (prefix, &circuit.operations[split..])
}

fn restore_terminal_readout(
    mut circuit: Circuit,
    terminal: &[Operation],
    layout: Option<&Vec<usize>>,
) -> Circuit {
    let physical = |q: usize| layout.map_or(q, |mapping| mapping[q]);
    for op in terminal {
        match op {
            Operation::Measure { qubit, cbit } => circuit.add_op(Operation::Measure {
                qubit: physical(*qubit),
                cbit: *cbit,
            }),
            Operation::Barrier { qubits } => circuit.add_op(Operation::Barrier {
                qubits: qubits.iter().map(|&q| physical(q)).collect(),
            }),
            _ => unreachable!("terminal readout is validated before compilation"),
        }
    }
    circuit
}

/// Builds and runs a slice of the pipeline. Splitting `build_pass_manager`
/// into stage-aware halves lets `transpile_with_report` produce a
/// mid-pipeline snapshot whose continuation **is bit-for-bit identical to
/// what `transpile()` would have produced** — because we never re-run
/// optimization a second time.
fn build_pass_manager_for(config: &TranspilerConfig, stage: Stage) -> Result<PassManager> {
    let mut pm = PassManager::new();
    if let Some(scope) = config.routing_block_lookahead {
        pm.property_set.insert("routing_block_lookahead", scope);
    }
    pm.property_set.insert(
        "routing_lookahead_size",
        config.routing_search.lookahead_size,
    );
    pm.property_set
        .insert("routing_rank_progress", config.routing_search.rank_progress);
    pm.property_set.insert(
        "routing_commute_diagonal",
        config.optimization_level >= 3 && config.routing_search.commute_diagonal,
    );
    pm.property_set.insert(
        "retain_routing_candidates",
        config.retain_routing_candidates
            && config.optimization_level >= 3
            && config.decompose_basis,
    );

    match stage {
        Stage::Optimize => {
            if config.optimization_level >= 3
                && config.backend.is_some()
                && config.recover_phase_gadgets
            {
                // Recover exact parity rotations before crystallization turns
                // RZ angles into named phase gates, retaining their two-wire
                // interaction structure throughout layout and routing.
                pm.property_set
                    .insert("parity_recovery_policy", config.parity_recovery_policy);
                if config.capture_phase_recovery {
                    pm.property_set.insert("capture_phase_recovery", true);
                }
                pm.add_pass(Box::new(phase_gadgets::RecoverPhaseGadgetsPass));
            }
            if config.optimization_level >= 1 {
                pm.add_pass(Box::new(optimization::GateCrystallizationPass::default()));
                pm.add_pass(Box::new(
                    optimization::ParameterSimplificationPass::default(),
                ));
            }

            if config.optimization_level >= 2 {
                pm.add_pass(Box::new(optimization::RotationMergePass));
                pm.add_pass(Box::new(optimization::CrossConjugationPass));
                pm.add_pass(Box::new(optimization::InverseCancellationPass));
                pm.add_pass(Box::new(optimization::CommutationCancellationPass));
                pm.add_pass(Box::new(
                    optimization::ParameterSimplificationPass::default(),
                ));
            }
            if config.optimization_level >= 3 {
                if config.encoded_swap_recognition {
                    pm.add_pass(Box::new(encoded_swaps::EncodedSwapRecognitionPass));
                }
                if config.clifford_simplification
                    && !(config.backend.is_some()
                        && config.routing_search.elide_output_permutations)
                {
                    pm.add_pass(Box::new(
                        clifford_simplification::CliffordSimplificationPass {
                            allow_swap_replacements: false,
                        },
                    ));
                }
            }
        }
        Stage::PrepareRouting | Stage::PrepareAndRoute | Stage::LayoutAndRoute => {
            if config.backend.is_some() && stage != Stage::LayoutAndRoute {
                // Multi-qubit gates (e.g. CCX) must be reduced to ≤2-qubit
                // operations before routing: the SWAP router cannot make a
                // 3-qubit interaction adjacent and would otherwise corrupt the
                // gate. Standard transpiler ordering (decompose, then route).
                if config.routing_search.elide_output_permutations {
                    pm.add_pass(Box::new(optimization::ExtractOutputPermutationPass));
                    if config.optimization_level >= 3 && config.clifford_simplification {
                        pm.add_pass(Box::new(
                            clifford_simplification::CliffordSimplificationPass {
                                allow_swap_replacements: true,
                            },
                        ));
                        pm.add_pass(Box::new(optimization::ComposeOutputPermutationPass));
                    }
                }
                pm.add_pass(Box::new(decomposition::HighArityDecompositionPass));
            }
            if let Some(backend) = config
                .backend
                .as_ref()
                .filter(|_| stage != Stage::PrepareRouting)
            {
                let use_phase_tree = phase_tree_enabled(config);
                if use_phase_tree {
                    pm.add_pass(Box::new(PhaseTreeAttempt {
                        backend: backend.clone(),
                    }));
                }
                let needs_sabre = |props: &property_set::PropertySet| {
                    props.get::<bool>("phase_tree_selected") != Some(&true)
                };
                if config.optimization_level >= 2 {
                    // Callers can increase the default trial and sweep budgets.
                    let (num_trials, num_iterations) = (10, 3);
                    let layout = Box::new(layout::SabreLayoutPass {
                        backend: backend.clone(),
                        num_trials: config.routing_search.layout_trials.unwrap_or(num_trials),
                        num_iterations: config
                            .routing_search
                            .layout_iterations
                            .unwrap_or(num_iterations),
                    });
                    if use_phase_tree {
                        pm.add_conditional(layout, needs_sabre);
                    } else {
                        pm.add_pass(layout);
                    }
                }
                let (beam_width, branch_factor, bidir_iters): (usize, usize, usize) =
                    match config.optimization_level {
                        0 | 1 => (1, 1, 1),
                        2 => (4, 3, 2),
                        _ => (8, 5, 4),
                    };
                let bidir_iters = config
                    .routing_forward_sweep_limit
                    .map_or(bidir_iters, |limit| bidir_iters.min(limit.get()));
                let beam = Box::new(routing::BeamSabrePass {
                    backend: backend.clone(),
                    beam_width,
                    branch_factor,
                    bidir_iterations: bidir_iters,
                    lookahead_strategy: config.lookahead_strategy,
                });
                if use_phase_tree {
                    pm.add_conditional(beam, needs_sabre);
                } else {
                    pm.add_pass(beam);
                }
            }
        }
        Stage::Lower => {
            if config.backend.is_some() {
                // Fold any trailing SWAPs (e.g. the QFT bit-reversal network)
                // into the output layout rather than emitting them as gates.
                pm.add_pass(Box::new(optimization::TrailingSwapElisionPass));
                if config.routing_search.elide_output_permutations {
                    pm.add_pass(Box::new(optimization::ApplyOutputPermutationPass));
                }
            }

            // Target-basis translation runs BEFORE BasisDecompositionPass so the
            // equivalence rules operate on original named gates (H, CZ, SWAP, etc.)
            // rather than their U-gate expansions.
            if config.decompose_basis {
                let resolved_basis = resolved_target_basis(config);
                if config.optimization_level >= 3
                    && config.post_routing_cleanup
                    && config.backend.is_some()
                    && resolved_basis.as_ref().is_some_and(|basis| {
                        basis.len() == 2 && basis.contains("u") && basis.contains("cx")
                    })
                {
                    pm.add_pass(Box::new(phase_swap::PhaseSwapLoweringPass));
                }
                if config.optimization_level >= 3
                    && config.post_routing_cleanup
                    && config.routing_search.orient_swaps
                {
                    pm.add_pass(Box::new(optimization::OrientSwapDecompositionPass));
                }
                if let Some(ref basis) = resolved_basis {
                    pm.add_pass(Box::new(target_basis::TargetBasisPass::new(basis.clone())?));
                }
                if config.optimization_level >= 3
                    && config.backend.is_some()
                    && config.post_routing_cleanup
                    && config.clifford_simplification
                {
                    // Target translation has expanded routing SWAPs into CXs
                    // while preserving named local Cliffords. Simplify those
                    // newly exposed interactions without changing physical
                    // wires. Direction repair and final basis closure follow.
                    pm.add_pass(Box::new(
                        clifford_simplification::CliffordSimplificationPass {
                            allow_swap_replacements: false,
                        },
                    ));
                }

                pm.add_pass(Box::new(decomposition::BasisDecompositionPass));
                pm.add_pass(Box::new(KakSynthesisPass));

                if config.optimization_level >= 3 && config.post_routing_cleanup {
                    pm.add_pass(Box::new(optimization::GateFusionPass));
                    pm.add_pass(Box::new(optimization::SwapSimplificationPass));
                    pm.add_pass(Box::new(optimization::InverseCancellationPass));
                    pm.add_pass(Box::new(
                        optimization::ParameterSimplificationPass::default(),
                    ));
                    if config.two_qubit_block_synthesis {
                        // Operate on the already routed U/CX sequence, keeping
                        // the placement problem fixed. Direction repair and
                        // final target closure still run after synthesis.
                        pm.add_pass(Box::new(block_synthesis::TwoQubitBlockSynthesisPass));
                        if config.post_block_fusion {
                            pm.add_pass(Box::new(local_cleanup::PostBlockFusionPass));
                        }
                    }
                }

                // SWAP/controlled-gate lowering and cleanup can create fresh
                // CX gates. Correct their direction only after these passes.
                if let Some(backend) = &config.backend {
                    pm.add_pass(Box::new(decomposition::CxDirectionPass {
                        backend: backend.clone(),
                    }));
                    // Direction repair introduces H gates; lower only these
                    // remaining named gates to U before final basis closure.
                    pm.add_pass(Box::new(decomposition::BasisDecompositionPass));
                }
                if let Some(basis) = resolved_basis {
                    pm.add_pass(Box::new(target_basis::BasisClosurePass::new(basis)?));
                }
            } else if let Some(backend) = &config.backend {
                pm.add_pass(Box::new(decomposition::CxDirectionPass {
                    backend: backend.clone(),
                }));
            }
        }
    }

    Ok(pm)
}

struct LoweredCandidate {
    circuit: Circuit,
    properties: property_set::PropertySet,
    // Lowered candidates are immutable. Cache unavailable costs too, and do
    // not scan a single candidate when no comparison ever needs its cost.
    cost: OnceCell<Option<[usize; 3]>>,
}

impl LoweredCandidate {
    fn output_cost(&self) -> Option<[usize; 3]> {
        *self
            .cost
            .get_or_init(|| candidate_selection::output_cost(&self.circuit))
    }
}

fn prefer_lowered(
    candidate: &LoweredCandidate,
    current: &LoweredCandidate,
    reference: &LoweredCandidate,
) -> bool {
    match (
        candidate.output_cost(),
        current.output_cost(),
        reference.output_cost(),
    ) {
        (Some(candidate), Some(current), Some(reference)) => {
            candidate_selection::prefer_cost(candidate, current, reference)
        }
        _ => false,
    }
}

fn matching_route_properties(
    route: &layered_matching_line::Route,
    method: &'static str,
    track_adjoint: bool,
    refinement: Option<report::AdjointRefinement>,
) -> property_set::PropertySet {
    let mut properties = property_set::PropertySet::new();
    if let Some(counts) = refinement {
        properties.insert("partial_matching_adjoint_refinement", counts);
    }
    if track_adjoint {
        properties.insert(
            "partial_matching_adjoint_selected",
            route.initial.iter().enumerate().any(|(q, &p)| q != p),
        );
    }
    properties.insert("initial_layout", route.initial.clone());
    properties.insert("final_layout", route.final_map.clone());
    properties.insert("layout_route_evaluations", 0usize);
    properties.insert("swaps_inserted", route.swaps);
    properties.insert(method, (route.layers, route.swaps));
    properties
}

fn prefer_late_fusion(candidate: &LoweredCandidate, original: &LoweredCandidate) -> bool {
    let (Some(after), Some(before)) = (candidate.output_cost(), original.output_cost()) else {
        return false;
    };
    after.iter().zip(before).all(|(&a, b)| a <= b)
        && candidate.circuit.operations.len() < original.circuit.operations.len()
        && ["initial_layout", "final_layout"].into_iter().all(|key| {
            let layout = candidate.properties.get::<Vec<usize>>(key);
            layout.is_some() && layout == original.properties.get::<Vec<usize>>(key)
        })
}

#[derive(PartialEq, Eq)]
struct RoutingContextKey {
    logical_permutation: Option<Vec<usize>>,
    fredkin_placement: Option<Vec<usize>>,
    // Bit identity prevents floating metadata from silently merging branches.
    numerical_budget: (usize, usize, u64, u64),
    optimization_level: u8,
    phase_tree_routing: bool,
    physical_width: Option<usize>,
    directed_edges: Vec<(usize, usize)>,
    layout_trials: Option<usize>,
    layout_iterations: Option<usize>,
    routing_forward_sweep_limit: Option<NonZeroUsize>,
    routing_block_lookahead: Option<RoutingBlockLookahead>,
    lookahead_size: usize,
    lookahead_weight: Option<u64>,
    rank_progress: bool,
    commute_diagonal: bool,
    retain_candidates: bool,
    elide_output_permutations: bool,
}

impl RoutingContextKey {
    fn new(config: &TranspilerConfig, properties: &property_set::PropertySet) -> Self {
        let budget = numerical_policy::snapshot(properties);
        Self {
            logical_permutation: properties
                .get::<Vec<usize>>("logical_output_permutation")
                .cloned(),
            fredkin_placement: properties
                .get::<Vec<usize>>(layout::FREDKIN_LAYOUT)
                .cloned(),
            numerical_budget: (
                budget.accepted,
                budget.rejected,
                budget.residual_sum.to_bits(),
                budget.charged_error.to_bits(),
            ),
            optimization_level: config.optimization_level,
            phase_tree_routing: config.phase_tree_routing,
            physical_width: config.backend.as_ref().map(|backend| backend.num_qubits),
            directed_edges: config.backend.as_ref().map_or_else(Vec::new, |backend| {
                backend
                    .coupling_map
                    .raw_edges()
                    .iter()
                    .map(|edge| (edge.source().index(), edge.target().index()))
                    .collect()
            }),
            layout_trials: config.routing_search.layout_trials,
            layout_iterations: config.routing_search.layout_iterations,
            routing_forward_sweep_limit: config.routing_forward_sweep_limit,
            routing_block_lookahead: config.routing_block_lookahead,
            lookahead_size: config.routing_search.lookahead_size,
            lookahead_weight: match config.lookahead_strategy {
                routing::LookaheadStrategy::Static { weight } => Some(weight.to_bits()),
                routing::LookaheadStrategy::DynamicV2 => None,
            },
            rank_progress: config.routing_search.rank_progress,
            commute_diagonal: config.optimization_level >= 3
                && config.routing_search.commute_diagonal,
            retain_candidates: config.retain_routing_candidates
                && config.optimization_level >= 3
                && config.decompose_basis,
            elide_output_permutations: config.routing_search.elide_output_permutations,
        }
    }
}

/// Circuit equality normally considers +0 and -0 equal. Route reuse promises
/// identical inputs, including parameter bits and custom-definition literals.
fn same_circuit_bits(left: &Circuit, right: &Circuit) -> bool {
    use crate::ir::ast::{Expr, ParsedStatement};
    fn expr_bits(left: &Expr, right: &Expr) -> bool {
        match (left, right) {
            (Expr::Float(a), Expr::Float(b)) => a.to_bits() == b.to_bits(),
            (Expr::Var(a), Expr::Var(b)) => a == b,
            (Expr::Add(a, b), Expr::Add(c, d))
            | (Expr::Sub(a, b), Expr::Sub(c, d))
            | (Expr::Mul(a, b), Expr::Mul(c, d))
            | (Expr::Div(a, b), Expr::Div(c, d)) => expr_bits(a, c) && expr_bits(b, d),
            _ => false,
        }
    }
    fn statement_bits(left: &ParsedStatement, right: &ParsedStatement) -> bool {
        if left != right {
            return false;
        }
        match (left, right) {
            (ParsedStatement::Gate(_, _, a), ParsedStatement::Gate(_, _, b)) => {
                a.iter().zip(b).all(|(a, b)| expr_bits(a, b))
            }
            (ParsedStatement::GateDef(_, _, _, a), ParsedStatement::GateDef(_, _, _, b)) => {
                a.iter().zip(b).all(|(a, b)| statement_bits(a, b))
            }
            (ParsedStatement::If(_, _, a), ParsedStatement::If(_, _, b)) => statement_bits(a, b),
            _ => true,
        }
    }
    left == right
        && left
            .operations
            .iter()
            .zip(&right.operations)
            .all(|(a, b)| match (a, b) {
                (Operation::Gate { params: a, .. }, Operation::Gate { params: b, .. }) => {
                    a.iter().zip(b).all(|(a, b)| a.to_bits() == b.to_bits())
                }
                // Prepared routing inputs contain only gates and barriers. Do not
                // extend reuse to unsupported/dynamic operations by assumption.
                (Operation::Barrier { .. }, Operation::Barrier { .. }) => true,
                _ => false,
            })
        && left.custom_gates.defs.iter().all(|(name, definition)| {
            let other = &right.custom_gates.defs[name];
            definition
                .body
                .iter()
                .zip(&other.body)
                .all(|(a, b)| statement_bits(a, b))
        })
}

struct RoutingCheckpoint {
    prepared: Circuit,
    context: RoutingContextKey,
    routed: Circuit,
    initial_layout: Option<Vec<usize>>,
    final_layout: Option<Vec<usize>>,
    swaps_inserted: Option<usize>,
    phase_tree_selected: Option<bool>,
    alternatives: Vec<routing::RoutingOutputCandidate>,
}

impl RoutingCheckpoint {
    fn capture(
        prepared: &Circuit,
        context: RoutingContextKey,
        routed: &Circuit,
        properties: &property_set::PropertySet,
    ) -> Self {
        Self {
            prepared: prepared.clone(),
            context,
            routed: routed.clone(),
            initial_layout: properties.get::<Vec<usize>>("initial_layout").cloned(),
            final_layout: properties.get::<Vec<usize>>("final_layout").cloned(),
            swaps_inserted: properties.get::<usize>("swaps_inserted").copied(),
            phase_tree_selected: properties.get::<bool>("phase_tree_selected").copied(),
            alternatives: properties
                .get::<Vec<routing::RoutingOutputCandidate>>("routing_output_candidates")
                .cloned()
                .unwrap_or_default(),
        }
    }

    fn restore(&self, properties: &mut property_set::PropertySet) -> Circuit {
        // Only routing outputs cross this boundary. The new branch keeps its
        // own prefix ledger, logical permutation and Clifford diagnostics.
        if let Some(value) = &self.initial_layout {
            properties.insert("initial_layout", value.clone());
        }
        if let Some(value) = &self.final_layout {
            properties.insert("final_layout", value.clone());
        }
        if let Some(value) = self.swaps_inserted {
            properties.insert("swaps_inserted", value);
        }
        if let Some(selected) = self.phase_tree_selected {
            properties.insert("phase_tree_selected", selected);
        }
        properties.insert("routing_output_candidates", self.alternatives.clone());
        properties.insert("layout_route_evaluations", 0usize);
        self.routed.clone()
    }
}

struct RoutingReuse {
    enabled: bool,
    checkpoints: Vec<RoutingCheckpoint>,
    shortest_path_fallback: bool,
}

impl RoutingReuse {
    fn new(config: &TranspilerConfig) -> Self {
        Self {
            enabled: config.retain_routing_candidates
                && config.optimization_level >= 3
                && config.decompose_basis
                && config.backend.is_some()
                && config.routing_search.elide_output_permutations
                && config.clifford_simplification,
            checkpoints: Vec::new(),
            shortest_path_fallback: false,
        }
    }
}

fn run_stage(
    manager: &mut PassManager,
    input: &Circuit,
    profile: bool,
    label: &str,
    diagnostics: &mut Vec<PassDiagnostic>,
) -> Result<Circuit> {
    if profile {
        let (output, mut entries) = manager.try_run_profiled(input)?;
        if !label.is_empty() {
            for entry in &mut entries {
                entry.output.stage = format!("{label}::{}", entry.output.stage);
            }
        }
        diagnostics.extend(entries);
        Ok(output)
    } else {
        manager.try_run(input)
    }
}

/// Lower each retained route from its own metadata checkpoint. In particular,
/// rejected numerical rewrites must neither spend the winner's allowance nor
/// reset the allowance already spent by the shared optimization prefix.
fn lower_candidate(
    circuit: &Circuit,
    properties: property_set::PropertySet,
    config: &TranspilerConfig,
    terminal: &[Operation],
    label: &str,
    diagnostics: &mut Vec<PassDiagnostic>,
) -> Result<LoweredCandidate> {
    let mut manager = build_pass_manager_for(config, Stage::Lower)?;
    manager.property_set = properties;
    if late_fusion_enabled(config)
        && manager
            .property_set
            .get::<(usize, usize)>("partial_matching_sparse")
            .is_some()
    {
        numerical_policy::prioritize_late_fusion(&mut manager.property_set);
    }
    if config.phase_tree_skip_numeric_blocks
        && manager.property_set.get::<bool>("phase_tree_selected") == Some(&true)
    {
        manager
            .property_set
            .insert("phase_tree_skip_numeric_blocks", true);
    }
    let lowered = run_stage(
        &mut manager,
        circuit,
        config.profile_passes,
        label,
        diagnostics,
    )?;
    let output = restore_terminal_readout(
        lowered,
        terminal,
        manager.property_set.get::<Vec<usize>>("final_layout"),
    );
    validate_output(&output, config)?;
    Ok(LoweredCandidate {
        circuit: output,
        properties: manager.property_set,
        cost: OnceCell::new(),
    })
}

fn late_fusion_enabled(config: &TranspilerConfig) -> bool {
    config.prioritize_late_fusion
        && config.optimization_level == 3
        && config.decompose_basis
        && config.post_routing_cleanup
        && config.two_qubit_block_synthesis
        && config.post_block_fusion
        && resolved_target_basis(config)
            .is_some_and(|basis| basis.len() == 2 && basis.contains("u") && basis.contains("cx"))
}

fn route_and_lower(
    after_opt: &Circuit,
    prefix_properties: &property_set::PropertySet,
    config: &TranspilerConfig,
    terminal: &[Operation],
    label: &str,
    diagnostics: &mut Vec<PassDiagnostic>,
    reuse: &mut RoutingReuse,
) -> Result<Vec<LoweredCandidate>> {
    let stage = if reuse.enabled {
        Stage::PrepareRouting
    } else {
        Stage::PrepareAndRoute
    };
    let mut preparation = build_pass_manager_for(config, stage)?;
    if reuse.shortest_path_fallback {
        preparation
            .property_set
            .insert("routing_shortest_path_fallback", true);
    } else if let Some(placement) = prefix_properties.get::<Vec<usize>>(layout::FREDKIN_LAYOUT) {
        preparation
            .property_set
            .insert(layout::FREDKIN_LAYOUT, placement.clone());
    }
    numerical_policy::fork(prefix_properties, &mut preparation.property_set);
    if let Some(stats) = prefix_properties
        .get::<clifford_simplification::CliffordSimplificationStats>(
            "clifford_simplification_stats",
        )
    {
        preparation
            .property_set
            .insert("clifford_simplification_stats", stats.clone());
    }
    let prepared = run_stage(
        &mut preparation,
        after_opt,
        config.profile_passes,
        label,
        diagnostics,
    )?;
    let mut router = if reuse.enabled {
        let mut router = build_pass_manager_for(config, Stage::LayoutAndRoute)?;
        router.property_set = preparation.property_set;
        router
    } else {
        preparation
    };
    let context = reuse
        .enabled
        .then(|| RoutingContextKey::new(config, &router.property_set));
    let checkpoint = context.as_ref().and_then(|context| {
        reuse.checkpoints.iter().find(|checkpoint| {
            checkpoint.context == *context && same_circuit_bits(&checkpoint.prepared, &prepared)
        })
    });
    let routed = if !reuse.enabled {
        // Keep the original single stage and its copy count when reuse cannot
        // be useful (lower levels, opt-outs, no backend, or no Clifford pass).
        prepared
    } else if let Some(checkpoint) = checkpoint {
        let started = config.profile_passes.then(std::time::Instant::now);
        let output = checkpoint.restore(&mut router.property_set);
        if let Some(started) = started {
            let elapsed_ns = started.elapsed().as_nanos() as u64;
            let name = if label.is_empty() {
                "ReuseRoutingCheckpoint".to_owned()
            } else {
                format!("{label}::ReuseRoutingCheckpoint")
            };
            diagnostics.push(PassDiagnostic {
                elapsed_ns,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(name, &output),
            });
        }
        output
    } else {
        let output = run_stage(
            &mut router,
            &prepared,
            config.profile_passes,
            label,
            diagnostics,
        )?;
        if let Some(context) = context {
            // There are at most two route policies in each of the primary and
            // pre-Clifford continuations. Keep this cache local and bounded.
            if reuse.checkpoints.len() < 4 {
                reuse.checkpoints.push(RoutingCheckpoint::capture(
                    &prepared,
                    context,
                    &output,
                    &router.property_set,
                ));
            }
        }
        output
    };
    let alternatives = router
        .property_set
        .remove::<Vec<routing::RoutingOutputCandidate>>("routing_output_candidates")
        .map(|values| *values)
        .unwrap_or_default();
    // Only these properties are consumed by lowering. Other route-search
    // diagnostics belong to the incumbent search, not to a challenger.
    let alternatives: Vec<_> = alternatives
        .into_iter()
        .map(|alternative| {
            let mut properties = property_set::PropertySet::new();
            numerical_policy::fork(&router.property_set, &mut properties);
            if let Some(permutation) = router
                .property_set
                .get::<Vec<usize>>("logical_output_permutation")
            {
                properties.insert("logical_output_permutation", permutation.clone());
            }
            if let Some(stats) = router
                .property_set
                .get::<clifford_simplification::CliffordSimplificationStats>(
                "clifford_simplification_stats",
            ) {
                properties.insert("clifford_simplification_stats", stats.clone());
            }
            properties.insert("initial_layout", alternative.initial_layout);
            properties.insert("final_layout", alternative.final_layout);
            properties.insert("swaps_inserted", alternative.swaps_inserted);
            (alternative.circuit, properties, alternative.origin)
        })
        .collect();
    let incumbent = lower_candidate(
        &routed,
        router.property_set,
        config,
        terminal,
        label,
        diagnostics,
    )?;
    let mut candidates = vec![incumbent];
    for (circuit, properties, origin) in alternatives {
        match lower_candidate(&circuit, properties, config, terminal, origin, diagnostics) {
            Ok(candidate) => candidates.push(candidate),
            Err(error) => warn_diagnostic(format_args!("discarded {origin} candidate: {error}")),
        }
    }
    Ok(candidates)
}

fn finish_compilation(
    after_opt: &Circuit,
    prefix_properties: &property_set::PropertySet,
    config: &TranspilerConfig,
    terminal: &[Operation],
    diagnostics: &mut Vec<PassDiagnostic>,
) -> Result<LoweredCandidate> {
    let mark = diagnostics.len();
    let result = finish_compilation_with_reuse(
        after_opt,
        prefix_properties,
        config,
        terminal,
        diagnostics,
        &mut RoutingReuse::new(config),
    );
    let Err(error @ QRustError::DisconnectedTopology { .. }) = result else {
        return result;
    };
    // A stalled beam can report the same error as an unreachable pair.
    // Retry from the optimized circuit only when the mandatory route failed.
    // Every successful ordinary search keeps its existing output and maps.
    diagnostics.truncate(mark);
    warn_diagnostic(format_args!(
        "ordinary routing reported {error}; trying shortest-path routing"
    ));
    let mut fallback = config.clone();
    fallback.retain_routing_candidates = false;
    finish_compilation_with_reuse(
        after_opt,
        prefix_properties,
        &fallback,
        terminal,
        diagnostics,
        &mut RoutingReuse {
            enabled: false,
            checkpoints: Vec::new(),
            shortest_path_fallback: true,
        },
    )
    .map_err(|fallback_error| report_fallback_error(error, fallback_error))
}

fn report_fallback_error(ordinary: QRustError, fallback: QRustError) -> QRustError {
    warn_diagnostic(format_args!(
        "shortest-path routing failed after {ordinary}: {fallback}"
    ));
    match fallback {
        // Retain the public disconnection witness returned by the ordinary route.
        QRustError::DisconnectedTopology { .. } => ordinary,
        QRustError::Routing(reason) => {
            QRustError::Routing(format!("{reason} (ordinary routing reported {ordinary})"))
        }
        other => other,
    }
}

fn finish_compilation_with_reuse(
    after_opt: &Circuit,
    prefix_properties: &property_set::PropertySet,
    config: &TranspilerConfig,
    terminal: &[Operation],
    diagnostics: &mut Vec<PassDiagnostic>,
    reuse: &mut RoutingReuse,
) -> Result<LoweredCandidate> {
    let mut candidates = route_and_lower(
        after_opt,
        prefix_properties,
        config,
        terminal,
        "",
        diagnostics,
        reuse,
    )?;
    let retain_local = config.retain_routing_candidates
        && config.optimization_level >= 3
        && config.decompose_basis
        && config.routing_search.elide_output_permutations
        && config.backend.as_ref().is_some_and(|backend| {
            candidate_selection::has_connected_interior_swaps(after_opt, backend)
        });
    if retain_local {
        let mut retained_config = config.clone();
        retained_config.routing_search.elide_output_permutations = false;
        // One independently compiled local sequence, with no nested portfolio.
        retained_config.retain_routing_candidates = false;
        match route_and_lower(
            after_opt,
            prefix_properties,
            &retained_config,
            terminal,
            "retained-input",
            diagnostics,
            reuse,
        ) {
            Ok(retained) => candidates.extend(retained),
            Err(error) => warn_diagnostic(format_args!("discarded retained input: {error}")),
        }
    }
    // Eligibility is always measured against the unmodified routing policy,
    // not the previous challenger. Otherwise two incomparable improvements
    // could make the result depend on which candidate happened to run first.
    let mut best = 0;
    for index in 1..candidates.len() {
        if prefer_lowered(&candidates[index], &candidates[best], &candidates[0]) {
            best = index;
        }
    }
    fn simplification_for(
        candidate: &LoweredCandidate,
    ) -> Option<&clifford_simplification::CliffordSimplificationStats> {
        candidate
            .properties
            .get::<clifford_simplification::CliffordSimplificationStats>(
                "clifford_simplification_stats",
            )
            .filter(|stats| stats.rewrites > 0)
    }
    // A post-routing rewrite can occur only on an alternative route. Prefer
    // the portfolio winner's diagnostics, but any changed route triggers the
    // independent continuation even if the incumbent was unchanged.
    let attempted_simplification = simplification_for(&candidates[best])
        .or_else(|| candidates.iter().find_map(simplification_for))
        .cloned();
    let retain_pre_clifford = config.retain_routing_candidates
        && config.optimization_level >= 3
        && config.decompose_basis
        && config.backend.is_some()
        && config.routing_search.elide_output_permutations
        && config.clifford_simplification;
    if let Some(attempted_simplification) = attempted_simplification.filter(|_| retain_pre_clifford)
    {
        let rewritten_output_cost = candidates[best]
            .output_cost()
            .expect("validated lowered output has a structural cost");
        let mut retained_config = config.clone();
        retained_config.clifford_simplification = false;
        let first_diagnostic = diagnostics.len();
        // Share the optimization prefix, and reuse routing only when its full
        // prepared input and context match. This continuation still owns its
        // ledger, logical permutation, physical maps and all lowering counters.
        // Disabling this one pass prevents recursive quality continuations.
        let retained = finish_compilation_with_reuse(
            after_opt,
            prefix_properties,
            &retained_config,
            terminal,
            diagnostics,
            reuse,
        );
        for entry in &mut diagnostics[first_diagnostic..] {
            entry.output.stage = format!("pre-clifford-input::{}", entry.output.stage);
        }
        let mut stats = report::CliffordRetentionStats {
            rewritten_output_cost,
            retained_output_cost: None,
            selected_output_cost: rewritten_output_cost,
            selected_retained_input: false,
            retained_compilation_failed: false,
            attempted_simplification,
        };
        match retained {
            Ok(retained) => {
                let retained_cost = retained
                    .output_cost()
                    .expect("validated retained output has a structural cost");
                stats.retained_output_cost = Some(retained_cost);
                let reference = candidates.len();
                candidates.push(retained);
                best = reference;
                // The reference is the fully compiled input before Clifford
                // rewrites, not an intermediate routing score or a moving
                // winner. Reconsider every rewritten route against it.
                for index in 0..reference {
                    if prefer_lowered(
                        &candidates[index],
                        &candidates[best],
                        &candidates[reference],
                    ) {
                        best = index;
                    }
                }
                stats.selected_retained_input = best == reference;
                stats.selected_output_cost = candidates[best]
                    .output_cost()
                    .expect("validated selected output has a structural cost");
            }
            Err(error) => {
                stats.retained_compilation_failed = true;
                warn_diagnostic(format_args!("discarded pre-Clifford input: {error}"));
            }
        }
        candidates[best]
            .properties
            .insert("clifford_retention_stats", stats);
    }
    Ok(candidates.swap_remove(best))
}

fn bypassed_phase_recovery() -> property_set::PropertySet {
    let mut properties = property_set::PropertySet::new();
    for counter in [
        "phase_gadgets_recovered",
        "phase_gadgets_recovered_z_core",
        "phase_gadgets_recovered_x_core",
    ] {
        properties.insert(counter, 0usize);
    }
    properties
}

/// Both public entry points use the same admission, fallback, and final
/// lowering. An unsuccessful structural probe leaves the regular optimizer
/// its original input and numerical ledger.
fn compile_prefix(
    prefix: &Circuit,
    terminal: &[Operation],
    config: &TranspilerConfig,
    profile_optimization: bool,
    diagnostics: &mut Vec<PassDiagnostic>,
) -> Result<(Circuit, property_set::PropertySet, LoweredCandidate)> {
    if config.structured_grover && config.optimization_level >= 3 && config.decompose_basis {
        let started = profile_optimization.then(std::time::Instant::now);
        let admission = config
            .backend
            .as_ref()
            .and_then(|backend| structured_grover::try_admit(prefix, backend));
        if let Some(started) = started {
            diagnostics.push(PassDiagnostic {
                elapsed_ns: started.elapsed().as_nanos() as u64,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(
                    "StructuredGroverAdmission",
                    admission.as_ref().map_or(prefix, |a| &a.0),
                ),
            });
        }
        if let Some((optimized, routed, properties)) = admission {
            let mark = diagnostics.len();
            match lower_candidate(
                &routed,
                properties,
                config,
                terminal,
                "structured-grover",
                diagnostics,
            ) {
                Ok(selected) => {
                    return Ok((optimized, bypassed_phase_recovery(), selected));
                }
                Err(error) => {
                    diagnostics.truncate(mark);
                    warn_diagnostic(format_args!("discarded structured Grover route: {error}"));
                }
            }
        }
    }
    if config.structured_walk
        && config.optimization_level >= 3
        && config.decompose_basis
        && config.routing_search.elide_output_permutations
    {
        let started = profile_optimization.then(std::time::Instant::now);
        let admission = config
            .backend
            .as_ref()
            .and_then(|backend| structured_walk::try_admit(prefix, backend));
        if let Some(started) = started {
            diagnostics.push(PassDiagnostic {
                elapsed_ns: started.elapsed().as_nanos() as u64,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(
                    "StructuredWalkAdmission",
                    admission.as_ref().map_or(prefix, |a| &a.0),
                ),
            });
        }
        if let Some((routed, properties)) = admission {
            let mark = diagnostics.len();
            match lower_candidate(
                &routed,
                properties,
                config,
                terminal,
                "structured-walk",
                diagnostics,
            ) {
                Ok(selected) => {
                    return Ok((prefix.clone(), bypassed_phase_recovery(), selected));
                }
                Err(error) => {
                    diagnostics.truncate(mark);
                    warn_diagnostic(format_args!("discarded structured walk route: {error}"));
                }
            }
        }
    }
    if config.phase_tree_native_qft
        && config.recover_phase_gadgets
        && phase_tree_context_supported(config)
    {
        let started = profile_optimization.then(std::time::Instant::now);
        let admission = phase_tree_native_qft::try_admit(prefix, config);
        if let Some(started) = started {
            diagnostics.push(PassDiagnostic {
                elapsed_ns: started.elapsed().as_nanos() as u64,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(
                    "NativeQftPhaseTreeAdmission",
                    admission.as_ref().map_or(prefix, |a| &a.routed),
                ),
            });
        }
        if let Some(a) = admission {
            let mark = diagnostics.len();
            match lower_candidate(
                &a.routed,
                a.route_properties,
                config,
                terminal,
                "native-qft",
                diagnostics,
            ) {
                Ok(selected) => return Ok((a.optimized, a.prefix_properties, selected)),
                Err(error) => {
                    diagnostics.truncate(mark);
                    warn_diagnostic(format_args!(
                        "discarded native QFT phase-tree route: {error}"
                    ));
                }
            }
        }
    }
    if phase_tree_enabled(config) && config.recover_phase_gadgets {
        let started = profile_optimization.then(std::time::Instant::now);
        let admission = phase_tree_encoding::try_admit(prefix, config);
        if let Some(started) = started {
            diagnostics.push(PassDiagnostic {
                elapsed_ns: started.elapsed().as_nanos() as u64,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(
                    "EncodedPhaseTreeAdmission",
                    admission.as_ref().map_or(prefix, |a| &a.routed),
                ),
            });
        }
        if let Some(a) = admission {
            let depth_selected = a
                .route_properties
                .get::<report::PhaseTreeDepthChoice>("phase_tree_difference_depth_choice")
                .is_some_and(|choice| choice.changed);
            let difference_selected = a
                .route_properties
                .get::<usize>("phase_tree_difference_cx")
                .is_some();
            let line_selected = a
                .route_properties
                .get::<usize>("phase_tree_line_cx")
                .is_some();
            let mark = diagnostics.len();
            match lower_candidate(
                &a.routed,
                a.route_properties,
                config,
                terminal,
                "",
                diagnostics,
            ) {
                Ok(selected) => return Ok((a.optimized, a.prefix_properties, selected)),
                Err(error) => {
                    diagnostics.truncate(mark);
                    warn_diagnostic(format_args!("discarded encoded phase-tree route: {error}"));
                    if line_selected {
                        let mut parent = config.clone();
                        parent.phase_tree_line_schedule = false;
                        return compile_prefix(
                            prefix,
                            terminal,
                            &parent,
                            profile_optimization,
                            diagnostics,
                        );
                    }
                    if difference_selected {
                        let mut incumbent_config = config.clone();
                        incumbent_config.phase_tree_difference_depth = false;
                        if !depth_selected {
                            incumbent_config.phase_tree_difference = false;
                        }
                        return compile_prefix(
                            prefix,
                            terminal,
                            &incumbent_config,
                            profile_optimization,
                            diagnostics,
                        );
                    }
                }
            }
        }
    }
    // The diagonal-unitary QPE shape contains a target phase star followed by
    // an inverse transform. Synthesize that common semantic input once, before
    // optional Clifford rewrites can create two almost identical route searches.
    // Ordinary Fourier and matching circuits keep their existing admission paths.
    if phase_tree_enabled(config) && config.recover_phase_gadgets {
        let started = profile_optimization.then(std::time::Instant::now);
        let admission = phase_star::try_admit(prefix, config);
        if let Some(started) = started {
            diagnostics.push(PassDiagnostic {
                elapsed_ns: started.elapsed().as_nanos() as u64,
                layout_route_evaluations: Some(0),
                output: StageSnapshot::capture(
                    "QpePhaseStarAdmission",
                    admission.as_ref().map_or(prefix, |a| &a.routed),
                ),
            });
        }
        if let Some(a) = admission {
            let mark = diagnostics.len();
            match lower_candidate(
                &a.routed,
                a.route_properties,
                config,
                terminal,
                "qpe-phase-star",
                diagnostics,
            ) {
                Ok(selected) => return Ok((a.optimized, a.prefix_properties, selected)),
                Err(error) => {
                    diagnostics.truncate(mark);
                    warn_diagnostic(format_args!("discarded QPE phase-star route: {error}"));
                }
            }
        }
    }
    if (config.layered_matching_line || config.partial_matching_sparse)
        && config.optimization_level == 3
        && config.decompose_basis
        && config.routing_search.elide_output_permutations
        && !config.capture_phase_recovery
        && terminal.is_empty()
        && resolved_target_basis(config)
            .is_some_and(|basis| basis.len() == 2 && basis.contains("u") && basis.contains("cx"))
    {
        let started = profile_optimization.then(std::time::Instant::now);
        if let Some((r, sparse, refinement)) = config.backend.as_ref().and_then(|backend| {
            if config.layered_matching_line {
                if let Some(route) = layered_matching_line::route(
                    prefix,
                    backend,
                    config.capture_layered_matching_line,
                ) {
                    return Some((route, false, None));
                }
            }
            if config.partial_matching_sparse {
                if config.partial_matching_adjoint_refinement {
                    return layered_matching_line::sparse::route_with_iterative_adjoint(
                        prefix, backend,
                    )
                    .map(|(route, counts)| (route, true, Some(counts)));
                }
                let route = if config.partial_matching_adjoint {
                    layered_matching_line::sparse::route_with_adjoint(prefix, backend)
                } else {
                    layered_matching_line::sparse::route(
                        prefix,
                        backend,
                        config.partial_matching_next2,
                    )
                };
                return route.map(|r| (r, true, None));
            }
            None
        }) {
            let mut search = report::SwapCostSearch::default();
            let challenger = if sparse && refinement.is_some() && config.partial_matching_swap_cost
            {
                layered_matching_line::sparse::swap_cost_alternative(
                    prefix,
                    config
                        .backend
                        .as_ref()
                        .expect("sparse route requires backend"),
                    &r,
                    &mut search,
                )
            } else {
                None
            };
            let mut beam = report::CarriedBeamSearch::default();
            let mut transfer = report::NativeDepthTransfer::default();
            let mut transfer_probe = config
                .partial_matching_native_depth_transfer
                .then(layered_matching_line::sparse::TransferRawProbe::default);
            let beam_route =
                if config.partial_matching_carried_beam && sparse && search.completed == 4 {
                    // The protected raw baseline may be different from the original iterative route.
                    let raw_reference = challenger.as_ref().unwrap_or(&r);
                    layered_matching_line::sparse::carried_alternative(
                        prefix,
                        config
                            .backend
                            .as_ref()
                            .expect("sparse route requires backend"),
                        raw_reference,
                        &mut beam,
                        transfer_probe.as_mut(),
                    )
                } else {
                    None
                };
            let transfer_route = if beam.attempted {
                transfer_probe.and_then(|probe| {
                    let original = challenger.as_ref().unwrap_or(&r);
                    probe.materialize(
                        prefix,
                        config
                            .backend
                            .as_ref()
                            .expect("sparse route requires backend"),
                        &original.initial,
                        &beam,
                        &mut transfer,
                    )
                })
            } else {
                None
            };
            let mark = diagnostics.len();
            if let Some(started) = started {
                diagnostics.push(PassDiagnostic {
                    elapsed_ns: started.elapsed().as_nanos() as u64,
                    layout_route_evaluations: Some(0),
                    output: StageSnapshot::capture(
                        if sparse {
                            "PartialMatchingSparseRoute"
                        } else {
                            "LayeredMatchingLineRoute"
                        },
                        &r.circuit,
                    ),
                });
            }
            // Select the route with the ordinary lowering settings first.
            // Priority changes gate costs and must not change that choice.
            let baseline_config = (sparse && late_fusion_enabled(config)).then(|| {
                let mut baseline = config.clone();
                baseline.prioritize_late_fusion = false;
                baseline
            });
            let selection_config = baseline_config.as_ref().unwrap_or(config);
            let mut selected_route = &r;
            let mut sparse_witness =
                (sparse && config.capture_partial_matching_sparse).then(|| {
                    report::SparseMatchingWitness {
                        initial_layout: r.initial.clone(),
                        final_layout: r.final_map.clone(),
                        routed_qasm: r.circuit.to_qasm(None),
                    }
                });
            let method = if sparse {
                "partial_matching_sparse"
            } else {
                "layered_matching_line"
            };
            let properties = matching_route_properties(
                &r,
                method,
                config.partial_matching_adjoint && sparse,
                refinement,
            );
            match lower_candidate(
                &r.circuit,
                properties,
                selection_config,
                terminal,
                "",
                diagnostics,
            ) {
                Ok(mut selected) => {
                    if let Some(alternative) = &challenger {
                        // A fully independent property set ensures error ledgers, maps and pass
                        // records all refer to the selected physical circuit.
                        let alternate_props = matching_route_properties(
                            alternative,
                            "partial_matching_sparse",
                            true,
                            refinement,
                        );
                        let diag_start = diagnostics.len();
                        match lower_candidate(
                            &alternative.circuit,
                            alternate_props,
                            selection_config,
                            terminal,
                            "swap-cost",
                            diagnostics,
                        ) {
                            Ok(proposed) => {
                                search.lowered = true;
                                if prefer_lowered(&proposed, &selected, &selected) {
                                    if config.capture_partial_matching_sparse {
                                        sparse_witness = Some(report::SparseMatchingWitness {
                                            initial_layout: alternative.initial.clone(),
                                            final_layout: alternative.final_map.clone(),
                                            routed_qasm: alternative.circuit.to_qasm(None),
                                        });
                                    }
                                    selected = proposed;
                                    selected_route = alternative;
                                    search.selected_policy = search.raw_policy;
                                }
                            }
                            Err(error) => {
                                diagnostics.truncate(diag_start);
                                warn_diagnostic(format_args!(
                                    "discarded optional SWAP-cost native route: {error}"
                                ));
                            }
                        }
                    }
                    if let Some(alternative) = &beam_route {
                        // A fully independent property set ensures error ledgers, maps and pass
                        // records all refer to the selected physical circuit.
                        let alternate_props = matching_route_properties(
                            alternative,
                            "partial_matching_sparse",
                            true,
                            refinement,
                        );
                        let diag_start = diagnostics.len();
                        match lower_candidate(
                            &alternative.circuit,
                            alternate_props,
                            selection_config,
                            terminal,
                            "carried-beam",
                            diagnostics,
                        ) {
                            Ok(proposed) => {
                                beam.lowered = true;
                                if prefer_lowered(&proposed, &selected, &selected) {
                                    if config.capture_partial_matching_sparse {
                                        sparse_witness = Some(report::SparseMatchingWitness {
                                            initial_layout: alternative.initial.clone(),
                                            final_layout: alternative.final_map.clone(),
                                            routed_qasm: alternative.circuit.to_qasm(None),
                                        });
                                    }
                                    selected = proposed;
                                    selected_route = alternative;
                                    beam.selected = true;
                                }
                            }
                            Err(error) => {
                                diagnostics.truncate(diag_start);
                                warn_diagnostic(format_args!(
                                    "discarded optional carried-beam native route: {error}"
                                ));
                            }
                        }
                    }
                    if let Some(alternative) = &transfer_route {
                        // A fully independent property set ensures error ledgers, maps and pass
                        // records all refer to the selected physical circuit.
                        let alternate_props = matching_route_properties(
                            alternative,
                            "partial_matching_sparse",
                            true,
                            refinement,
                        );
                        let diag_start = diagnostics.len();
                        match lower_candidate(
                            &alternative.circuit,
                            alternate_props,
                            selection_config,
                            terminal,
                            "native-depth-transfer",
                            diagnostics,
                        ) {
                            Ok(proposed) => {
                                transfer.lowered = true;
                                transfer.native_reference = selected.output_cost();
                                transfer.native_challenger = proposed.output_cost();
                                let protected =
                                    match (transfer.native_challenger, transfer.native_reference) {
                                        (Some(a), Some(b)) => {
                                            a[0] < b[0] && a[1] <= b[1] && a[2] <= b[2]
                                        }
                                        _ => false,
                                    };
                                if protected {
                                    if config.capture_partial_matching_sparse {
                                        sparse_witness = Some(report::SparseMatchingWitness {
                                            initial_layout: alternative.initial.clone(),
                                            final_layout: alternative.final_map.clone(),
                                            routed_qasm: alternative.circuit.to_qasm(None),
                                        });
                                    }
                                    selected = proposed;
                                    selected_route = alternative;
                                    transfer.selected = true;
                                }
                            }
                            Err(error) => {
                                diagnostics.truncate(diag_start);
                                warn_diagnostic(format_args!("discarded optional native-depth-transfer native route: {error}"));
                            }
                        }
                    }
                    if baseline_config.is_some() {
                        let props = matching_route_properties(
                            selected_route,
                            method,
                            selected
                                .properties
                                .get::<bool>("partial_matching_adjoint_selected")
                                .is_some(),
                            refinement,
                        );
                        let diag_start = diagnostics.len();
                        match lower_candidate(
                            &selected_route.circuit,
                            props,
                            config,
                            terminal,
                            "late-fusion",
                            diagnostics,
                        ) {
                            Ok(proposed) if prefer_late_fusion(&proposed, &selected) => {
                                selected = proposed
                            }
                            Ok(_) => {}
                            Err(error) => {
                                diagnostics.truncate(diag_start);
                                warn_diagnostic(format_args!(
                                    "discarded optional late fusion: {error}"
                                ));
                            }
                        }
                    }
                    if config.partial_matching_native_depth_transfer && sparse {
                        selected
                            .properties
                            .insert("native_depth_transfer", transfer);
                    }
                    if config.partial_matching_carried_beam && sparse {
                        selected
                            .properties
                            .insert("partial_matching_carried_beam", beam);
                    }
                    if config.partial_matching_swap_cost && sparse {
                        selected
                            .properties
                            .insert("partial_matching_swap_cost", search);
                    }
                    let mut prefix_properties = property_set::PropertySet::new();
                    // This route schedules the input stream directly, before any ordinary
                    // phase or encoded-swap recovery. No such rewrites were applied.
                    if config.recover_phase_gadgets {
                        for key in [
                            "phase_gadgets_recovered",
                            "phase_gadgets_recovered_z_core",
                            "phase_gadgets_recovered_x_core",
                        ] {
                            prefix_properties.insert(key, 0usize);
                        }
                    }
                    if config.encoded_swap_recognition {
                        prefix_properties.insert(
                            "encoded_swap_stats",
                            encoded_swaps::EncodedSwapStats::default(),
                        );
                    }
                    if let Some(witness) = sparse_witness {
                        prefix_properties.insert("partial_matching_sparse_witness", witness);
                    }
                    if let Some(witness) = r.witness {
                        prefix_properties.insert("layered_matching_line_witness", witness);
                    }
                    return Ok((prefix.clone(), prefix_properties, selected));
                }
                Err(error) => {
                    diagnostics.truncate(mark);
                    if sparse {
                        warn_diagnostic(format_args!(
                            "discarded partial matching sparse route: {error}"
                        ));
                    } else {
                        warn_diagnostic(format_args!(
                            "discarded layered matching line route: {error}"
                        ));
                    }
                }
            }
        }
    }
    let mut optimization = build_pass_manager_for(config, Stage::Optimize)?;
    if cfg!(feature = "shared-fredkin-placement") && config.optimization_level == 3 {
        if let Some(placement) = config
            .backend
            .as_ref()
            .and_then(|backend| layout::shared_fredkin_placement(prefix, backend))
        {
            optimization
                .property_set
                .insert(layout::FREDKIN_LAYOUT, placement);
        }
    }
    let optimized = run_stage(
        &mut optimization,
        prefix,
        profile_optimization,
        "",
        diagnostics,
    )?;
    let selected = finish_compilation(
        &optimized,
        &optimization.property_set,
        config,
        terminal,
        diagnostics,
    )?;
    Ok((optimized, optimization.property_set, selected))
}

/// Compile a well-formed circuit and validate the final gate basis and hardware
/// constraints. Supports unitary gates and barriers with optional terminal
/// measurements; reset, conditional operations, and mid-circuit measurement
/// currently return [`QRustError::Unsupported`] before any transformation.
pub fn transpile(circuit: &Circuit, config: Option<TranspilerConfig>) -> Result<Circuit> {
    let config = config.unwrap_or_default();
    validate_input(circuit, &config)?;
    // Optimize only the unitary prefix. Independent measurements must not be
    // pulled earlier by DAG scheduling, and their classical write order must
    // survive routing and trailing-SWAP elision unchanged.
    let (prefix, terminal) = split_terminal_readout(circuit);
    let (_, _, output) = compile_prefix(&prefix, terminal, &config, false, &mut Vec::new())?;
    Ok(output.circuit)
}

/// Like [`transpile`], but additionally returns a
/// [`TranspilationReport`] describing per-stage circuit metrics.
///
/// Captures three checkpoints — input, post-optimization, and final —
/// plus the initial/final layouts recorded by the router, when present,
/// and is guaranteed to produce the **same final circuit as
/// [`transpile`]** for the same input/config (the pipeline is split, not
/// re-run). Set `profile_passes` to collect per-pass timing and gate metrics
/// separately from performance measurements.
pub fn transpile_with_report(
    circuit: &Circuit,
    config: Option<TranspilerConfig>,
) -> Result<(Circuit, TranspilationReport)> {
    let config = config.unwrap_or_default();
    validate_input(circuit, &config)?;
    let (prefix, terminal) = split_terminal_readout(circuit);
    let mut report = TranspilationReport::new();
    report.push(StageSnapshot::capture("1. parsed", circuit));

    let (after_opt, mut prefix_properties, selected) = compile_prefix(
        &prefix,
        terminal,
        &config,
        config.profile_passes,
        &mut report.pass_diagnostics,
    )?;
    report.push(StageSnapshot::capture(
        "2. optimized",
        &restore_terminal_readout(after_opt, terminal, None),
    ));

    let final_circuit = selected.circuit;
    let final_label = if config.backend.is_some() {
        "3. routed+decomposed"
    } else {
        "3. decomposed"
    };
    report.push(StageSnapshot::capture(final_label, &final_circuit));
    report.initial_layout = selected
        .properties
        .get::<Vec<usize>>("initial_layout")
        .cloned();
    report.final_layout = selected
        .properties
        .get::<Vec<usize>>("final_layout")
        .cloned();
    report.two_qubit_block_stats = selected
        .properties
        .get::<block_synthesis::TwoQubitBlockStats>("two_qubit_block_stats")
        .cloned();
    if config.layered_matching_line {
        report.layered_matching_line = selected
            .properties
            .get::<(usize, usize)>("layered_matching_line")
            .copied();
        report.layered_matching_line_witness = prefix_properties
            .remove::<report::MatchingLineWitness>("layered_matching_line_witness")
            .map(|w| *w);
    }
    if config.partial_matching_native_depth_transfer {
        report.native_depth_transfer = selected
            .properties
            .get::<report::NativeDepthTransfer>("native_depth_transfer")
            .cloned();
    }
    if config.partial_matching_carried_beam {
        report.partial_matching_carried_beam = selected
            .properties
            .get::<report::CarriedBeamSearch>("partial_matching_carried_beam")
            .cloned();
    }
    if config.partial_matching_swap_cost {
        report.partial_matching_swap_cost = selected
            .properties
            .get::<report::SwapCostSearch>("partial_matching_swap_cost")
            .copied();
    }
    if config.partial_matching_adjoint_refinement {
        report.partial_matching_adjoint_refinement = selected
            .properties
            .get::<report::AdjointRefinement>("partial_matching_adjoint_refinement")
            .copied();
    }
    if config.partial_matching_sparse {
        report.partial_matching_adjoint_selected = selected
            .properties
            .get::<bool>("partial_matching_adjoint_selected")
            == Some(&true);
        report.partial_matching_sparse = selected
            .properties
            .get::<(usize, usize)>("partial_matching_sparse")
            .copied();
        report.partial_matching_sparse_witness = prefix_properties
            .remove::<report::SparseMatchingWitness>("partial_matching_sparse_witness")
            .map(|w| *w);
    }
    report.phase_tree_selected =
        selected.properties.get::<bool>("phase_tree_selected") == Some(&true);
    report.phase_tree_native_qft_selected = selected
        .properties
        .get::<bool>("phase_tree_native_qft_selected")
        == Some(&true);
    report.structured_walk_steps = selected
        .properties
        .get::<usize>("structured_walk_steps")
        .copied();
    report.structured_grover_iterations = selected
        .properties
        .get::<usize>("structured_grover_iterations")
        .copied();
    report.phase_tree_parity_twine_pairs = selected
        .properties
        .get::<usize>("phase_tree_parity_twine_pairs")
        .copied();
    report.phase_tree_line_cx = selected
        .properties
        .get::<usize>("phase_tree_line_cx")
        .copied();
    report.phase_tree_difference_depth_choice = selected
        .properties
        .get::<report::PhaseTreeDepthChoice>("phase_tree_difference_depth_choice")
        .copied();
    report.phase_tree_difference_cx = selected
        .properties
        .get::<usize>("phase_tree_difference_cx")
        .copied();
    if config.capture_phase_recovery {
        report.qft_route_witness = prefix_properties
            .remove::<report::SparseMatchingWitness>("qft_route_witness")
            .map(|witness| *witness);
        report.phase_recovery_output_qasm = prefix_properties
            .remove::<String>("phase_recovery_output_qasm")
            .map(|qasm| *qasm);
        report.phase_estimation_star_witness = prefix_properties
            .remove::<report::PhaseStarWitness>("phase_estimation_star_witness")
            .map(|witness| *witness);
    }
    report.phase_gadgets_recovered = prefix_properties
        .get::<usize>("phase_gadgets_recovered")
        .copied();
    report.phase_gadgets_recovered_z_core = prefix_properties
        .get::<usize>("phase_gadgets_recovered_z_core")
        .copied();
    report.phase_gadgets_recovered_x_core = prefix_properties
        .get::<usize>("phase_gadgets_recovered_x_core")
        .copied();
    report.post_block_fusion_stats = selected
        .properties
        .get::<local_cleanup::PostBlockFusionStats>("post_block_fusion_stats")
        .cloned();
    report.encoded_swap_stats = prefix_properties
        .get::<encoded_swaps::EncodedSwapStats>("encoded_swap_stats")
        .cloned();
    report.clifford_simplification_stats = selected
        .properties
        .get::<clifford_simplification::CliffordSimplificationStats>(
            "clifford_simplification_stats",
        )
        .or_else(|| {
            prefix_properties.get::<clifford_simplification::CliffordSimplificationStats>(
                "clifford_simplification_stats",
            )
        })
        .cloned();
    report.numerical_budget = numerical_policy::snapshot(&selected.properties);
    report.clifford_retention_stats = selected
        .properties
        .get::<report::CliffordRetentionStats>("clifford_retention_stats")
        .cloned();

    Ok((final_circuit, report))
}

#[cfg(test)]
mod routing_reuse_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::Backend;
    use crate::ir::{GateType, Operation};

    #[test]
    fn phase_tree_only_replaces_sabre_for_admissible_prepared_inputs() {
        let mut backend = Backend::new("line", 3);
        backend.set_coupling_map([(0, 1), (1, 0), (1, 2), (2, 1)]);
        let config = TranspilerConfig::builder()
            .backend(backend)
            .target_basis(["u", "cx"])
            .optimization_level(3)
            .phase_tree_routing(true)
            .build();
        let structured = crate::parser::parse_qasm(
            r#"OPENQASM 2.0; include "qelib1.inc"; qreg q[3];
            h q[0]; cu1(0.27) q[1],q[0]; h q[1];
            cu1(-0.33) q[2],q[0]; cu1(0.95) q[2],q[1]; h q[2];"#,
        )
        .unwrap();
        let mut manager = build_pass_manager_for(&config, Stage::LayoutAndRoute).unwrap();
        let (_, passes) = manager.try_run_profiled(&structured).unwrap();
        assert_eq!(passes.len(), 1);
        assert_eq!(passes[0].output.stage, "PhaseTreeAttempt");
        assert_eq!(
            manager.property_set.get::<Vec<usize>>("final_layout"),
            Some(&vec![0, 1, 2])
        );

        let fallback = crate::parser::parse_qasm(
            r#"OPENQASM 2.0; include "qelib1.inc"; qreg q[3]; h q[0]; cx q[0],q[2];"#,
        )
        .unwrap();
        let (_, passes) = manager.try_run_profiled(&fallback).unwrap();
        assert!(passes
            .iter()
            .any(|entry| entry.output.stage == "BeamSabrePass"));
    }

    #[test]
    fn test_transpile_default() {
        let mut c = Circuit::new(1, 0);
        c.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        let t = transpile(&c, None).expect("transpile failed");
        assert_eq!(t.operations.len(), 1);
    }

    #[test]
    fn test_builder_clamps_level() {
        let cfg = TranspilerConfig::builder().optimization_level(255).build();
        assert_eq!(cfg.optimization_level, 3);
    }

    #[test]
    fn test_transpile_no_state_leak_between_calls() {
        let mut c1 = Circuit::new(2, 0);
        c1.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let cfg1 = TranspilerConfig::builder()
            .optimization_level(2)
            .backend(Backend::linear(3))
            .build();
        let _ = transpile(&c1, Some(cfg1));

        let mut c2 = Circuit::new(1, 0);
        c2.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        let cfg2 = TranspilerConfig::default();
        let out2 = transpile(&c2, Some(cfg2)).expect("transpile failed");
        assert!(!out2.operations.is_empty());
    }

    #[test]
    fn test_kak_pass_uses_analytic_path_for_known_gates() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CRZ,
            qubits: vec![0, 1],
            params: vec![1.234],
        });
        c.add_op(Operation::Gate {
            name: GateType::CZ,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        let mut ps = property_set::PropertySet::new();
        let out = KakSynthesisPass.run(&c, &mut ps);
        for op in &out.operations {
            if let Operation::Gate { name, qubits, .. } = op {
                if qubits.len() == 2 {
                    assert!(matches!(name, GateType::CX));
                }
            }
        }
    }

    #[test]
    fn test_builder_threads_lookahead_strategy() {
        let cfg = TranspilerConfig::builder()
            .lookahead_strategy(routing::LookaheadStrategy::DynamicV2)
            .build();
        assert_eq!(
            cfg.lookahead_strategy,
            routing::LookaheadStrategy::DynamicV2
        );
        let cfg2 = TranspilerConfig::builder().build();
        assert_eq!(
            cfg2.lookahead_strategy,
            routing::LookaheadStrategy::default()
        );
    }

    #[test]
    fn test_kak_pass_persists_invocation_count_when_analytic_path_taken() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CRZ,
            qubits: vec![0, 1],
            params: vec![0.5],
        });
        let mut ps = property_set::PropertySet::new();
        let _ = KakSynthesisPass.run(&c, &mut ps);
        assert_eq!(ps.get::<usize>("kak_fallback_invocations"), Some(&0));
    }

    #[test]
    fn test_kak_pass_uses_analytic_path_for_ecr_and_iswap() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::ECR,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::ISwap,
            qubits: vec![0, 1],
            params: vec![],
        });
        let mut ps = property_set::PropertySet::new();
        let _ = KakSynthesisPass.run(&c, &mut ps);
        assert_eq!(ps.get::<usize>("kak_fallback_invocations"), Some(&0));
    }

    /// Report-producing variant returns a non-empty report with three
    /// stable-named stages.
    #[test]
    fn test_transpile_with_report_produces_report() {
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
        let cfg = TranspilerConfig::builder().optimization_level(1).build();
        let (out, report) = transpile_with_report(&c, Some(cfg)).expect("ok");
        assert_eq!(report.stages.len(), 3);
        assert_eq!(report.stages[0].stage, "1. parsed");
        assert_eq!(report.stages[1].stage, "2. optimized");
        assert_eq!(report.stages[2].stage, "3. decomposed");
        assert_eq!(report.stages[0].num_ops, 2);
        assert!(!out.operations.is_empty());
        assert_eq!(report.format_lines().len(), 4);
    }

    /// `transpile_with_report` must produce the
    /// same final circuit as `transpile`. This pins the contract that the
    /// pipeline is split, not run twice (which would yield different
    /// outputs whenever a pass uses non-determinism or a property-set key
    /// from an earlier pass).
    #[test]
    fn test_transpile_with_report_matches_transpile_output() {
        let mut c = Circuit::new(3, 0);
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
            name: GateType::CX,
            qubits: vec![1, 2],
            params: vec![],
        });
        let cfg = TranspilerConfig::builder()
            .optimization_level(2)
            .decompose_basis(true)
            .backend(Backend::linear(3))
            .build();
        let plain = transpile(&c, Some(cfg.clone())).expect("transpile");
        let (with_report, _) = transpile_with_report(&c, Some(cfg)).expect("transpile_with_report");
        assert_eq!(plain.num_qubits, with_report.num_qubits);
        assert_eq!(plain.operations.len(), with_report.operations.len());
        assert_eq!(plain.operations, with_report.operations);
    }
}
