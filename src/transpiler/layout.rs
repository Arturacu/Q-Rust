//! Iterative SABRE-based layout discovery.
//!
//! Leverages BeamSABRE-style routing with cheap greedy scoring to discover
//! candidate low-cost initial qubit placements via repeated forward/backward
//! passes. When the circuit's interaction graph is a subgraph of the hardware
//! topology, this often converges to a zero-SWAP layout.

use super::routing_lookahead::{block_tails, LookaheadScratch};
use super::swap_scoring::{Heuristic, SwapScores};
use crate::backend::Backend;
#[allow(unused_imports)]
use crate::ir::{Circuit, GateType, Operation};
use crate::transpiler::pass::Pass;
use crate::transpiler::property_set::PropertySet;
use crate::transpiler::routing::{
    build_gate_graph, drain_routable, reverse_gate_graph, Layout, RefinedLayoutCandidate, TwoQGate,
};
use std::collections::HashMap;
#[cfg(test)]
use std::collections::HashSet;

fn pred_counts(gates: &[TwoQGate]) -> Vec<usize> {
    let mut counts = vec![0usize; gates.len()];
    for g in gates {
        for &s in &g.successors {
            counts[s] += 1;
        }
    }
    counts
}

const SWAP_COST: f64 = 3.0;

pub(super) const FREDKIN_LAYOUT: &str = "shared_fredkin_placement";

/// Place disjoint target pairs consecutively around their shared control.
/// Only admit a complete, exactly encoded chain on the canonical bidirectional
/// line. Routing and native lowering still operate on the original gates.
pub(super) fn shared_fredkin_placement(circuit: &Circuit, backend: &Backend) -> Option<Vec<usize>> {
    use GateType::{Tdg, CX, H, T};

    const BLOCK: [(GateType, &[usize]); 17] = [
        (CX, &[2, 1]),
        (H, &[2]),
        (CX, &[1, 2]),
        (Tdg, &[2]),
        (CX, &[0, 2]),
        (T, &[2]),
        (CX, &[1, 2]),
        (Tdg, &[2]),
        (CX, &[0, 2]),
        (T, &[1]),
        (T, &[2]),
        (H, &[2]),
        (CX, &[0, 1]),
        (T, &[0]),
        (Tdg, &[1]),
        (CX, &[0, 1]),
        (CX, &[2, 1]),
    ];
    let n = circuit.num_qubits;
    if n < 3 || n.is_multiple_of(2) || backend.num_qubits != n {
        return None;
    }
    let (last, prefix) = circuit.operations.split_last()?;
    let start = prefix
        .iter()
        .position(|op| matches!(op, Operation::Gate { name: CX, .. }))?;
    let (control_h, preparation) = prefix.get(..start)?.split_last()?;
    let Operation::Gate {
        name: H,
        qubits,
        params,
    } = control_h
    else {
        return None;
    };
    let [control] = qubits.as_slice() else {
        return None;
    };
    if !params.is_empty() || control_h != last || *control >= n || !preparation.iter().all(|op| {
        matches!(op, Operation::Gate { name, qubits, .. } if qubits.len() == 1 && !matches!(name, GateType::Custom(_)))
    }) {
        return None;
    }
    let body = &prefix[start..];
    if body.len() != (n / 2).checked_mul(BLOCK.len())? {
        return None;
    }
    let mut initial = vec![usize::MAX; n];
    initial[*control] = 2;
    for (i, block) in body.chunks_exact(BLOCK.len()).enumerate() {
        let Operation::Gate { qubits, .. } = &block[0] else {
            return None;
        };
        let [b, a] = qubits.as_slice() else {
            return None;
        };
        if a == b || initial.get(*a) != Some(&usize::MAX) || initial.get(*b) != Some(&usize::MAX) {
            return None;
        }
        let logical = [*control, *a, *b];
        if !block
            .iter()
            .zip(BLOCK.iter())
            .all(|(gate, (expected, roles))| {
                matches!(gate, Operation::Gate { name, qubits, params }
                if name == expected && params.is_empty()
                    && qubits.iter().copied().eq(roles.iter().map(|&role| logical[role])))
            })
        {
            return None;
        }
        initial[*a] = if i == 0 { 0 } else { 2 * (i + 1) };
        initial[*b] = 2 * i + 1;
    }
    if backend.coupling_map.edge_count() != 2 * (n - 1)
        || !(0..n - 1)
            .all(|i| backend.has_directed_edge(i, i + 1) && backend.has_directed_edge(i + 1, i))
    {
        return None;
    }
    Some(initial)
}

/// One deterministic routing problem, scoped to a single layout-discovery call.
/// Forward and reversed graphs have separate caches: a placement alone is not
/// a key for both problems. No candidate requests or tie decisions are skipped.
struct GreedyRouteCache<'a> {
    gates: &'a [TwoQGate],
    preds: &'a [usize],
    backend: &'a Backend,
    dist: &'a [Vec<usize>],
    lookahead_size: usize,
    memoize: bool,
    block_tails: Vec<usize>,
    routes: HashMap<Vec<usize>, (f64, Layout)>,
    evaluations: usize,
    hits: usize,
}

impl<'a> GreedyRouteCache<'a> {
    fn new(
        gates: &'a [TwoQGate],
        preds: &'a [usize],
        backend: &'a Backend,
        dist: &'a [Vec<usize>],
        lookahead_size: usize,
        memoize: bool,
    ) -> Self {
        Self {
            gates,
            preds,
            backend,
            dist,
            lookahead_size,
            memoize,
            block_tails: Vec::new(),
            routes: HashMap::new(),
            evaluations: 0,
            hits: 0,
        }
    }

    fn route(&mut self, initial_layout: &Layout) -> (f64, Layout) {
        if self.memoize {
            if let Some(result) = self.routes.get(&initial_layout.logical_to_physical) {
                self.hits += 1;
                return result.clone();
            }
        }
        self.evaluations += 1;
        let result = greedy_sabre_cost(
            self.gates,
            self.preds,
            self.backend,
            self.dist,
            initial_layout,
            self.lookahead_size,
            &self.block_tails,
        );
        if self.memoize {
            self.routes
                .insert(initial_layout.logical_to_physical.clone(), result.clone());
        }
        result
    }
}

fn greedy_sabre_cost(
    gates: &[TwoQGate],
    preds: &[usize],
    backend: &Backend,
    dist: &[Vec<usize>],
    initial_layout: &Layout,
    lookahead_size: usize,
    block_tails: &[usize],
) -> (f64, Layout) {
    if gates.is_empty() {
        return (0.0, initial_layout.clone());
    }

    let mut layout = initial_layout.clone();
    let mut remaining = preds.to_vec();
    let mut front: Vec<usize> = (0..gates.len()).filter(|&i| remaining[i] == 0).collect();
    let mut cost = 0.0;
    let mut executed = 0usize;
    let total = gates.len();

    let max_swaps = total * dist.len() * 3;
    let mut swap_count = 0usize;
    let mut previous_swap = None;
    let mut lookahead = LookaheadScratch::new(gates.len());
    let mut swap_scores = SwapScores::new(backend);

    while executed < total {
        drain_routable(&mut front, &layout, gates, dist, |g, front| {
            for &s in &gates[g].successors {
                remaining[s] -= 1;
                if remaining[s] == 0 {
                    front.push(s);
                }
            }
            executed += 1;
        });

        if executed >= total {
            break;
        }

        let extended = lookahead.routing_layer(
            &front,
            gates,
            |gate| remaining[gate],
            lookahead_size,
            block_tails,
        );
        swap_scores.update(
            &layout,
            &front,
            extended,
            gates,
            dist,
            lookahead_size > 0,
            Heuristic::Placement,
        );
        let best_swap = swap_scores
            .iter()
            .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then_with(|| a.1.cmp(&b.1)))
            .map(|(_, s)| s);
        let Some(best_swap) = best_swap else {
            // A disconnected candidate placement is not a valid layout.
            // Let other trials compete; the checked router reports failure
            // if no complete placement is found.
            return (f64::INFINITY, layout);
        };

        if previous_swap == Some((best_swap, executed)) {
            // Reversing the last SWAP with no intervening gate restores its
            // entire routing state. The deterministic scorer will alternate
            // on this edge until the original budget fails on SWAP max + 1.
            // Refinement uses even a failed route's final layout.
            if (max_swaps - swap_count).is_multiple_of(2) {
                layout.swap_physical(best_swap.0, best_swap.1);
            }
            return (f64::INFINITY, layout);
        }
        previous_swap = Some((best_swap, executed));
        layout.swap_physical(best_swap.0, best_swap.1);
        cost += SWAP_COST;
        swap_count += 1;
        if swap_count > max_swaps {
            return (f64::INFINITY, layout);
        }
    }
    (cost, layout)
}

/// Seeded xorshift64 PRNG.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(if seed == 0 { 0xDEAD_BEEF } else { seed })
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

/// Layout discovery via iterative SABRE.
#[derive(Debug, Clone)]
pub struct SabreLayoutPass {
    pub backend: Backend,
    pub num_trials: usize,
    pub num_iterations: usize,
}

impl Pass for SabreLayoutPass {
    fn name(&self) -> &str {
        "SabreLayoutPass"
    }

    fn try_run(
        &self,
        circuit: &Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        self.prepare_layout(circuit, property_set)?;
        Ok(circuit.clone())
    }

    fn try_run_owned(
        &self,
        circuit: Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        self.prepare_layout(&circuit, property_set)?;
        Ok(circuit)
    }

    fn run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Circuit {
        match self.try_run(circuit, property_set) {
            Ok(output) => output,
            Err(error) => {
                property_set.remove::<Vec<usize>>("sabre_initial_layout");
                property_set.remove::<usize>("layout_route_evaluations");
                property_set.remove::<usize>("layout_route_cache_hits");
                property_set.remove::<usize>("layout_route_requests");
                property_set
                    .remove::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates");
                property_set.insert("sabre_layout_error", error.to_string());
                circuit.clone()
            }
        }
    }
}

impl SabreLayoutPass {
    fn prepare_layout(
        &self,
        circuit: &Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<()> {
        crate::transpiler::validate_circuit_structure(circuit)?;
        if self.num_trials == 0 || self.num_iterations == 0 {
            return Err(crate::error::QRustError::InvalidConfig(
                "SABRE layout requires at least one trial and iteration".into(),
            ));
        }
        if circuit.num_qubits > self.backend.num_qubits {
            return Err(crate::error::QRustError::InsufficientQubits {
                circuit: circuit.num_qubits,
                backend: self.backend.num_qubits,
            });
        }
        property_set.remove::<String>("sabre_layout_error");
        self.discover_with_cache(circuit, property_set, true);
        Ok(())
    }

    // The uncached mode also bypasses the identity shortcut so tests can check
    // the same placement against a full greedy evaluation.
    fn discover_with_cache(
        &self,
        circuit: &Circuit,
        property_set: &mut PropertySet,
        memoize: bool,
    ) {
        property_set.remove::<usize>("layout_route_evaluations");
        property_set.remove::<usize>("layout_route_cache_hits");
        property_set.remove::<usize>("layout_route_requests");
        property_set.remove::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates");
        let retain_candidates = property_set
            .get::<bool>("retain_routing_candidates")
            .copied()
            .unwrap_or(false);
        let mut refined_candidates = Vec::<RefinedLayoutCandidate>::new();
        let has_2q = circuit.operations.iter().any(|op| {
            if let Operation::Gate { qubits, .. } = op {
                qubits.len() >= 2
            } else {
                false
            }
        });
        if !has_2q {
            return;
        }

        assert!(self.num_trials >= 1, "num_trials must be >= 1");

        let num_logical = circuit.num_qubits;
        let num_physical = self.backend.num_qubits;
        let given = cfg!(feature = "shared-fredkin-placement")
            .then(|| property_set.get::<Vec<usize>>(FREDKIN_LAYOUT).cloned())
            .flatten();
        // As in the greedy cost model, use undirected edges and the first two
        // operands. Identity placement is optimal when all interactions are
        // already adjacent. A detected Fredkin chain supplies its own layout.
        if memoize
            && (given.is_some()
                || self.backend.is_fully_connected()
                || circuit.operations.iter().all(|op| match op {
                    Operation::Gate { qubits, .. } => match qubits.as_slice() {
                        [left, right, ..] => self.backend.is_adjacent(*left, *right),
                        _ => true,
                    },
                    _ => true,
                }))
        {
            property_set.insert(
                "sabre_initial_layout",
                given.unwrap_or_else(|| (0..num_logical).collect::<Vec<_>>()),
            );
            if retain_candidates {
                property_set.insert(
                    "sabre_refined_layout_candidates",
                    Vec::<RefinedLayoutCandidate>::new(),
                );
            }
            property_set.insert("layout_route_evaluations", 0usize);
            property_set.insert("layout_route_cache_hits", 0usize);
            property_set.insert("layout_route_requests", 0usize);
            return;
        }
        let connectivity = crate::transpiler::routing::undirected_backend(&self.backend);
        let dist = connectivity.shortest_path_matrix();
        let commute_diagonal = property_set
            .get::<bool>("routing_commute_diagonal")
            .copied()
            .unwrap_or(false);
        let (fwd_gates, _, _) = build_gate_graph(circuit, commute_diagonal);
        let fwd_preds = pred_counts(&fwd_gates);
        let rev_gates = reverse_gate_graph(&fwd_gates);
        let rev_preds = pred_counts(&rev_gates);

        let lookahead_size = property_set
            .get::<usize>("routing_lookahead_size")
            .copied()
            .unwrap_or(20);
        let mut forward_routes = GreedyRouteCache::new(
            &fwd_gates,
            &fwd_preds,
            &connectivity,
            &dist,
            lookahead_size,
            memoize,
        );
        let mut reverse_routes = GreedyRouteCache::new(
            &rev_gates,
            &rev_preds,
            &connectivity,
            &dist,
            lookahead_size,
            memoize,
        );
        if property_set.get::<super::RoutingBlockLookahead>("routing_block_lookahead")
            == Some(&super::RoutingBlockLookahead::Both)
        {
            // Layout sees the entire circuit, whereas the beam already routes
            // each barrier-delimited segment in isolation.
            let fences: Vec<_> = circuit
                .operations
                .iter()
                .enumerate()
                .filter_map(|(i, op)| op.is_barrier().then_some(i))
                .collect();
            forward_routes.block_tails = block_tails(&fwd_gates, &fwd_preds, &fences);
            reverse_routes.block_tails = block_tails(&rev_gates, &rev_preds, &fences);
        }
        let trivial = Layout::trivial(num_logical, num_physical);
        let (trivial_cost, _) = forward_routes.route(&trivial);
        let mut best_cost = trivial_cost;
        let mut best_layout = trivial.clone();

        for trial in 0..self.num_trials {
            // Zero is a proven lower bound on SWAP count. Searching another
            // placement cannot improve it (and used to waste hundreds of routes).
            if best_cost == 0.0 {
                break;
            }
            let mut layout = if trial == 0 {
                trivial.clone()
            } else {
                random_layout(num_logical, num_physical, trial as u64)
            };

            for _ in 0..self.num_iterations {
                let (_, fwd_final) = forward_routes.route(&layout);
                let (_, bwd_final) = reverse_routes.route(&fwd_final);
                let converged = layout.logical_to_physical == bwd_final.logical_to_physical;
                layout = bwd_final;
                if converged {
                    break;
                }
            }

            let (final_cost, _) = forward_routes.route(&layout);
            if retain_candidates
                && final_cost.is_finite()
                && !refined_candidates
                    .iter()
                    .any(|candidate| candidate.layout == layout.logical_to_physical)
            {
                refined_candidates.push(RefinedLayoutCandidate {
                    layout: layout.logical_to_physical.clone(),
                    swap_cost: final_cost,
                });
            }
            if final_cost < best_cost {
                best_cost = final_cost;
                best_layout = layout;
            }
        }

        let evaluations = forward_routes.evaluations + reverse_routes.evaluations;
        let hits = forward_routes.hits + reverse_routes.hits;
        property_set.insert("layout_route_evaluations", evaluations);
        property_set.insert("layout_route_cache_hits", hits);
        property_set.insert("layout_route_requests", evaluations + hits);
        if retain_candidates {
            property_set.insert("sabre_refined_layout_candidates", refined_candidates);
        }
        property_set.insert(
            "sabre_initial_layout",
            best_layout.logical_to_physical.clone(),
        );
    }
}

/// Fisher-Yates shuffle followed by truncation produces an injective mapping
/// into `[0, num_physical)`. The `expect` is appropriate here — a panic
/// indicates a Fisher-Yates correctness bug, not user error.
fn random_layout(num_logical: usize, num_physical: usize, seed: u64) -> Layout {
    let mut rng = Rng::new(seed.wrapping_mul(0x517C_C1B7_2722_0A95).wrapping_add(1));
    let mut positions: Vec<usize> = (0..num_physical).collect();
    rng.shuffle(&mut positions);
    let l2p: Vec<usize> = positions.into_iter().take(num_logical).collect();
    Layout::from_l2p(l2p, num_physical)
        .expect("random_layout: Fisher-Yates output must be injective")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fredkin_chain() -> Circuit {
        let mut qasm =
            "OPENQASM 2.0; include \"qelib1.inc\"; qreg q[5]; ry(0.3) q[4]; h q[2]; ".to_owned();
        for (a, b) in [(4, 0), (1, 3)] {
            qasm.push_str(&format!(
                "cx q[{b}],q[{a}]; h q[{b}]; cx q[{a}],q[{b}]; tdg q[{b}]; \
                 cx q[2],q[{b}]; t q[{b}]; cx q[{a}],q[{b}]; tdg q[{b}]; \
                 cx q[2],q[{b}]; t q[{a}]; t q[{b}]; h q[{b}]; cx q[2],q[{a}]; \
                 t q[2]; tdg q[{a}]; cx q[2],q[{a}]; cx q[{b}],q[{a}]; "
            ));
        }
        qasm.push_str("h q[2];");
        crate::parser::parse_qasm(&qasm).unwrap()
    }

    #[test]
    fn shared_fredkin_layout_requires_exact_recognition_and_line() {
        let source = fredkin_chain();
        let backend = Backend::linear(5);
        let placement = shared_fredkin_placement(&source, &backend).unwrap();
        assert_eq!(placement, [1, 4, 2, 3, 0]);
        assert!(shared_fredkin_placement(&source, &Backend::all_to_all(5)).is_none());
        let mut directed = Backend::new("one direction", 5);
        directed.set_coupling_map([(0, 1), (1, 2), (2, 3), (3, 4)]);
        assert!(shared_fredkin_placement(&source, &directed).is_none());

        let mut changed = source.clone();
        let Operation::Gate { name, .. } = &mut changed.operations[5] else {
            panic!("expected a T-dagger gate")
        };
        assert_eq!(*name, GateType::Tdg);
        *name = GateType::T;
        assert!(shared_fredkin_placement(&changed, &backend).is_none());
        let mut interrupted = source.clone();
        interrupted
            .operations
            .insert(3, interrupted.operations[0].clone());
        assert!(shared_fredkin_placement(&interrupted, &backend).is_none());

        if cfg!(feature = "shared-fredkin-placement") {
            let pass = SabreLayoutPass {
                backend,
                num_trials: 10,
                num_iterations: 3,
            };
            let mut properties = PropertySet::new();
            properties.insert(FREDKIN_LAYOUT, placement.clone());
            assert_eq!(pass.try_run(&source, &mut properties).unwrap(), source);
            assert_eq!(
                properties.get::<Vec<usize>>("sabre_initial_layout"),
                Some(&placement)
            );
            assert_eq!(
                properties.get::<usize>("layout_route_evaluations"),
                Some(&0)
            );
        }
    }

    fn interacting_circuit() -> Circuit {
        let mut circuit = Circuit::new(4, 0);
        for (a, b) in [(0, 3), (0, 1), (2, 3), (1, 2), (0, 2), (0, 3)] {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![a, b],
                params: vec![],
            });
        }
        circuit
    }

    #[test]
    fn retaining_refined_placements_preserves_exact_search_and_scoring_work() {
        let pass = SabreLayoutPass {
            backend: Backend::linear(4),
            num_trials: 8,
            num_iterations: 4,
        };
        let circuit = interacting_circuit();
        let mut ordinary = PropertySet::new();
        let mut retained = PropertySet::new();
        retained.insert("retain_routing_candidates", true);
        assert_eq!(
            pass.try_run(&circuit, &mut ordinary).unwrap(),
            pass.try_run(&circuit, &mut retained).unwrap()
        );
        assert_eq!(
            ordinary.get::<Vec<usize>>("sabre_initial_layout"),
            retained.get::<Vec<usize>>("sabre_initial_layout")
        );
        for key in [
            "layout_route_evaluations",
            "layout_route_cache_hits",
            "layout_route_requests",
        ] {
            assert_eq!(ordinary.get::<usize>(key), retained.get::<usize>(key));
        }
        assert!(ordinary
            .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
            .is_none());
        let candidates = retained
            .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
            .unwrap();
        assert!(!candidates.is_empty());
        assert!(candidates.len() <= pass.num_trials);
        let mut seen = HashSet::new();
        for candidate in candidates {
            assert!(candidate.swap_cost.is_finite());
            assert!(seen.insert(candidate.layout.clone()));
            assert!(Layout::from_l2p(candidate.layout.clone(), 4).is_ok());
        }
        retained.insert("retain_routing_candidates", false);
        pass.try_run(&circuit, &mut retained).unwrap();
        assert!(retained
            .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
            .is_none());
        retained.insert("retain_routing_candidates", true);
        pass.try_run(&circuit, &mut retained).unwrap();
        pass.try_run(&Circuit::new(4, 0), &mut retained).unwrap();
        assert!(retained
            .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
            .is_none());
    }

    #[test]
    fn cache_preserves_search_and_routing_for_varied_connectivity() {
        let circuit = interacting_circuit();
        let mut directed = Backend::new("directed line", 4);
        directed.set_coupling_map([(0, 1), (1, 2), (2, 3)]);
        let mut disconnected = Backend::new("disconnected", 4);
        disconnected.set_coupling_map([(0, 1), (1, 0), (2, 3), (3, 2)]);
        for backend in [
            Backend::linear(4),
            directed,
            Backend::linear(6),
            disconnected,
        ] {
            for lookahead in [0_usize, 20] {
                let pass = SabreLayoutPass {
                    backend: backend.clone(),
                    num_trials: 8,
                    num_iterations: 4,
                };
                let mut cached = PropertySet::new();
                let mut uncached = PropertySet::new();
                cached.insert("routing_lookahead_size", lookahead);
                uncached.insert("routing_lookahead_size", lookahead);
                pass.discover_with_cache(&circuit, &mut cached, true);
                pass.discover_with_cache(&circuit, &mut uncached, false);
                assert_eq!(
                    cached.get::<Vec<usize>>("sabre_initial_layout"),
                    uncached.get::<Vec<usize>>("sabre_initial_layout")
                );
                let evaluations = *cached.get::<usize>("layout_route_evaluations").unwrap();
                let hits = *cached.get::<usize>("layout_route_cache_hits").unwrap();
                let requests = *cached.get::<usize>("layout_route_requests").unwrap();
                assert!(hits > 0, "the initial forward route must be reused");
                assert_eq!(evaluations + hits, requests);
                assert_eq!(
                    Some(&requests),
                    uncached.get::<usize>("layout_route_evaluations")
                );
                assert_eq!(
                    Some(&requests),
                    uncached.get::<usize>("layout_route_requests")
                );
                assert_eq!(uncached.get::<usize>("layout_route_cache_hits"), Some(&0));

                // Identical candidate search must preserve downstream routing,
                // including the failure on a disconnected interaction graph.
                let router = crate::transpiler::routing::BeamSabrePass {
                    backend: backend.clone(),
                    beam_width: 2,
                    branch_factor: 2,
                    bidir_iterations: 2,
                    ..Default::default()
                };
                let left = router.try_run(&circuit, &mut cached);
                let right = router.try_run(&circuit, &mut uncached);
                match (left, right) {
                    (Ok(left), Ok(right)) => {
                        assert_eq!(left, right);
                        for key in ["initial_layout", "final_layout"] {
                            assert_eq!(
                                cached.get::<Vec<usize>>(key),
                                uncached.get::<Vec<usize>>(key)
                            );
                        }
                        assert_eq!(
                            cached.get::<usize>("swaps_inserted"),
                            uncached.get::<usize>("swaps_inserted")
                        );
                    }
                    (Err(left), Err(right)) => assert_eq!(left.to_string(), right.to_string()),
                    result => panic!("cache changed routing success: {result:?}"),
                }
            }
        }
    }

    #[test]
    fn forward_and_reverse_cache_preserve_exact_cost_and_final_placement() {
        let circuit = interacting_circuit();
        let backend = Backend::linear(4);
        let dist = backend.shortest_path_matrix();
        let (forward, _, _) = build_gate_graph(&circuit, false);
        let reverse = reverse_gate_graph(&forward);
        let forward_preds = pred_counts(&forward);
        let reverse_preds = pred_counts(&reverse);
        let mut forward_cache =
            GreedyRouteCache::new(&forward, &forward_preds, &backend, &dist, 20, true);
        let mut reverse_cache =
            GreedyRouteCache::new(&reverse, &reverse_preds, &backend, &dist, 20, true);
        let mut different_problems_observed = false;
        for seed in 0..12 {
            let initial = random_layout(4, 4, seed);
            let direct_forward =
                greedy_sabre_cost(&forward, &forward_preds, &backend, &dist, &initial, 20, &[]);
            let direct_reverse =
                greedy_sabre_cost(&reverse, &reverse_preds, &backend, &dist, &initial, 20, &[]);
            different_problems_observed |= direct_forward.0 != direct_reverse.0
                || direct_forward.1.logical_to_physical != direct_reverse.1.logical_to_physical;
            for (cache, expected) in [
                (&mut forward_cache, direct_forward),
                (&mut reverse_cache, direct_reverse),
            ] {
                for _ in 0..2 {
                    let actual = cache.route(&initial);
                    assert_eq!(actual.0.to_bits(), expected.0.to_bits());
                    assert_eq!(actual.1.logical_to_physical, expected.1.logical_to_physical);
                    assert_eq!(actual.1.physical_to_logical, expected.1.physical_to_logical);
                }
            }
        }
        assert!(different_problems_observed);
        for cache in [&forward_cache, &reverse_cache] {
            assert_eq!(cache.evaluations + cache.hits, 24);
            assert!(cache.hits >= 12);
            assert_eq!(cache.evaluations, cache.routes.len());
        }
    }

    #[test]
    fn caching_a_failed_placement_preserves_infinite_cost() {
        let circuit = interacting_circuit();
        let backend = Backend::new("isolated", 4);
        let dist = backend.shortest_path_matrix();
        let (gates, _, _) = build_gate_graph(&circuit, false);
        let preds = pred_counts(&gates);
        let initial = Layout::trivial(4, 4);
        let mut cache = GreedyRouteCache::new(&gates, &preds, &backend, &dist, 20, true);
        let expected = greedy_sabre_cost(&gates, &preds, &backend, &dist, &initial, 20, &[]);
        assert_eq!(expected.0, f64::INFINITY);
        for _ in 0..2 {
            let actual = cache.route(&initial);
            assert_eq!(actual.0.to_bits(), expected.0.to_bits());
            assert_eq!(actual.1.logical_to_physical, expected.1.logical_to_physical);
            assert_eq!(actual.1.physical_to_logical, expected.1.physical_to_logical);
        }
        assert_eq!(cache.evaluations, 1);
        assert_eq!(cache.hits, 1);
    }

    #[test]
    fn greedy_stall_preserves_terminal_layout_for_both_budget_parities() {
        let mut circuit = Circuit::new(2, 0);
        circuit.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let (gates, preds, _) = build_gate_graph(&circuit, false);
        for width in [3, 4] {
            let mut backend = Backend::new("one edge", width);
            backend.set_coupling_map([(0, 1), (1, 0)]);
            let dist = backend.shortest_path_matrix();
            let initial = Layout::from_l2p(vec![0, 2], width).unwrap();
            // Qubit 2 is isolated, and the only available action moves the
            // first logical qubit back and forth. Replay the old stop rule.
            let mut expected = initial.clone();
            for _ in 0..=gates.len() * width * 3 {
                expected.swap_physical(0, 1);
            }
            for lookahead in [0, 20] {
                let (cost, actual) =
                    greedy_sabre_cost(&gates, &preds, &backend, &dist, &initial, lookahead, &[]);
                assert_eq!(cost, f64::INFINITY);
                assert_eq!(actual.logical_to_physical, expected.logical_to_physical);
                assert_eq!(actual.physical_to_logical, expected.physical_to_logical);
            }
        }
    }

    #[test]
    fn greedy_can_undo_a_swap_after_executing_a_gate() {
        let mut circuit = Circuit::new(3, 0);
        for (a, b) in [(0, 2), (0, 2), (1, 2)] {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![a, b],
                params: vec![],
            });
        }
        let backend = Backend::linear(3);
        let dist = backend.shortest_path_matrix();
        let (gates, preds, _) = build_gate_graph(&circuit, false);
        let initial = Layout::trivial(3, 3);
        // The first two identical gates give either possible SWAP the same
        // front and lookahead score. The tie goes to (0, 1); after executing
        // both gates, the last interaction is routed by undoing that SWAP.
        let (cost, actual) = greedy_sabre_cost(&gates, &preds, &backend, &dist, &initial, 0, &[]);
        assert_eq!(cost, 2.0 * SWAP_COST);
        assert_eq!(actual.logical_to_physical, initial.logical_to_physical);
        assert_eq!(actual.physical_to_logical, initial.physical_to_logical);
    }

    #[test]
    fn route_cache_is_not_reused_between_pass_invocations() {
        let pass = SabreLayoutPass {
            backend: Backend::linear(4),
            num_trials: 8,
            num_iterations: 4,
        };
        let circuit = interacting_circuit();
        let mut properties = PropertySet::new();
        pass.try_run(&circuit, &mut properties).unwrap();
        let first_evaluations = *properties.get::<usize>("layout_route_evaluations").unwrap();
        let first_hits = *properties.get::<usize>("layout_route_cache_hits").unwrap();
        pass.try_run(&circuit, &mut properties).unwrap();
        assert_eq!(
            properties.get::<usize>("layout_route_evaluations"),
            Some(&first_evaluations)
        );
        assert_eq!(
            properties.get::<usize>("layout_route_cache_hits"),
            Some(&first_hits)
        );

        let mut changed = circuit.clone();
        changed.operations.reverse();
        let mut fresh = PropertySet::new();
        pass.try_run(&changed, &mut properties).unwrap();
        pass.try_run(&changed, &mut fresh).unwrap();
        assert_eq!(
            properties.get::<Vec<usize>>("sabre_initial_layout"),
            fresh.get::<Vec<usize>>("sabre_initial_layout")
        );
        for key in [
            "layout_route_evaluations",
            "layout_route_cache_hits",
            "layout_route_requests",
        ] {
            assert_eq!(properties.get::<usize>(key), fresh.get::<usize>(key));
        }
        pass.try_run(&Circuit::new(4, 0), &mut properties).unwrap();
        assert!(properties
            .get::<usize>("layout_route_evaluations")
            .is_none());
        assert!(properties.get::<usize>("layout_route_cache_hits").is_none());
        assert!(properties.get::<usize>("layout_route_requests").is_none());
    }

    #[test]
    fn direct_layout_run_validates_local_operands_and_search_dimensions() {
        let mut circuit = Circuit::new(2, 0);
        circuit.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        circuit.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![99],
            params: vec![0.2, 0.3, 0.4],
        });
        for pass in [
            SabreLayoutPass {
                backend: Backend::linear(2),
                num_trials: 1,
                num_iterations: 1,
            },
            SabreLayoutPass {
                backend: Backend::linear(2),
                num_trials: 0,
                num_iterations: 1,
            },
            SabreLayoutPass {
                backend: Backend::linear(2),
                num_trials: 1,
                num_iterations: 0,
            },
            SabreLayoutPass {
                backend: Backend::linear(1),
                num_trials: 1,
                num_iterations: 1,
            },
        ] {
            let mut properties = PropertySet::new();
            let output = pass.run(&circuit, &mut properties);
            assert_eq!(output.operations, circuit.operations);
            assert!(properties.get::<String>("sabre_layout_error").is_some());
            assert!(pass.try_run(&circuit, &mut properties).is_err());
        }
        circuit.operations.pop();
        for (trials, iterations, width) in [(0, 1, 2), (1, 0, 2), (1, 1, 1)] {
            let pass = SabreLayoutPass {
                backend: Backend::linear(width),
                num_trials: trials,
                num_iterations: iterations,
            };
            let mut properties = PropertySet::new();
            assert_eq!(
                pass.run(&circuit, &mut properties).operations,
                circuit.operations
            );
            assert!(properties.get::<String>("sabre_layout_error").is_some());
        }
    }

    #[test]
    fn identity_placement_matches_greedy_on_local_interactions() {
        let mut circuit = Circuit::new(8, 0);
        for q in 0..7 {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![q, q + 1],
                params: vec![],
            });
        }
        circuit.add_op(Operation::Barrier { qubits: vec![3, 4] });
        circuit.add_op(Operation::Gate {
            name: GateType::CZ,
            qubits: vec![5, 4],
            params: vec![],
        });
        let mut directed = Backend::new("one-way line with idle qubits", 10);
        directed.set_coupling_map((1..10).map(|q| (q, q - 1)));
        let mut complete = Backend::new("complete", 8);
        complete.set_coupling_map((0..8).flat_map(|q| (0..q).map(move |p| (q, p))));
        for backend in [Backend::linear(8), directed, complete] {
            let pass = SabreLayoutPass {
                backend,
                num_trials: 50,
                num_iterations: 5,
            };
            for commute in [false, true] {
                let mut fast = PropertySet::new();
                let mut greedy = PropertySet::new();
                for properties in [&mut fast, &mut greedy] {
                    properties.insert("retain_routing_candidates", true);
                    properties.insert("routing_commute_diagonal", commute);
                }
                assert_eq!(pass.try_run(&circuit, &mut fast).unwrap(), circuit);
                pass.discover_with_cache(&circuit, &mut greedy, false);
                assert_eq!(fast.get::<usize>("layout_route_evaluations"), Some(&0));
                assert_eq!(greedy.get::<usize>("layout_route_evaluations"), Some(&1));
                assert_eq!(
                    fast.get::<Vec<usize>>("sabre_initial_layout"),
                    greedy.get::<Vec<usize>>("sabre_initial_layout")
                );
                assert!(fast
                    .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
                    .unwrap()
                    .is_empty());
            }
        }
    }

    #[test]
    fn test_random_layout_valid() {
        let layout = random_layout(5, 8, 42);
        let mut seen = HashSet::new();
        for i in 0..5 {
            let p = layout.l2p(i);
            assert!(p < 8);
            assert!(seen.insert(p));
            assert_eq!(layout.physical_to_logical[p], i);
        }
    }

    #[test]
    fn test_random_layout_validates_across_sizes() {
        for (l, p, seed) in [(1, 4, 1), (4, 4, 7), (3, 16, 99), (8, 12, 2024)] {
            let layout = random_layout(l, p, seed);
            assert_eq!(layout.logical_to_physical.len(), l);
            assert_eq!(layout.physical_to_logical.len(), p);
        }
    }

    #[test]
    fn test_layout_pass_improves_chain() {
        let mut c = Circuit::new(5, 0);
        for i in (1..5).rev() {
            c.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![i, i - 1],
                params: vec![],
            });
        }
        let backend = Backend::linear(5);
        let pass = SabreLayoutPass {
            backend: backend.clone(),
            num_trials: 20,
            num_iterations: 5,
        };
        let mut ps = PropertySet::new();
        let _ = pass.run(&c, &mut ps);
        let discovered: &Vec<usize> = ps.get("sabre_initial_layout").unwrap();
        let layout = Layout::from_l2p(discovered.clone(), backend.num_qubits)
            .expect("SabreLayoutPass output must be a valid layout");
        let dist = backend.shortest_path_matrix();
        for i in (1..5).rev() {
            let p0 = layout.l2p(i);
            let p1 = layout.l2p(i - 1);
            assert_eq!(dist[p0][p1], 1);
        }
    }

    #[test]
    fn test_layout_no_2q_gates() {
        let mut c = Circuit::new(3, 0);
        c.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        let mut ps = PropertySet::new();
        let pass = SabreLayoutPass {
            backend: Backend::linear(3),
            num_trials: 10,
            num_iterations: 2,
        };
        let _ = pass.run(&c, &mut ps);
        assert!(ps.get::<Vec<usize>>("sabre_initial_layout").is_none());
    }

    #[test]
    fn test_layout_already_optimal() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let mut ps = PropertySet::new();
        let pass = SabreLayoutPass {
            backend: Backend::linear(2),
            num_trials: 5,
            num_iterations: 2,
        };
        let _ = pass.run(&c, &mut ps);
        let layout = ps.get::<Vec<usize>>("sabre_initial_layout").unwrap();
        let dist = Backend::linear(2).shortest_path_matrix();
        assert_eq!(dist[layout[0]][layout[1]], 1);
    }
}
