//! BeamSABRE: hardware-aware routing with beam search.
//!
//! ## Lookahead heuristic
//!
//! Routing uses a SABRE-style lookahead score (Li et al. 2019, ASPLOS).
//! Two strategies are supported via [`LookaheadStrategy`]:
//!
//! - [`LookaheadStrategy::Static`]`(w)` — classical SABRE: the extended-layer
//!   contribution is weighted by a constant `w` (paper default: 0.5).
//! - [`LookaheadStrategy::DynamicV2`] — SABRE-v2 (Li et al. 2023, arXiv:2210.12922):
//!   the score is `max(score_F, score_E · |F| / |E|)`. Note: our
//!   implementation operates on delta costs (post-swap minus pre-swap)
//!   rather than absolute scores per the paper's Eq. 5.
//!
//! Default is `Static(0.5)` for backward compatibility with existing tests.

use super::routing_counts::DependencyCounts;
use super::routing_lookahead::{block_tails, LookaheadScratch};
use super::swap_scoring::{Heuristic, SwapScores};
use crate::backend::Backend;
use crate::error::{QRustError, Result};
use crate::ir::{Circuit, GateType, Operation};
use crate::transpiler::pass::Pass;
use crate::transpiler::property_set::PropertySet;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

/// Default weight for the extended-layer (lookahead) contribution to the
/// SABRE relative-score heuristic. Per Li et al. 2019, ASPLOS, §III.B.
pub const DEFAULT_LOOKAHEAD_WEIGHT: f64 = 0.5;

/// Routing SWAPs use undirected connectivity; native CX direction is repaired
/// separately, after all entangling-gate lowering has completed.
pub(crate) fn undirected_backend(backend: &Backend) -> Backend {
    let mut graph = backend.clone();
    let edges: Vec<_> = (0..backend.num_qubits)
        .flat_map(|a| {
            (0..backend.num_qubits)
                .filter_map(move |b| (a != b && backend.is_adjacent(a, b)).then_some((a, b)))
        })
        .collect();
    graph.set_coupling_map(edges);
    graph
}

/// Strategy for combining front-layer and extended-layer scores during
/// the SABRE swap-selection heuristic.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LookaheadStrategy {
    /// Classical SABRE: `score = score_F + w · score_E` (delta form).
    Static { weight: f64 },
    /// SABRE-v2 (delta form): `score = max(score_F, score_E · |F| / |E|)`.
    DynamicV2,
}

impl Default for LookaheadStrategy {
    fn default() -> Self {
        Self::Static {
            weight: DEFAULT_LOOKAHEAD_WEIGHT,
        }
    }
}

// ─── Layout ────────────────────────────────────────────────────────────────

#[derive(Clone, Debug)]
pub struct Layout {
    pub logical_to_physical: Vec<usize>,
    pub physical_to_logical: Vec<usize>,
}

impl Layout {
    pub fn trivial(num_logical: usize, num_physical: usize) -> Self {
        let mut l2p = vec![0usize; num_logical];
        let mut p2l = vec![usize::MAX; num_physical];
        for i in 0..num_logical {
            l2p[i] = i;
            p2l[i] = i;
        }
        Layout {
            logical_to_physical: l2p,
            physical_to_logical: p2l,
        }
    }

    /// Constructs a layout from a logical→physical mapping, validating that
    /// the mapping is injective and that all physical indices are in range.
    ///
    /// Returns [`QRustError::InvalidConfig`] if:
    /// - any `l2p[i] >= num_physical`, or
    /// - the same physical qubit appears twice (non-injective mapping).
    pub fn from_l2p(l2p: Vec<usize>, num_physical: usize) -> Result<Self> {
        let mut p2l = vec![usize::MAX; num_physical];
        for (l, &p) in l2p.iter().enumerate() {
            if p >= num_physical {
                return Err(QRustError::InvalidConfig(format!(
                    "Layout::from_l2p: logical {l} maps to physical {p} \
                     but only {num_physical} physical qubits exist"
                )));
            }
            if p2l[p] != usize::MAX {
                return Err(QRustError::InvalidConfig(format!(
                    "Layout::from_l2p: physical qubit {p} mapped twice \
                     (by logical {} and {l})",
                    p2l[p]
                )));
            }
            p2l[p] = l;
        }
        Ok(Layout {
            logical_to_physical: l2p,
            physical_to_logical: p2l,
        })
    }

    pub fn swap_physical(&mut self, p1: usize, p2: usize) {
        let l1 = self.physical_to_logical[p1];
        let l2 = self.physical_to_logical[p2];
        if l1 != usize::MAX {
            self.logical_to_physical[l1] = p2;
        }
        if l2 != usize::MAX {
            self.logical_to_physical[l2] = p1;
        }
        self.physical_to_logical[p1] = l2;
        self.physical_to_logical[p2] = l1;
    }

    #[inline]
    pub fn l2p(&self, logical: usize) -> usize {
        self.logical_to_physical[logical]
    }
}

// ─── Gate dependency tracking ──────────────────────────────────────────────

#[derive(Clone, Debug)]
pub(crate) struct TwoQGate {
    pub(super) circuit_index: usize,
    pub(crate) logical_qubits: [usize; 2],
    pub(crate) successors: Vec<usize>,
}

/// A refined placement already visited by layout discovery. The score is a
/// greedy estimate, not a lower bound on the eventual beam route.
#[derive(Clone, Debug)]
pub(crate) struct RefinedLayoutCandidate {
    pub layout: Vec<usize>,
    pub swap_cost: f64,
}

/// A complete, independently lowerable alternative to the unchanged incumbent
/// route. Output-permutation composition and target lowering have not run yet.
/// The caller must compare validated, lowered outputs before accepting one.
#[derive(Clone, Debug)]
pub(crate) struct RoutingOutputCandidate {
    pub circuit: Circuit,
    pub initial_layout: Vec<usize>,
    pub final_layout: Vec<usize>,
    pub swaps_inserted: usize,
    pub origin: &'static str,
}

/// Exact, syntactic diagonal classification. In particular, a nearly-zero U
/// angle is never rounded into this class.
fn is_diagonal(name: &GateType, params: &[f64]) -> bool {
    matches!(
        name,
        GateType::ID
            | GateType::Z
            | GateType::S
            | GateType::Sdg
            | GateType::T
            | GateType::Tdg
            | GateType::RZ
            | GateType::CZ
            | GateType::CU1
            | GateType::CRZ
            | GateType::RZZ
    ) || matches!(name, GateType::U) && params.first() == Some(&0.0)
}

/// Bound each commuting epoch so a long pair of diagonal layers separated by
/// a local fence cannot create a quadratic-size dependency graph. The added
/// ordering is conservative: it reduces search freedom, never changes semantics.
const MAX_DIAGONAL_EPOCH: usize = 64;

/// A diagonal epoch can contain mutually commuting interactions sharing a
/// wire. Every interaction after a non-diagonal local gate depends on *all*
/// interactions before that gate, not merely the last interaction in the
/// original list. This also makes reconstruction's per-wire local-gate cursor
/// safe: it cannot flush a non-diagonal local gate past an unfinished epoch.
pub(crate) fn build_gate_graph(
    circuit: &Circuit,
    commute_diagonal: bool,
) -> (Vec<TwoQGate>, Vec<usize>, Vec<Vec<(usize, Operation)>>) {
    let mut two_q: Vec<TwoQGate> = Vec::new();
    let mut single_q: Vec<Vec<(usize, Operation)>> = vec![vec![]; circuit.num_qubits];
    let mut diagonal_epoch: Vec<Vec<usize>> = vec![vec![]; circuit.num_qubits];
    let mut fence: Vec<Vec<usize>> = vec![vec![]; circuit.num_qubits];

    for (i, op) in circuit.operations.iter().enumerate() {
        match op {
            Operation::Gate {
                name,
                qubits,
                params,
            } if qubits.len() >= 2 => {
                let idx = two_q.len();
                let diagonal = commute_diagonal && is_diagonal(name, params);
                let mut predecessors = Vec::new();
                for &q in &qubits[..2] {
                    if diagonal {
                        if diagonal_epoch[q].len() == MAX_DIAGONAL_EPOCH {
                            fence[q] = std::mem::take(&mut diagonal_epoch[q]);
                        }
                        predecessors.extend(fence[q].iter().copied());
                        diagonal_epoch[q].push(idx);
                    } else {
                        predecessors.extend(fence[q].iter().copied());
                        predecessors.extend(diagonal_epoch[q].iter().copied());
                        diagonal_epoch[q].clear();
                        fence[q] = vec![idx];
                    }
                }
                predecessors.sort_unstable();
                predecessors.dedup();
                two_q.push(TwoQGate {
                    circuit_index: i,
                    logical_qubits: [qubits[0], qubits[1]],
                    successors: Vec::new(),
                });
                for prev in predecessors {
                    two_q[prev].successors.push(idx);
                }
            }
            Operation::Gate {
                name,
                qubits,
                params,
            } if qubits.len() == 1 => {
                let q = qubits[0];
                single_q[q].push((i, op.clone()));
                if commute_diagonal && !is_diagonal(name, params) && !diagonal_epoch[q].is_empty() {
                    fence[q] = std::mem::take(&mut diagonal_epoch[q]);
                }
            }
            _ => {
                // The router handles barriers by separate segments. The layout
                // cost model sees the whole circuit, so fence each wire here.
                // This does not add cross-wire barrier edges to the layout cost
                // approximation; actual routing segment boundaries enforce the
                // global barrier. The public router rejects unsupported semantics.
                for q in 0..circuit.num_qubits {
                    if !diagonal_epoch[q].is_empty() {
                        fence[q] = std::mem::take(&mut diagonal_epoch[q]);
                    }
                }
            }
        }
    }

    let mut preds = vec![0usize; two_q.len()];
    for g in &two_q {
        for &s in &g.successors {
            preds[s] += 1;
        }
    }
    (two_q, preds, single_q)
}

/// Reverse the actual partial order, including one-qubit fences. Rebuilding a
/// strict per-wire order would silently discard the commutation treatment.
pub(crate) fn reverse_gate_graph(gates: &[TwoQGate]) -> Vec<TwoQGate> {
    let n = gates.len();
    let mut reversed: Vec<_> = gates
        .iter()
        .rev()
        .map(|g| TwoQGate {
            circuit_index: g.circuit_index,
            logical_qubits: g.logical_qubits,
            successors: Vec::new(),
        })
        .collect();
    for (i, gate) in gates.iter().enumerate() {
        for &successor in &gate.successors {
            reversed[n - 1 - successor].successors.push(n - 1 - i);
        }
    }
    for gate in &mut reversed {
        gate.successors.sort_unstable();
    }
    reversed
}

// ─── Routing action & beam ─────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
enum RoutingAction {
    ExecuteGate(usize),
    InsertSwap(usize, usize),
}

#[derive(Clone)]
struct Route {
    layout: Layout,
    cumulative_cost: f64,
    actions: Vec<RoutingAction>,
}

#[derive(Clone, Copy)]
enum SearchOutput {
    Layout,
    Circuit { retain_ties: bool },
}

/// Children share their prefixes by keeping the index of their last action.
/// Reverse sweeps only refine placement and can omit the log entirely.
struct ActionHistory(Option<Vec<(Option<usize>, RoutingAction)>>);

impl ActionHistory {
    fn record(&mut self, tail: &mut Option<usize>, action: RoutingAction) {
        if let Some(entries) = &mut self.0 {
            let index = entries.len();
            entries.push((*tail, action));
            *tail = Some(index);
        }
    }

    fn route(&self, beam: &Beam) -> Route {
        let mut actions = Vec::new();
        if let Some(entries) = &self.0 {
            let mut cursor = beam.tail;
            while let Some(index) = cursor {
                let (previous, action) = entries[index];
                actions.push(action);
                cursor = previous;
            }
            actions.reverse();
        }
        Route {
            layout: beam.layout.clone(),
            cumulative_cost: beam.cumulative_cost,
            actions,
        }
    }
}

#[derive(Clone)]
struct Beam {
    layout: Layout,
    tail: Option<usize>,
    remaining_deps: DependencyCounts,
    front_layer: Vec<usize>,
    cumulative_cost: f64,
    executed_count: usize,
    total_gates: usize,
    complete: bool,
    stuck_swaps: usize,
}

impl Beam {
    fn new(layout: Layout, preds: &[usize], n_gates: usize) -> Self {
        let front: Vec<usize> = (0..n_gates).filter(|&i| preds[i] == 0).collect();
        Beam {
            layout,
            tail: None,
            remaining_deps: DependencyCounts::new(preds),
            front_layer: front,
            cumulative_cost: 0.0,
            executed_count: 0,
            total_gates: n_gates,
            complete: n_gates == 0,
            stuck_swaps: 0,
        }
    }

    fn apply_swap(&mut self, p1: usize, p2: usize, history: &mut ActionHistory) {
        self.layout.swap_physical(p1, p2);
        history.record(&mut self.tail, RoutingAction::InsertSwap(p1, p2));
        self.cumulative_cost += SWAP_COST;
        self.stuck_swaps += 1;
    }
}

const SWAP_COST: f64 = 3.0;

#[inline]
fn cmp_f64(a: f64, b: f64) -> Ordering {
    a.partial_cmp(&b).unwrap_or(Ordering::Equal)
}

type ScoredSwap = (f64, (usize, usize));

fn best_swap_prefix(scored: &mut [ScoredSwap], limit: usize) -> &[ScoredSwap] {
    let keep = limit.min(scored.len());
    let compare = |a: &ScoredSwap, b: &ScoredSwap| cmp_f64(a.0, b.0).then_with(|| a.1.cmp(&b.1));
    if keep == scored.len() || scored.iter().any(|entry| entry.0.is_nan()) {
        // Preserve the previous sort for caller-supplied unordered scores.
        scored.sort_by(compare);
    } else {
        // There is one score per edge. The edge tie-break uniquely orders
        // every scored SWAP, so sorting only the selected prefix is exact.
        let (prefix, _, _) = scored.select_nth_unstable_by(keep, compare);
        prefix.sort_unstable_by(compare);
    }
    &scored[..keep]
}

#[allow(clippy::too_many_arguments)]
fn beam_sabre_forward(
    gates: &[TwoQGate],
    preds: &[usize],
    backend: &Backend,
    dist: &[Vec<usize>],
    initial_layout: &Layout,
    beam_width: usize,
    branch_factor: usize,
    strategy: LookaheadStrategy,
    lookahead_size: usize,
    rank_progress: bool,
    block_tails: &[usize],
    output: SearchOutput,
) -> Result<Vec<Route>> {
    let mut history = ActionHistory(match output {
        SearchOutput::Layout => None,
        SearchOutput::Circuit { .. } => Some(Vec::new()),
    });
    let mut beams = vec![Beam::new(initial_layout.clone(), preds, gates.len())];
    let mut lookahead = LookaheadScratch::new(gates.len());
    let mut swap_scores = SwapScores::new(backend);
    let mut scored = Vec::new();
    let mut new_beams = Vec::new();

    loop {
        for beam in &mut beams {
            if beam.complete {
                continue;
            }
            execute_routable(beam, gates, dist, &mut history);
        }
        if beams.iter().all(|b| b.complete) {
            break;
        }

        let pre_prune_witness = beams.iter().find_map(|b| b.front_layer.first()).map(|&g| {
            let [from, to] = gates[g].logical_qubits;
            (from, to)
        });
        for mut beam in beams.drain(..) {
            if beam.complete {
                new_beams.push(beam);
                continue;
            }
            // Every child has the same stuck count, regardless of its SWAP.
            if beam.stuck_swaps + 1 >= 3 * backend.num_qubits {
                continue;
            }
            let extended = lookahead.routing_layer(
                &beam.front_layer,
                gates,
                |gate| beam.remaining_deps.get(gate),
                lookahead_size,
                block_tails,
            );
            swap_scores.update(
                &beam.layout,
                &beam.front_layer,
                extended,
                gates,
                dist,
                lookahead_size > 0,
                Heuristic::Routing(strategy),
            );
            scored.clear();
            scored.extend(
                swap_scores
                    .iter()
                    .map(|(delta, swap)| (beam.cumulative_cost + SWAP_COST + delta, swap)),
            );
            let ranked = best_swap_prefix(&mut scored, branch_factor);
            if ranked.is_empty() {
                // Beam is stuck (no path in disconnected topology). Drop it.
                continue;
            }
            let best_delta = ranked[0].0 - beam.cumulative_cost - SWAP_COST;
            let effective_branch = if best_delta >= 0.0 { 1 } else { ranked.len() };
            if let Some((&(_, last), siblings)) = ranked[..effective_branch].split_last() {
                for &(_, swap) in siblings {
                    let mut child = beam.clone();
                    child.apply_swap(swap.0, swap.1, &mut history);
                    new_beams.push(child);
                }
                // Give the last child ownership without changing tie order.
                beam.apply_swap(last.0, last.1, &mut history);
                new_beams.push(beam);
            }
        }
        if rank_progress {
            for child in &mut new_beams {
                execute_routable(child, gates, dist, &mut history);
            }
            let distance = |beam: &Beam| -> usize {
                beam.front_layer
                    .iter()
                    .map(|&g| {
                        let [a, b] = gates[g].logical_qubits;
                        dist[beam.layout.l2p(a)][beam.layout.l2p(b)]
                    })
                    .fold(0usize, usize::saturating_add)
            };
            new_beams.sort_by(|a, b| {
                cmp_f64(a.cumulative_cost, b.cumulative_cost)
                    .then_with(|| b.executed_count.cmp(&a.executed_count))
                    .then_with(|| distance(a).cmp(&distance(b)))
                    .then_with(|| {
                        a.layout
                            .logical_to_physical
                            .cmp(&b.layout.logical_to_physical)
                    })
            });
            deduplicate_beams(&mut new_beams);
            // Every unfinished child has exhausted its free gates. It needs
            // another SWAP, so cannot improve this completed child's cost.
            if let Some(completed) = new_beams.iter().find(|b| b.complete) {
                if matches!(output, SearchOutput::Circuit { retain_ties: true }) {
                    let cost = completed.cumulative_cost;
                    return Ok(new_beams
                        .iter()
                        .filter(|b| b.complete && b.cumulative_cost == cost)
                        .map(|b| history.route(b))
                        .collect());
                }
                return Ok(vec![history.route(completed)]);
            }
        } else {
            new_beams.sort_by(|a, b| cmp_f64(a.cumulative_cost, b.cumulative_cost));
        }

        new_beams.truncate(beam_width);
        std::mem::swap(&mut beams, &mut new_beams);
        if beams.is_empty() {
            let (from, to) = pre_prune_witness.unwrap_or((0, 0));
            return Err(QRustError::DisconnectedTopology { from, to });
        }
    }
    Ok(beams.iter().map(|beam| history.route(beam)).collect())
}

// Unexecuted gates are closed under taking successors. Their minimal elements
// are exactly the ready frontier, which therefore determines all remaining
// dependency counts on this fixed graph. Keep frontier order as part of the
// key because gate execution and floating-point scoring depend on that order.
fn deduplicate_beams(beams: &mut Vec<Beam>) {
    let mut by_layout: HashMap<&[usize], Vec<usize>> = HashMap::new();
    let keep: Vec<bool> = beams
        .iter()
        .enumerate()
        .map(|(index, beam)| {
            let prior = by_layout
                .entry(&beam.layout.logical_to_physical)
                .or_default();
            let duplicate = prior.iter().any(|&other| {
                if beams[other].front_layer != beam.front_layer {
                    return false;
                }
                debug_assert!(beams[other].remaining_deps == beam.remaining_deps);
                true
            });
            if !duplicate {
                prior.push(index);
            }
            !duplicate
        })
        .collect();
    let mut keep = keep.into_iter();
    beams.retain(|_| keep.next().unwrap());
}

fn execute_routable(
    beam: &mut Beam,
    gates: &[TwoQGate],
    dist: &[Vec<usize>],
    history: &mut ActionHistory,
) {
    let Beam {
        layout,
        front_layer,
        remaining_deps,
        tail,
        executed_count,
        stuck_swaps,
        ..
    } = beam;
    drain_routable(front_layer, layout, gates, dist, |g, front| {
        history.record(tail, RoutingAction::ExecuteGate(g));
        for &succ in &gates[g].successors {
            if remaining_deps.release(succ) {
                front.push(succ);
            }
        }
        *executed_count += 1;
        *stuck_swaps = 0;
    });
    beam.complete = beam.executed_count == beam.total_gates;
}

/// Consume ready gates in frontier order. A gate blocked at this placement
/// remains blocked until a SWAP, so compact it into the consumed prefix.
/// Newly ready successors append behind the original frontier, preserving the
/// old breadth-first execution order and the order of the remaining frontier.
pub(super) fn drain_routable(
    front: &mut Vec<usize>,
    layout: &Layout,
    gates: &[TwoQGate],
    dist: &[Vec<usize>],
    mut execute: impl FnMut(usize, &mut Vec<usize>),
) {
    let mut read = 0;
    let mut blocked = 0;
    while read < front.len() {
        let gate = front[read];
        read += 1;
        let [a, b] = gates[gate].logical_qubits.map(|q| layout.l2p(q));
        if dist[a][b] == 1 {
            execute(gate, front);
        } else {
            front[blocked] = gate;
            blocked += 1;
        }
    }
    front.truncate(blocked);
}

fn route_by_shortest_paths(
    gates: &[TwoQGate],
    preds: &[usize],
    connectivity: &Backend,
    dist: &[Vec<usize>],
    initial: &Layout,
) -> Result<Route> {
    let mut beam = Beam::new(initial.clone(), preds, gates.len());
    let mut history = ActionHistory(Some(Vec::new()));
    while !beam.complete {
        execute_routable(&mut beam, gates, dist, &mut history);
        if beam.complete {
            break;
        }
        let Some((_, a, b)) = beam
            .front_layer
            .iter()
            .map(|&index| {
                let [a, b] = gates[index].logical_qubits;
                (dist[beam.layout.l2p(a)][beam.layout.l2p(b)], a, b)
            })
            .min()
        else {
            return Err(QRustError::Routing(
                "nonempty routing DAG has no ready gate".into(),
            ));
        };
        let mut from = beam.layout.l2p(a);
        let to = beam.layout.l2p(b);
        if dist[from][to] == usize::MAX {
            return Err(QRustError::DisconnectedTopology { from: a, to: b });
        }
        // Keep the target fixed and decrease the distance on every step. The
        // next frontier drain must execute at least this nominated gate.
        while dist[from][to] > 1 {
            let next_distance = dist[from][to] - 1;
            let next = connectivity
                .neighbors(from)
                .into_iter()
                .filter(|&q| dist[q][to] == next_distance)
                .min()
                .ok_or_else(|| QRustError::Routing("no next hop on routing path".into()))?;
            beam.apply_swap(from, next, &mut history);
            from = next;
        }
    }
    Ok(history.route(&beam))
}

// ─── Circuit reconstruction ────────────────────────────────────────────────

fn reconstruct_circuit(
    original: &Circuit,
    beam: &Route,
    initial_layout: &Layout,
    gates: &[TwoQGate],
    num_physical: usize,
    single_q_ops: &[Vec<(usize, Operation)>],
) -> Circuit {
    let mut output = Circuit::new(num_physical, original.num_cbits);
    output.custom_gates = original.custom_gates.clone();
    let mut layout = initial_layout.clone();
    let mut sq_cursors: Vec<usize> = vec![0; original.num_qubits];

    let non_gate_ops: Vec<(usize, &Operation)> = original
        .operations
        .iter()
        .enumerate()
        .filter(|(_, op)| !matches!(op, Operation::Gate { .. }))
        .collect();
    let mut ng_cursor = 0usize;

    for action in &beam.actions {
        match action {
            RoutingAction::ExecuteGate(gate_idx) => {
                let gate = &gates[*gate_idx];
                while ng_cursor < non_gate_ops.len()
                    && non_gate_ops[ng_cursor].0 < gate.circuit_index
                {
                    let (_, op) = non_gate_ops[ng_cursor];
                    emit_non_gate_op(op, &layout, &mut output);
                    ng_cursor += 1;
                }
                for &lq in &gate.logical_qubits {
                    let pq = layout.l2p(lq);
                    while sq_cursors[lq] < single_q_ops[lq].len() {
                        let (orig_idx, ref op) = single_q_ops[lq][sq_cursors[lq]];
                        if orig_idx < gate.circuit_index {
                            if let Operation::Gate { name, params, .. } = op {
                                output.add_op(Operation::Gate {
                                    name: name.clone(),
                                    qubits: vec![pq],
                                    params: params.clone(),
                                });
                            }
                            sq_cursors[lq] += 1;
                        } else {
                            break;
                        }
                    }
                }
                let orig = &original.operations[gate.circuit_index];
                if let Operation::Gate { name, params, .. } = orig {
                    let p0 = layout.l2p(gate.logical_qubits[0]);
                    let p1 = layout.l2p(gate.logical_qubits[1]);
                    output.add_op(Operation::Gate {
                        name: name.clone(),
                        qubits: vec![p0, p1],
                        params: params.clone(),
                    });
                }
            }
            RoutingAction::InsertSwap(p1, p2) => {
                output.add_op(Operation::Gate {
                    name: GateType::SWAP,
                    qubits: vec![*p1, *p2],
                    params: vec![],
                });
                layout.swap_physical(*p1, *p2);
            }
        }
    }

    for lq in 0..original.num_qubits {
        let pq = layout.l2p(lq);
        while sq_cursors[lq] < single_q_ops[lq].len() {
            let (_, ref op) = single_q_ops[lq][sq_cursors[lq]];
            if let Operation::Gate { name, params, .. } = op {
                output.add_op(Operation::Gate {
                    name: name.clone(),
                    qubits: vec![pq],
                    params: params.clone(),
                });
            }
            sq_cursors[lq] += 1;
        }
    }
    while ng_cursor < non_gate_ops.len() {
        let (_, op) = non_gate_ops[ng_cursor];
        emit_non_gate_op(op, &layout, &mut output);
        ng_cursor += 1;
    }
    output
}

fn emit_non_gate_op(op: &Operation, layout: &Layout, output: &mut Circuit) {
    match op {
        Operation::Measure { qubit, cbit } => output.add_op(Operation::Measure {
            qubit: layout.l2p(*qubit),
            cbit: *cbit,
        }),
        Operation::Reset { qubit } => output.add_op(Operation::Reset {
            qubit: layout.l2p(*qubit),
        }),
        Operation::Barrier { qubits } => {
            let phys: Vec<usize> = qubits.iter().map(|&q| layout.l2p(q)).collect();
            output.add_op(Operation::Barrier { qubits: phys });
        }
        _ => {}
    }
}

// ─── BeamSabrePass ─────────────────────────────────────────────────────────

#[derive(Debug, Clone)]
pub struct BeamSabrePass {
    pub backend: Backend,
    pub beam_width: usize,
    pub branch_factor: usize,
    pub bidir_iterations: usize,
    /// Heuristic strategy for combining front- and extended-layer scores.
    /// Default: `LookaheadStrategy::Static { weight: 0.5 }` (classical SABRE).
    pub lookahead_strategy: LookaheadStrategy,
}

impl Default for BeamSabrePass {
    fn default() -> Self {
        Self {
            backend: Backend::all_to_all(1),
            beam_width: 4,
            branch_factor: 3,
            bidir_iterations: 2,
            lookahead_strategy: LookaheadStrategy::default(),
        }
    }
}

impl BeamSabrePass {
    pub fn try_run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Result<Circuit> {
        property_set.remove::<Vec<RoutingOutputCandidate>>("routing_output_candidates");
        crate::transpiler::validate_circuit_structure(circuit)?;
        crate::transpiler::validate_static_semantics(circuit)?;
        if circuit.num_qubits > self.backend.num_qubits {
            return Err(QRustError::InsufficientQubits {
                circuit: circuit.num_qubits,
                backend: self.backend.num_qubits,
            });
        }
        if circuit.operations.iter().any(|op| matches!(op,
            Operation::Gate { name, qubits, .. } if qubits.len() > 2 || matches!(name, GateType::Custom(_))
        )) {
            return Err(QRustError::Unsupported("unroll custom and high-arity gates before routing".into()));
        }
        let requested_layout =
            if let Some(l2p) = property_set.get::<Vec<usize>>("sabre_initial_layout") {
                if l2p.len() != circuit.num_qubits {
                    return Err(QRustError::Routing(
                        "initial layout length does not match circuit width".into(),
                    ));
                }
                Layout::from_l2p(l2p.clone(), self.backend.num_qubits)?
            } else {
                Layout::trivial(circuit.num_qubits, self.backend.num_qubits)
            };

        // A barrier is a scheduling boundary. Route each unitary segment in
        // order while carrying its final placement into the next segment.
        // Later segments must not freely choose a new initial placement.
        if circuit.operations.iter().any(Operation::is_barrier) {
            let mut output = Circuit::new(self.backend.num_qubits, circuit.num_cbits);
            output.custom_gates = circuit.custom_gates.clone();
            let mut initial = requested_layout.logical_to_physical.clone();
            let mut current = initial.clone();
            let mut first = true;
            let mut swaps = 0usize;
            let mut start = 0usize;
            for boundary in 0..=circuit.operations.len() {
                if boundary < circuit.operations.len() && !circuit.operations[boundary].is_barrier()
                {
                    continue;
                }
                let mut segment = Circuit::new(circuit.num_qubits, circuit.num_cbits);
                segment.custom_gates = circuit.custom_gates.clone();
                segment.operations = circuit.operations[start..boundary].to_vec();
                let mut properties = PropertySet::new();
                properties.insert("sabre_initial_layout", current.clone());
                if let Some(value) = property_set.get::<usize>("routing_lookahead_size") {
                    properties.insert("routing_lookahead_size", *value);
                }
                if let Some(scope) =
                    property_set.get::<super::RoutingBlockLookahead>("routing_block_lookahead")
                {
                    properties.insert("routing_block_lookahead", *scope);
                }
                if let Some(value) = property_set.get::<bool>("routing_rank_progress") {
                    properties.insert("routing_rank_progress", *value);
                }
                if let Some(value) = property_set.get::<bool>("routing_commute_diagonal") {
                    properties.insert("routing_commute_diagonal", *value);
                }
                if let Some(value) = property_set.get::<bool>("routing_shortest_path_fallback") {
                    properties.insert("routing_shortest_path_fallback", *value);
                }
                let mut segment_pass = self.clone();
                if !first {
                    segment_pass.bidir_iterations = 1;
                }
                let routed = segment_pass.try_run(&segment, &mut properties)?;
                if first {
                    initial = properties
                        .get::<Vec<usize>>("initial_layout")
                        .unwrap()
                        .clone();
                    first = false;
                }
                current = properties
                    .get::<Vec<usize>>("final_layout")
                    .unwrap()
                    .clone();
                swaps += properties
                    .get::<usize>("swaps_inserted")
                    .copied()
                    .unwrap_or(0);
                output.operations.extend(routed.operations);
                if boundary < circuit.operations.len() {
                    if let Operation::Barrier { qubits } = &circuit.operations[boundary] {
                        output.add_op(Operation::Barrier {
                            qubits: qubits.iter().map(|&q| current[q]).collect(),
                        });
                    }
                }
                start = boundary + 1;
            }
            property_set.insert("initial_layout", initial);
            property_set.insert("final_layout", current);
            property_set.insert("swaps_inserted", swaps);
            return Ok(output);
        }
        let has_2q = circuit.operations.iter().any(|op| {
            if let Operation::Gate { qubits, .. } = op {
                qubits.len() >= 2
            } else {
                false
            }
        });
        if self.beam_width < 1 || self.branch_factor < 1 || self.bidir_iterations < 1 {
            return Err(QRustError::InvalidConfig(format!(
                "BeamSabrePass: beam_width={}, branch_factor={}, bidir_iterations={} (all must be >= 1)",
                self.beam_width, self.branch_factor, self.bidir_iterations
            )));
        }
        if !has_2q || self.backend.is_fully_connected() {
            property_set.insert(
                "initial_layout",
                requested_layout.logical_to_physical.clone(),
            );
            property_set.insert("final_layout", requested_layout.logical_to_physical.clone());
            property_set.insert("swaps_inserted", 0_usize);
            let width = requested_layout
                .logical_to_physical
                .iter()
                .copied()
                .max()
                .map_or(circuit.num_qubits, |q| circuit.num_qubits.max(q + 1));
            let mut output = Circuit::new(width, circuit.num_cbits);
            output.custom_gates = circuit.custom_gates.clone();
            for op in &circuit.operations {
                if let Operation::Gate {
                    name,
                    qubits,
                    params,
                } = op
                {
                    output.add_op(Operation::Gate {
                        name: name.clone(),
                        qubits: qubits.iter().map(|&q| requested_layout.l2p(q)).collect(),
                        params: params.clone(),
                    });
                } else {
                    emit_non_gate_op(op, &requested_layout, &mut output);
                }
            }
            return Ok(output);
        }

        let connectivity = undirected_backend(&self.backend);
        let dist = connectivity.shortest_path_matrix();
        let commute_diagonal = property_set
            .get::<bool>("routing_commute_diagonal")
            .copied()
            .unwrap_or(false);
        let (gates, preds, single_q_ops) = build_gate_graph(circuit, commute_diagonal);

        if property_set
            .get::<bool>("routing_shortest_path_fallback")
            .copied()
            .unwrap_or(false)
        {
            let route =
                route_by_shortest_paths(&gates, &preds, &connectivity, &dist, &requested_layout)?;
            property_set.insert(
                "initial_layout",
                requested_layout.logical_to_physical.clone(),
            );
            property_set.insert("final_layout", route.layout.logical_to_physical.clone());
            property_set.insert("swaps_inserted", route.cumulative_cost as usize / 3);
            return Ok(reconstruct_circuit(
                circuit,
                &route,
                &requested_layout,
                &gates,
                self.backend.num_qubits,
                &single_q_ops,
            ));
        }

        let lookahead_size = property_set
            .get::<usize>("routing_lookahead_size")
            .copied()
            .unwrap_or(20);
        let rank_progress = property_set
            .get::<bool>("routing_rank_progress")
            .copied()
            .unwrap_or(true);
        let retain_candidates = property_set
            .get::<bool>("retain_routing_candidates")
            .copied()
            .unwrap_or(false);
        let mut best_layout = requested_layout;

        let mut best_beam: Option<Route> = None;
        let mut best_cost = f64::MAX;
        let mut best_initial_layout = best_layout.clone();
        let mut depth_candidate: Option<RoutingOutputCandidate> = None;
        let mut visited_initial_layouts = HashSet::new();

        let reversed_gates = reverse_gate_graph(&gates);
        let reversed_preds: Vec<usize> = {
            let mut counts = vec![0usize; reversed_gates.len()];
            for g in &reversed_gates {
                for &s in &g.successors {
                    counts[s] += 1;
                }
            }
            counts
        };

        let use_blocks = property_set
            .get::<super::RoutingBlockLookahead>("routing_block_lookahead")
            .is_some();
        let forward_blocks = if use_blocks {
            block_tails(&gates, &preds, &[])
        } else {
            Vec::new()
        };
        let reverse_blocks = if use_blocks && self.bidir_iterations > 1 {
            block_tails(&reversed_gates, &reversed_preds, &[])
        } else {
            Vec::new()
        };

        for iter in 0..self.bidir_iterations {
            let current_initial = best_layout.clone();
            // The forward and backward searches are deterministic. A layout
            // already visited in this sweep can only repeat known candidates.
            if !visited_initial_layouts.insert(current_initial.logical_to_physical.clone()) {
                break;
            }
            let fwd = beam_sabre_forward(
                &gates,
                &preds,
                &connectivity,
                &dist,
                &current_initial,
                self.beam_width,
                self.branch_factor,
                self.lookahead_strategy,
                lookahead_size,
                rank_progress,
                &forward_blocks,
                SearchOutput::Circuit {
                    retain_ties: retain_candidates,
                },
            )?;
            let fwd_best = fwd
                .iter()
                .min_by(|a, b| cmp_f64(a.cumulative_cost, b.cumulative_cost))
                .ok_or_else(|| {
                    QRustError::Routing(
                        "beam_sabre_forward returned an empty result vector (internal bug)".into(),
                    )
                })?;
            if fwd_best.cumulative_cost < best_cost {
                best_cost = fwd_best.cumulative_cost;
                best_beam = Some(fwd_best.clone());
                best_initial_layout = current_initial.clone();
                depth_candidate = None;
            }
            if retain_candidates && fwd_best.cumulative_cost == best_cost {
                for candidate in &fwd {
                    if candidate.cumulative_cost != best_cost {
                        continue;
                    }
                    let output = reconstruct_circuit(
                        circuit,
                        candidate,
                        &current_initial,
                        &gates,
                        self.backend.num_qubits,
                        &single_q_ops,
                    );
                    if depth_candidate
                        .as_ref()
                        .map_or(true, |previous| output.depth() < previous.circuit.depth())
                    {
                        depth_candidate = Some(RoutingOutputCandidate {
                            circuit: output,
                            initial_layout: current_initial.logical_to_physical.clone(),
                            final_layout: candidate.layout.logical_to_physical.clone(),
                            swaps_inserted: candidate.cumulative_cost as usize / 3,
                            origin: "equal_swap_depth",
                        });
                    }
                }
            }
            if iter + 1 < self.bidir_iterations {
                let bwd = beam_sabre_forward(
                    &reversed_gates,
                    &reversed_preds,
                    &connectivity,
                    &dist,
                    &fwd_best.layout,
                    self.beam_width,
                    self.branch_factor,
                    self.lookahead_strategy,
                    lookahead_size,
                    rank_progress,
                    &reverse_blocks,
                    SearchOutput::Layout,
                )?;
                let bwd_best = bwd
                    .iter()
                    .min_by(|a, b| cmp_f64(a.cumulative_cost, b.cumulative_cost))
                    .ok_or_else(|| {
                        QRustError::Routing(
                            "beam_sabre_forward (bwd) returned an empty result vector".into(),
                        )
                    })?;
                best_layout = bwd_best.layout.clone();
            }
        }

        let winning = best_beam.ok_or_else(|| {
            QRustError::Routing(
                "no routing solution found across all bidirectional iterations".into(),
            )
        })?;
        property_set.insert(
            "initial_layout",
            best_initial_layout.logical_to_physical.clone(),
        );
        property_set.insert("final_layout", winning.layout.logical_to_physical.clone());
        property_set.insert("swaps_inserted", winning.cumulative_cost as usize / 3);

        let output = reconstruct_circuit(
            circuit,
            &winning,
            &best_initial_layout,
            &gates,
            self.backend.num_qubits,
            &single_q_ops,
        );
        if retain_candidates {
            let mut candidates = Vec::with_capacity(2);
            if let Some(candidate) = depth_candidate {
                if candidate.circuit != output
                    || candidate.initial_layout != best_initial_layout.logical_to_physical
                    || candidate.final_layout != winning.layout.logical_to_physical
                {
                    candidates.push(candidate);
                }
            }

            // Spend at most one extra forward search on a refined placement
            // that the greedy score considered close. One SWAP of slack is a
            // bounded exploration policy, not a dominance or optimality proof.
            // The incumbent trajectory and every candidate already visited by
            // it are preserved, so this cannot redirect bidirectional search.
            let alternate = property_set
                .get::<Vec<RefinedLayoutCandidate>>("sabre_refined_layout_candidates")
                .and_then(|layouts| {
                    layouts
                        .iter()
                        .filter(|candidate| {
                            candidate.layout.len() == circuit.num_qubits
                                && candidate.swap_cost.is_finite()
                                && candidate.swap_cost >= 0.0
                                && candidate.swap_cost <= best_cost + SWAP_COST
                                && !visited_initial_layouts.contains(&candidate.layout)
                        })
                        .min_by(|a, b| cmp_f64(a.swap_cost, b.swap_cost))
                });
            if let Some(alternate) = alternate {
                if let Ok(initial) =
                    Layout::from_l2p(alternate.layout.clone(), self.backend.num_qubits)
                {
                    if let Ok(routes) = beam_sabre_forward(
                        &gates,
                        &preds,
                        &connectivity,
                        &dist,
                        &initial,
                        self.beam_width,
                        self.branch_factor,
                        self.lookahead_strategy,
                        lookahead_size,
                        rank_progress,
                        &forward_blocks,
                        SearchOutput::Circuit { retain_ties: true },
                    ) {
                        let mut alternate_best: Option<RoutingOutputCandidate> = None;
                        for route in routes {
                            let routed = reconstruct_circuit(
                                circuit,
                                &route,
                                &initial,
                                &gates,
                                self.backend.num_qubits,
                                &single_q_ops,
                            );
                            let swaps = route.cumulative_cost as usize / 3;
                            if alternate_best.as_ref().map_or(true, |previous| {
                                (swaps, routed.depth())
                                    < (previous.swaps_inserted, previous.circuit.depth())
                            }) {
                                alternate_best = Some(RoutingOutputCandidate {
                                    circuit: routed,
                                    initial_layout: initial.logical_to_physical.clone(),
                                    final_layout: route.layout.logical_to_physical.clone(),
                                    swaps_inserted: swaps,
                                    origin: "refined_layout_forward",
                                });
                            }
                        }
                        if let Some(candidate) = alternate_best {
                            let distinct = |other: &RoutingOutputCandidate| {
                                other.circuit != candidate.circuit
                                    || other.initial_layout != candidate.initial_layout
                                    || other.final_layout != candidate.final_layout
                            };
                            if (candidate.circuit != output
                                || candidate.initial_layout
                                    != best_initial_layout.logical_to_physical
                                || candidate.final_layout != winning.layout.logical_to_physical)
                                && candidates.iter().all(distinct)
                            {
                                candidates.push(candidate);
                            }
                        }
                    }
                }
            }
            property_set.insert("routing_output_candidates", candidates);
        }
        Ok(output)
    }
}

impl Pass for BeamSabrePass {
    fn name(&self) -> &str {
        "BeamSabrePass"
    }

    fn try_run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Result<Circuit> {
        BeamSabrePass::try_run(self, circuit, property_set)
    }

    fn run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Circuit {
        match self.try_run(circuit, property_set) {
            Ok(c) => c,
            Err(e) => {
                property_set.insert("beam_sabre_error", e.to_string());
                crate::transpiler::warn_diagnostic(format_args!(
                    "BeamSabrePass failed: {e}; returning original circuit"
                ));
                circuit.clone()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::{Circuit, GateType, Operation};
    use crate::simulator::{circuit_to_unitary, extract_logical_unitary, unitary_fidelity};

    fn default_pass(backend: Backend, beam: usize, branch: usize, bidir: usize) -> BeamSabrePass {
        BeamSabrePass {
            backend,
            beam_width: beam,
            branch_factor: branch,
            bidir_iterations: bidir,
            lookahead_strategy: LookaheadStrategy::default(),
        }
    }

    #[test]
    fn lookahead_contracts_only_unbranched_consecutive_pairs() {
        // 0--1 shares a wire pair in reverse orientation. Node 1 then forks
        // to 2 and 3, which converge at 4. Even the same-pair branch 1--2
        // and the same-pair edge 2--4 must remain distinct. The next 0,1
        // pair after the intervening 4--5 interaction forms a new block.
        let spec = [
            ([0, 1], vec![1]),
            ([1, 0], vec![2, 3]),
            ([0, 1], vec![4]),
            ([2, 3], vec![4]),
            ([0, 1], vec![5]),
            ([0, 2], vec![6]),
            ([1, 0], vec![7]),
            ([0, 1], vec![]),
        ];
        let gates: Vec<_> = spec
            .into_iter()
            .enumerate()
            .map(|(i, (pair, succ))| TwoQGate {
                circuit_index: i,
                logical_qubits: pair,
                successors: succ,
            })
            .collect();
        let preds = [0, 1, 1, 1, 2, 1, 1, 1];
        let tails = block_tails(&gates, &preds, &[]);
        assert_eq!(tails, [1, 1, 2, 3, 4, 5, 7, 7]);
        let mut spaced = gates.clone();
        for gate in &mut spaced {
            gate.circuit_index *= 2;
        }
        let fenced = block_tails(&spaced, &preds, &[1]);
        assert_eq!(fenced[0], 0);
        let reverse = reverse_gate_graph(&spaced);
        let reverse_preds: Vec<_> = spaced
            .iter()
            .rev()
            .map(|gate| gate.successors.len())
            .collect();
        assert_eq!(block_tails(&reverse, &reverse_preds, &[1])[6], 6);
        let mut scratch = LookaheadScratch::new(gates.len());
        assert_eq!(
            scratch.routing_layer(&[0], &gates, |i| preds[i], 5, &[]),
            [1, 2, 3, 4, 5]
        );
        assert_eq!(
            scratch.routing_layer(&[0], &gates, |i| preds[i], 5, &tails),
            [2, 3, 4, 5, 6]
        );
        assert_eq!(
            scratch.routing_layer(&[0], &gates, |i| preds[i], 0, &tails),
            [2, 3]
        );
        // The stored dependency count may reflect predecessors already executed.
        assert_eq!(
            scratch.routing_layer(
                &[3],
                &gates,
                |i| if i == 4 { 1 } else { preds[i] },
                1,
                &tails
            ),
            [4]
        );
        let rev = reverse_gate_graph(&gates);
        let rev_preds: Vec<usize> = gates.iter().rev().map(|g| g.successors.len()).collect();
        assert_eq!(block_tails(&rev, &rev_preds, &[]), [1, 1, 2, 3, 4, 5, 7, 7]);
    }

    #[test]
    fn block_lookahead_preserves_direction_and_local_gates_across_routing() {
        let mut c = Circuit::new(4, 0);
        for (a, b) in [(0, 3), (3, 0), (0, 3), (1, 2), (1, 3), (0, 3)] {
            c.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![a, b],
                params: vec![],
            });
            c.add_op(Operation::Gate {
                name: GateType::RY,
                qubits: vec![b],
                params: vec![0.37],
            });
        }
        let source = circuit_to_unitary(&c);
        for scope in [
            super::super::RoutingBlockLookahead::Beam,
            super::super::RoutingBlockLookahead::Both,
        ] {
            let mut properties = PropertySet::new();
            properties.insert("routing_block_lookahead", scope);
            let backend = Backend::linear(4);
            let layout = super::super::layout::SabreLayoutPass {
                backend: backend.clone(),
                num_trials: 2,
                num_iterations: 1,
            };
            layout.try_run(&c, &mut properties).unwrap();
            let routed = default_pass(backend, 4, 3, 1)
                .try_run(&c, &mut properties)
                .unwrap();
            let logical = extract_logical_unitary(
                &circuit_to_unitary(&routed),
                4,
                properties.get::<Vec<usize>>("initial_layout").unwrap(),
                properties.get::<Vec<usize>>("final_layout").unwrap(),
            );
            assert!((unitary_fidelity(&source, &logical) - 1.0).abs() < 1e-9);
        }
    }

    #[test]
    fn frontier_preserves_gate_order_and_blocked_successors() {
        let gates: Vec<_> = [
            ([0, 2], vec![]),
            ([2, 3], vec![3]),
            ([0, 1], vec![4, 5]),
            ([0, 1], vec![6]),
            ([1, 2], vec![6]),
            ([1, 3], vec![]),
            ([3, 4], vec![]),
        ]
        .into_iter()
        .enumerate()
        .map(|(circuit_index, (logical_qubits, successors))| TwoQGate {
            circuit_index,
            logical_qubits,
            successors,
        })
        .collect();
        let dist = Backend::linear(5).shortest_path_matrix();
        let mut beam = Beam::new(Layout::trivial(5, 5), &[0, 0, 0, 1, 1, 1, 2], gates.len());
        beam.front_layer = vec![2, 0, 1];
        let mut history = ActionHistory(Some(Vec::new()));
        execute_routable(&mut beam, &gates, &dist, &mut history);
        assert_eq!(beam.front_layer, [0, 5]);
        assert!(!beam.complete);
        beam.apply_swap(1, 2, &mut history);
        execute_routable(&mut beam, &gates, &dist, &mut history);
        assert!(beam.complete);
        assert!(beam.front_layer.is_empty());
        let order: Vec<_> = history
            .route(&beam)
            .actions
            .into_iter()
            .filter_map(|action| match action {
                RoutingAction::ExecuteGate(gate) => Some(gate),
                RoutingAction::InsertSwap(_, _) => None,
            })
            .collect();
        assert_eq!(order, [2, 1, 4, 3, 6, 0, 5]);
    }

    #[test]
    fn long_diagonal_epochs_bound_edges_without_losing_fence_dependencies() {
        let count = MAX_DIAGONAL_EPOCH * 3 + 5;
        let mut circuit = Circuit::new(3, 0);
        for pair in [[0, 1], [0, 2]] {
            for _ in 0..count {
                circuit.add_op(Operation::Gate {
                    name: GateType::RZZ,
                    qubits: pair.to_vec(),
                    params: vec![0.013],
                });
            }
            circuit.add_op(Operation::Gate {
                name: GateType::H,
                qubits: vec![0],
                params: vec![],
            });
        }
        let (gates, predecessors, _) = build_gate_graph(&circuit, true);
        assert!(predecessors.iter().all(|&n| n <= 4 * MAX_DIAGONAL_EPOCH));
        assert!(predecessors.iter().sum::<usize>() <= 4 * MAX_DIAGONAL_EPOCH * gates.len());
        // Every interaction before H reaches every interaction after H even
        // when the original layer is split into several bounded epochs.
        for source in 0..count {
            let mut reachable = vec![false; gates.len()];
            reachable[source] = true;
            for (i, gate) in gates.iter().enumerate() {
                if reachable[i] {
                    for &successor in &gate.successors {
                        reachable[successor] = true;
                    }
                }
            }
            assert!(reachable[count..].iter().all(|&r| r));
        }
    }

    #[test]
    fn diagonal_epoch_fence_waits_for_every_interaction_and_reverse_preserves_it() {
        let mut circuit = Circuit::new(4, 0);
        for pair in [[0, 1], [0, 2]] {
            circuit.add_op(Operation::Gate {
                name: GateType::RZZ,
                qubits: pair.to_vec(),
                params: vec![0.2],
            });
        }
        circuit.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        for pair in [[0, 3], [0, 1]] {
            circuit.add_op(Operation::Gate {
                name: GateType::RZZ,
                qubits: pair.to_vec(),
                params: vec![0.3],
            });
        }
        let (gates, predecessors, _) = build_gate_graph(&circuit, true);
        assert_eq!(predecessors, vec![0, 0, 2, 2]);
        assert_eq!(gates[0].successors, vec![2, 3]);
        assert_eq!(gates[1].successors, vec![2, 3]);
        let reversed = reverse_gate_graph(&gates);
        assert_eq!(reversed[0].successors, vec![2, 3]);
        assert_eq!(reversed[1].successors, vec![2, 3]);
    }

    #[test]
    fn controlled_phases_share_diagonal_epochs_but_not_local_fences() {
        let mut circuit = Circuit::new(4, 0);
        for (name, pair, params) in [
            (GateType::CU1, [0, 1], vec![0.2]),
            (GateType::CZ, [2, 0], vec![]),
            (GateType::RZZ, [0, 3], vec![-0.3]),
        ] {
            circuit.add_op(Operation::Gate {
                name,
                qubits: pair.to_vec(),
                params,
            });
        }
        circuit.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![0.0, 0.7, -0.2],
        });
        circuit.add_op(Operation::Gate {
            name: GateType::CU1,
            qubits: vec![1, 0],
            params: vec![1e-15],
        });
        circuit.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        for pair in [[0, 2], [3, 0]] {
            circuit.add_op(Operation::Gate {
                name: GateType::CU1,
                qubits: pair.to_vec(),
                params: vec![-0.4],
            });
        }
        let (gates, predecessors, _) = build_gate_graph(&circuit, true);
        assert_eq!(predecessors, vec![0, 0, 0, 0, 4, 4]);
        for gate in &gates[..4] {
            assert_eq!(gate.successors, vec![4, 5]);
        }
        let reversed = reverse_gate_graph(&gates);
        assert_eq!(reversed[0].successors, vec![2, 3, 4, 5]);
        assert_eq!(reversed[1].successors, vec![2, 3, 4, 5]);
        let (_, strict_predecessors, _) = build_gate_graph(&circuit, false);
        assert_eq!(strict_predecessors, vec![0, 1, 1, 2, 2, 2]);
    }

    #[test]
    fn only_exact_diagonal_locals_allow_routing_reordering() {
        for name in [GateType::RZZ, GateType::CU1] {
            for theta in [0.0, 1e-15, -1e-15, std::f64::consts::TAU] {
                let mut circuit = Circuit::new(3, 0);
                circuit.add_op(Operation::Gate {
                    name: name.clone(),
                    qubits: vec![0, 1],
                    params: vec![0.2],
                });
                circuit.add_op(Operation::Gate {
                    name: GateType::U,
                    qubits: vec![0],
                    params: vec![theta, 0.3, -0.1],
                });
                circuit.add_op(Operation::Gate {
                    name: name.clone(),
                    qubits: vec![0, 2],
                    params: vec![0.4],
                });
                let (_, predecessors, _) = build_gate_graph(&circuit, true);
                assert_eq!(predecessors, vec![0, usize::from(theta != 0.0)]);
                let (_, strict, _) = build_gate_graph(&circuit, false);
                assert_eq!(strict, vec![0, 1]);
            }
        }
    }

    #[test]
    fn extended_layer_sees_beyond_repeated_pair_and_counts_duplicate_dependencies() {
        // CX(0,1), CX(0,1), CX(0,2): the old layer saw only the
        // repeated first pair, hiding the next interaction partner.
        let mut circuit = Circuit::new(3, 0);
        for pair in [[0, 1], [0, 1], [0, 2]] {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: pair.to_vec(),
                params: vec![],
            });
        }
        let (gates, preds, _) = build_gate_graph(&circuit, false);
        let mut scratch = LookaheadScratch::new(gates.len());
        assert_eq!(
            scratch.extended_layer(&[0], &gates, |gate| preds[gate], 0, |g| &g.successors),
            vec![1]
        );
        assert_eq!(
            scratch.extended_layer(&[0], &gates, |gate| preds[gate], 20, |g| &g.successors),
            vec![1, 2]
        );
        assert_eq!(
            scratch.extended_layer(&[0], &gates, |gate| preds[gate], 1, |g| &g.successors),
            vec![1]
        );
    }

    #[test]
    fn partial_swap_ranking_preserves_full_sort_prefix() {
        let scores = [
            (3.0, (0, 1)),
            (-0.0, (1, 2)),
            (2.0, (2, 3)),
            (0.0, (3, 4)),
            (2.0, (4, 5)),
            (f64::INFINITY, (5, 6)),
            (f64::NEG_INFINITY, (6, 7)),
            (2.0, (7, 8)),
        ];
        let unordered = [(1.0, (0, 1)), (f64::NAN, (1, 2)), (1.0, (2, 3))];
        let bits = |values: &[ScoredSwap]| -> Vec<_> {
            values
                .iter()
                .map(|&(score, edge)| (score.to_bits(), edge))
                .collect()
        };
        for input in [scores.as_slice(), unordered.as_slice()] {
            for limit in 1..=input.len() + 1 {
                let mut full = input.to_vec();
                full.sort_by(|a, b| cmp_f64(a.0, b.0).then_with(|| a.1.cmp(&b.1)));
                let mut partial = input.to_vec();
                assert_eq!(
                    bits(best_swap_prefix(&mut partial, limit)),
                    bits(&full[..limit.min(full.len())])
                );
            }
        }
    }

    #[test]
    fn tied_routes_are_reproducible() {
        let mut circuit = Circuit::new(5, 0);
        for pair in [[0, 4], [1, 3], [0, 2], [2, 4], [0, 3]] {
            circuit.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: pair.to_vec(),
                params: vec![],
            });
        }
        let pass = default_pass(Backend::linear(5), 4, 3, 2);
        let mut first = PropertySet::new();
        let expected = pass.try_run(&circuit, &mut first).unwrap();
        for _ in 0..8 {
            let mut properties = PropertySet::new();
            let output = pass.try_run(&circuit, &mut properties).unwrap();
            assert_eq!(output.operations, expected.operations);
            assert_eq!(
                properties.get::<Vec<usize>>("initial_layout"),
                first.get::<Vec<usize>>("initial_layout")
            );
            assert_eq!(
                properties.get::<Vec<usize>>("final_layout"),
                first.get::<Vec<usize>>("final_layout")
            );
        }
    }

    #[test]
    fn retained_routes_preserve_incumbent_and_have_valid_complete_mappings() {
        let mut circuit = Circuit::new(5, 0);
        for (i, pair) in [[0, 4], [1, 3], [0, 2], [2, 4], [0, 3]]
            .into_iter()
            .enumerate()
        {
            circuit.add_op(Operation::Gate {
                name: GateType::CU1,
                qubits: pair.to_vec(),
                params: vec![0.13 * (i + 1) as f64],
            });
        }
        circuit.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        circuit.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 4],
            params: vec![],
        });
        let pass = default_pass(Backend::linear(5), 4, 3, 2);
        let original = circuit_to_unitary(&circuit);
        let mut saw_alternate = false;
        for commute in [false, true] {
            for rank_progress in [false, true] {
                let mut ordinary = PropertySet::new();
                let mut retained = PropertySet::new();
                for properties in [&mut ordinary, &mut retained] {
                    properties.insert("routing_commute_diagonal", commute);
                    properties.insert("routing_rank_progress", rank_progress);
                }
                retained.insert("retain_routing_candidates", true);
                retained.insert(
                    "sabre_refined_layout_candidates",
                    vec![
                        RefinedLayoutCandidate {
                            layout: vec![4, 3, 2, 1, 0],
                            swap_cost: 0.0,
                        },
                        RefinedLayoutCandidate {
                            layout: vec![1, 3, 0, 4, 2],
                            swap_cost: 0.0,
                        },
                        RefinedLayoutCandidate {
                            layout: vec![2, 4, 1, 0, 3],
                            swap_cost: 0.0,
                        },
                    ],
                );
                let incumbent = pass.try_run(&circuit, &mut ordinary).unwrap();
                assert_eq!(incumbent, pass.try_run(&circuit, &mut retained).unwrap());
                for key in ["initial_layout", "final_layout"] {
                    assert_eq!(
                        ordinary.get::<Vec<usize>>(key),
                        retained.get::<Vec<usize>>(key)
                    );
                }
                assert_eq!(
                    ordinary.get::<usize>("swaps_inserted"),
                    retained.get::<usize>("swaps_inserted")
                );
                let candidates = retained
                    .get::<Vec<RoutingOutputCandidate>>("routing_output_candidates")
                    .unwrap();
                assert!(candidates.len() <= 2);
                assert!(
                    candidates
                        .iter()
                        .filter(|c| c.origin == "refined_layout_forward")
                        .count()
                        <= 1
                );
                for candidate in candidates {
                    saw_alternate |= candidate.origin == "refined_layout_forward";
                    assert_eq!(candidate.initial_layout.len(), 5);
                    assert_eq!(candidate.final_layout.len(), 5);
                    assert_eq!(
                        candidate.swaps_inserted,
                        candidate
                            .circuit
                            .operations
                            .iter()
                            .filter(|op| matches!(
                                op,
                                Operation::Gate {
                                    name: GateType::SWAP,
                                    ..
                                }
                            ))
                            .count()
                    );
                    for op in &candidate.circuit.operations {
                        if let Operation::Gate { qubits, .. } = op {
                            if qubits.len() == 2 {
                                assert_eq!(qubits[0].abs_diff(qubits[1]), 1);
                            }
                        }
                    }
                    let logical = extract_logical_unitary(
                        &circuit_to_unitary(&candidate.circuit),
                        5,
                        &candidate.initial_layout,
                        &candidate.final_layout,
                    );
                    // Routing adds no phase: every input column must agree.
                    assert!((&logical - &original).norm() < 1e-10);
                }
            }
        }
        assert!(
            saw_alternate,
            "the alternate-layout branch must be exercised"
        );
    }

    #[test]
    fn routing_candidates_are_cleared_across_disabled_barrier_and_error_runs() {
        let pass = default_pass(Backend::linear(3), 4, 3, 2);
        let stale = RoutingOutputCandidate {
            circuit: Circuit::new(3, 0),
            initial_layout: vec![0, 1, 2],
            final_layout: vec![0, 1, 2],
            swaps_inserted: 0,
            origin: "stale",
        };
        let mut circuit = Circuit::new(3, 0);
        circuit.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 2],
            params: vec![],
        });
        for mode in 0..3 {
            let mut properties = PropertySet::new();
            properties.insert("retain_routing_candidates", mode != 0);
            properties.insert("routing_output_candidates", vec![stale.clone()]);
            let mut input = circuit.clone();
            if mode == 1 {
                input.add_op(Operation::Barrier {
                    qubits: vec![0, 1, 2],
                });
            } else if mode == 2 {
                input.add_op(Operation::Gate {
                    name: GateType::CX,
                    qubits: vec![0, 9],
                    params: vec![],
                });
            }
            assert_eq!(pass.try_run(&input, &mut properties).is_ok(), mode != 2);
            assert!(properties
                .get::<Vec<RoutingOutputCandidate>>("routing_output_candidates")
                .is_none());
        }
    }

    #[test]
    fn test_layout_trivial() {
        let l = Layout::trivial(3, 5);
        assert_eq!(l.l2p(0), 0);
        assert_eq!(l.physical_to_logical[3], usize::MAX);
    }

    #[test]
    fn test_layout_swap() {
        let mut l = Layout::trivial(3, 3);
        l.swap_physical(0, 2);
        assert_eq!(l.l2p(0), 2);
        assert_eq!(l.l2p(2), 0);
        assert_eq!(l.physical_to_logical[0], 2);
        assert_eq!(l.physical_to_logical[2], 0);
    }

    #[test]
    fn test_layout_from_l2p_accepts_valid() {
        let l = Layout::from_l2p(vec![2, 0, 1], 3).expect("valid mapping");
        assert_eq!(l.l2p(0), 2);
        assert_eq!(l.l2p(1), 0);
        assert_eq!(l.l2p(2), 1);
        assert_eq!(l.physical_to_logical[0], 1);
        assert_eq!(l.physical_to_logical[1], 2);
        assert_eq!(l.physical_to_logical[2], 0);
    }

    #[test]
    fn test_layout_from_l2p_rejects_out_of_range() {
        let r = Layout::from_l2p(vec![0, 5], 3);
        assert!(matches!(r, Err(QRustError::InvalidConfig(_))));
    }

    #[test]
    fn test_layout_from_l2p_rejects_double_mapping() {
        let r = Layout::from_l2p(vec![1, 1, 2], 3);
        assert!(matches!(r, Err(QRustError::InvalidConfig(_))));
    }

    #[test]
    fn test_layout_from_l2p_partial_mapping() {
        let l = Layout::from_l2p(vec![0, 2], 4).expect("valid partial mapping");
        assert_eq!(l.physical_to_logical[0], 0);
        assert_eq!(l.physical_to_logical[1], usize::MAX);
        assert_eq!(l.physical_to_logical[2], 1);
        assert_eq!(l.physical_to_logical[3], usize::MAX);
    }

    #[test]
    fn test_already_routable_noop() {
        let mut c = Circuit::new(3, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let pass = default_pass(Backend::linear(3), 4, 3, 1);
        let r = pass.run(&c, &mut PropertySet::new());
        let swaps = r
            .operations
            .iter()
            .filter(|op| {
                matches!(
                    op,
                    Operation::Gate {
                        name: GateType::SWAP,
                        ..
                    }
                )
            })
            .count();
        assert_eq!(swaps, 0);
    }

    #[test]
    fn test_route_fidelity_basic_cx() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let backend = Backend::linear(3);
        let pass = default_pass(backend, 1, 1, 1);
        let mut ps = PropertySet::new();
        let routed = pass.run(&c, &mut ps);
        let u_orig = circuit_to_unitary(&c);
        let u_phys = circuit_to_unitary(&routed);
        let initial: Vec<usize> = ps.get::<Vec<usize>>("initial_layout").unwrap().clone();
        let final_l: Vec<usize> = ps.get::<Vec<usize>>("final_layout").unwrap().clone();
        let u_log = extract_logical_unitary(&u_phys, 2, &initial, &final_l);
        assert!((unitary_fidelity(&u_orig, &u_log) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn shortest_path_fallback_drains_a_multi_page_dependency_chain() {
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![
            Operation::Gate {
                name: GateType::CX,
                qubits: vec![0, 1],
                params: vec![],
            };
            513
        ];
        let (gates, preds, _) = build_gate_graph(&circuit, false);
        let backend = Backend::linear(5);
        let dist = backend.shortest_path_matrix();
        let initial = Layout::from_l2p(vec![4, 0], 5).unwrap();
        let route = route_by_shortest_paths(&gates, &preds, &backend, &dist, &initial).unwrap();
        assert_eq!(route.layout.logical_to_physical, vec![1, 0]);
        assert_eq!(route.cumulative_cost, 3.0 * SWAP_COST);
        assert_eq!(route.actions.len(), 3 + circuit.operations.len());
        for (gate, action) in route.actions.iter().skip(3).enumerate() {
            assert!(matches!(action, RoutingAction::ExecuteGate(i) if *i == gate));
        }
    }

    #[test]
    fn shortest_path_fallback_preserves_idle_sites_and_barrier_frames() {
        let mut circuit = Circuit::new(2, 0);
        circuit.operations = vec![
            Operation::Gate {
                name: GateType::CX,
                qubits: vec![0, 1],
                params: vec![],
            },
            Operation::Barrier { qubits: vec![0, 1] },
            Operation::Gate {
                name: GateType::H,
                qubits: vec![0],
                params: vec![],
            },
        ];
        let mut properties = PropertySet::new();
        properties.insert("sabre_initial_layout", vec![4usize, 0]);
        properties.insert("routing_shortest_path_fallback", true);
        let pass = default_pass(Backend::linear(5), 1, 1, 1);
        let out = pass.try_run(&circuit, &mut properties).unwrap();
        let initial = properties.get::<Vec<usize>>("initial_layout").unwrap();
        let final_layout = properties.get::<Vec<usize>>("final_layout").unwrap();
        assert_eq!(initial, &[4, 0]);
        assert_eq!(final_layout, &[1, 0]);
        assert_eq!(properties.get::<usize>("swaps_inserted"), Some(&3));
        assert!(out
            .operations
            .iter()
            .any(|op| matches!(op, Operation::Barrier { qubits } if qubits == &[1, 0])));
        let expected = circuit_to_unitary(&circuit);
        let actual = extract_logical_unitary(&circuit_to_unitary(&out), 2, initial, final_layout);
        assert!((unitary_fidelity(&expected, &actual) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_invalid_config_returns_err() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let pass = default_pass(Backend::linear(2), 0, 1, 1);
        let mut ps = PropertySet::new();
        let res = pass.try_run(&c, &mut ps);
        assert!(matches!(res, Err(QRustError::InvalidConfig(_))));
    }

    #[test]
    fn test_pass_run_graceful_degradation_on_bad_config() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let pass = default_pass(Backend::linear(2), 0, 0, 0);
        let mut ps = PropertySet::new();
        let out = pass.run(&c, &mut ps);
        assert_eq!(out.operations.len(), c.operations.len());
        assert!(
            ps.get::<String>("beam_sabre_error").is_some(),
            "expected beam_sabre_error in PropertySet on failure path"
        );
    }

    #[test]
    fn test_disconnected_topology_reports_actual_pair() {
        let mut backend = Backend::new("split", 4);
        backend.set_coupling_map([(0, 1), (1, 0), (2, 3), (3, 2)]);
        let mut c = Circuit::new(4, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 3],
            params: vec![],
        });
        let pass = default_pass(backend, 4, 3, 1);
        let mut ps = PropertySet::new();
        let res = pass.try_run(&c, &mut ps);
        match res {
            Err(QRustError::DisconnectedTopology { from, to }) => {
                let witnessed = (from == 0 && to == 3) || (from == 3 && to == 0);
                assert!(
                    witnessed,
                    "expected witness pair to involve qubits 0 and 3, got ({from}, {to})"
                );
            }
            other => panic!("expected DisconnectedTopology, got {other:?}"),
        }
    }

    #[test]
    fn test_fully_connected_fast_path_emits_no_swaps() {
        let mut c = Circuit::new(4, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 3],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![1, 3],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![2, 0],
            params: vec![],
        });
        let pass = default_pass(Backend::all_to_all(4), 4, 3, 2);
        let mut ps = PropertySet::new();
        let out = pass.run(&c, &mut ps);
        let swaps = out
            .operations
            .iter()
            .filter(|op| {
                matches!(
                    op,
                    Operation::Gate {
                        name: GateType::SWAP,
                        ..
                    }
                )
            })
            .count();
        assert_eq!(swaps, 0);
        assert_eq!(*ps.get::<usize>("swaps_inserted").unwrap(), 0);
        let initial: &Vec<usize> = ps.get("initial_layout").unwrap();
        assert_eq!(initial, &vec![0, 1, 2, 3]);
        let final_l: &Vec<usize> = ps.get("final_layout").unwrap();
        assert_eq!(final_l, &vec![0, 1, 2, 3]);
    }

    #[test]
    fn test_fully_connected_fast_path_preserves_num_qubits() {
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
        let pass = default_pass(Backend::all_to_all(8), 4, 3, 2);
        let mut ps = PropertySet::new();
        let out = pass.run(&c, &mut ps);
        assert_eq!(out.num_qubits, 2);
        let initial: &Vec<usize> = ps.get("initial_layout").unwrap();
        assert_eq!(initial, &vec![0, 1]);
    }

    #[test]
    fn test_lookahead_strategy_dynamic_v2_routes_correctly() {
        let mut c = Circuit::new(5, 0);
        for i in (1..5).rev() {
            c.add_op(Operation::Gate {
                name: GateType::CX,
                qubits: vec![i, i - 1],
                params: vec![],
            });
        }
        let pass = BeamSabrePass {
            backend: Backend::linear(5),
            beam_width: 4,
            branch_factor: 3,
            bidir_iterations: 2,
            lookahead_strategy: LookaheadStrategy::DynamicV2,
        };
        let mut ps = PropertySet::new();
        let routed = pass.run(&c, &mut ps);
        let u_orig = circuit_to_unitary(&c);
        let mut padded = routed.clone();
        padded.num_qubits = 5;
        let u_log = extract_logical_unitary(
            &circuit_to_unitary(&padded),
            5,
            ps.get::<Vec<usize>>("initial_layout").unwrap(),
            ps.get::<Vec<usize>>("final_layout").unwrap(),
        );
        assert!((unitary_fidelity(&u_orig, &u_log) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_lookahead_strategy_static_zero_weight_routes_correctly() {
        let mut c = Circuit::new(3, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 2],
            params: vec![],
        });
        let pass = BeamSabrePass {
            backend: Backend::linear(3),
            beam_width: 4,
            branch_factor: 3,
            bidir_iterations: 1,
            lookahead_strategy: LookaheadStrategy::Static { weight: 0.0 },
        };
        let mut ps = PropertySet::new();
        let routed = pass.run(&c, &mut ps);
        let u_orig = circuit_to_unitary(&c);
        let mut padded = routed.clone();
        padded.num_qubits = 3;
        let u_log = extract_logical_unitary(
            &circuit_to_unitary(&padded),
            3,
            ps.get::<Vec<usize>>("initial_layout").unwrap(),
            ps.get::<Vec<usize>>("final_layout").unwrap(),
        );
        assert!((unitary_fidelity(&u_orig, &u_log) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_lookahead_strategy_default_is_classical_sabre() {
        let s = LookaheadStrategy::default();
        assert_eq!(
            s,
            LookaheadStrategy::Static {
                weight: DEFAULT_LOOKAHEAD_WEIGHT
            }
        );
    }

    #[test]
    fn test_beam_sabre_default_impl() {
        let p = BeamSabrePass::default();
        assert_eq!(p.beam_width, 4);
        assert_eq!(p.branch_factor, 3);
        assert_eq!(p.bidir_iterations, 2);
        assert_eq!(p.lookahead_strategy, LookaheadStrategy::default());
    }
}
