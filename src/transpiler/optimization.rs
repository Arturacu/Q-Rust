//! Optimization passes.

use crate::ir::{Circuit, GateType, Operation};
use crate::transpiler::dag::{DAGCircuit, DAGNode};
use crate::transpiler::numerical_policy::accept_rewrite;
use crate::transpiler::pass::Pass;
use crate::transpiler::property_set::PropertySet;
use crate::transpiler::synthesis::zyz::{u_to_matrix, zyz_decomposition};
use petgraph::graph::NodeIndex;
use petgraph::visit::{EdgeRef, IntoEdgeReferences};
use std::collections::{BTreeSet, HashMap};

/// Returns true iff `op` is a barrier (passes should not reorder across these).
#[inline]
fn is_barrier(op: &Operation) -> bool {
    matches!(op, Operation::Barrier { .. })
}

/// Fuses adjacent single-qubit `U` gates into one `U`.
#[derive(Debug, Clone, Copy)]
pub struct GateFusionPass;

impl Pass for GateFusionPass {
    fn name(&self) -> &str {
        "GateFusionPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        // Process in segments separated by barriers, so we don't fuse across them.
        run_in_segments(circuit, |seg| fuse_segment(seg, property_set))
    }
}

fn single_wire_u(node: &DAGNode) -> Option<(&Operation, usize, &[f64])> {
    let DAGNode::Op(
        op @ Operation::Gate {
            name: GateType::U,
            qubits,
            params,
        },
    ) = node
    else {
        return None;
    };
    let &[wire] = qubits.as_slice() else {
        return None;
    };
    Some((op, wire, params))
}

fn fused_u(wire: usize, first: &[f64], second: &[f64]) -> Operation {
    let m = u_to_matrix(first[0], first[1], first[2]);
    let n = u_to_matrix(second[0], second[1], second[2]);
    let c00 = n[0][0] * m[0][0] + n[0][1] * m[1][0];
    let c01 = n[0][0] * m[0][1] + n[0][1] * m[1][1];
    let c10 = n[1][0] * m[0][0] + n[1][1] * m[1][0];
    let c11 = n[1][0] * m[0][1] + n[1][1] * m[1][1];
    let (theta, phi, lambda, _) = zyz_decomposition([[c00, c01], [c10, c11]]);
    Operation::Gate {
        name: GateType::U,
        qubits: vec![wire],
        params: vec![theta, phi, lambda],
    }
}

fn fuse_segment(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
    let mut dag = DAGCircuit::from(circuit);
    // Two single-wire U nodes connected by a dependency edge share that wire.
    let mut candidates: BTreeSet<_> = dag
        .graph
        .edge_references()
        .filter(|e| {
            single_wire_u(&dag.graph[e.source()]).is_some()
                && single_wire_u(&dag.graph[e.target()]).is_some()
        })
        .map(|e| e.id())
        .collect();

    // The first accepted edge in graph-index order determines both floating-point
    // grouping and the shared error budget. Reconsider earlier rejections after
    // each merge, since an endpoint's parameters may have changed.
    while let Some((edge, src, dst, replacement)) = candidates.iter().find_map(|&edge| {
        let (src, dst) = dag.graph.edge_endpoints(edge)?;
        let (first, wire, a) = single_wire_u(&dag.graph[src])?;
        let (second, _, b) = single_wire_u(&dag.graph[dst])?;
        let replacement = fused_u(wire, a, b);
        accept_rewrite(properties, &[first, second], Some(&replacement)).then_some((
            edge,
            src,
            dst,
            replacement,
        ))
    }) {
        // Remove both old edge IDs before StableGraph recycles one for the bypass.
        candidates.remove(&edge);
        let outgoing = dag
            .graph
            .edges(dst)
            .next()
            .expect("U gate has an output wire");
        candidates.remove(&outgoing.id());
        dag.graph[src] = DAGNode::Op(replacement);
        dag.remove_node(dst);
        let bypass = dag
            .graph
            .edges(src)
            .next()
            .expect("U gate has an output wire");
        if single_wire_u(&dag.graph[bypass.target()]).is_some() {
            candidates.insert(bypass.id());
        }
    }

    Circuit::from(&dag)
}

/// Splits `circuit` into segments separated by `Barrier` ops, runs `f` on each,
/// and re-assembles. Barriers are preserved.
fn run_in_segments<F: FnMut(&Circuit) -> Circuit>(circuit: &Circuit, mut f: F) -> Circuit {
    let mut result = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    result.custom_gates = circuit.custom_gates.clone();
    let mut current = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    current.custom_gates = circuit.custom_gates.clone();

    for op in &circuit.operations {
        if is_barrier(op) {
            let processed = f(&current);
            for p in processed.operations {
                result.add_op(p);
            }
            result.add_op(op.clone());
            current = Circuit::new(circuit.num_qubits, circuit.num_cbits);
            current.custom_gates = circuit.custom_gates.clone();
        } else {
            current.add_op(op.clone());
        }
    }
    let processed = f(&current);
    for p in processed.operations {
        result.add_op(p);
    }
    result
}

/// Cancels pairs of CX gates.
#[derive(Debug, Clone, Copy)]
pub struct CommutationCancellationPass;

impl Pass for CommutationCancellationPass {
    fn name(&self) -> &str {
        "CommutationCancellationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        _property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        run_in_segments(circuit, |seg| {
            let mut dag = DAGCircuit::from(seg);
            let mut progress = true;

            while progress {
                progress = false;
                let node_indices: Vec<_> = dag.graph.node_indices().collect();

                for &idx in &node_indices {
                    if dag.graph.node_weight(idx).is_none() {
                        continue;
                    }
                    if let DAGNode::Op(Operation::Gate {
                        name: GateType::CX,
                        qubits,
                        ..
                    }) = &dag.graph[idx]
                    {
                        let ctrl = qubits[0];
                        let target = qubits[1];
                        if let Some(cancel_idx) = find_commuting_cx(&dag, idx, ctrl, target) {
                            dag.remove_node(idx);
                            dag.remove_node(cancel_idx);
                            progress = true;
                            break;
                        }
                    }
                }
            }
            Circuit::from(&dag)
        })
    }
}

fn find_commuting_cx(
    dag: &DAGCircuit,
    start: NodeIndex,
    ctrl_wire: usize,
    target_wire: usize,
) -> Option<NodeIndex> {
    let mut current = start;
    let candidate_idx = loop {
        let next = walk_forward_on_wire(dag, current, ctrl_wire)?;
        match &dag.graph[next] {
            DAGNode::Op(Operation::Gate {
                name: GateType::CX,
                qubits,
                ..
            }) if qubits[0] == ctrl_wire && qubits[1] == target_wire => break next,
            DAGNode::Op(Operation::Gate {
                name: GateType::CX, ..
            }) => return None,
            DAGNode::Op(op) => {
                if !commutes_with_cx(op, ctrl_wire, target_wire) {
                    return None;
                }
            }
            _ => return None,
        }
        current = next;
    };

    current = start;
    loop {
        let next = walk_forward_on_wire(dag, current, target_wire)?;
        if next == candidate_idx {
            return Some(candidate_idx);
        }
        match &dag.graph[next] {
            DAGNode::Op(op) => {
                if !commutes_with_cx(op, ctrl_wire, target_wire) {
                    return None;
                }
            }
            _ => return None,
        }
        current = next;
    }
}

fn walk_forward_on_wire(dag: &DAGCircuit, current: NodeIndex, wire: usize) -> Option<NodeIndex> {
    for edge in dag
        .graph
        .edges_directed(current, petgraph::Direction::Outgoing)
    {
        if edge.weight().index == wire {
            return Some(edge.target());
        }
    }
    None
}

fn commutes_with_cx(op: &Operation, ctrl: usize, target: usize) -> bool {
    match op {
        Operation::Gate {
            name,
            qubits,
            params,
        } => {
            let involves_ctrl = qubits.contains(&ctrl);
            let involves_target = qubits.contains(&target);

            if !involves_ctrl && !involves_target {
                return true;
            }

            if qubits.len() > 1 {
                return false;
            }

            let q = qubits[0];
            if q == ctrl {
                match name {
                    GateType::Z
                    | GateType::S
                    | GateType::Sdg
                    | GateType::T
                    | GateType::Tdg
                    | GateType::RZ
                    | GateType::ID => true,
                    GateType::U => params.len() == 3 && params[0] == 0.0,
                    _ => false,
                }
            } else if q == target {
                match name {
                    GateType::X | GateType::RX | GateType::ID => true,
                    GateType::U if params.len() >= 3 => {
                        let phi = params[1];
                        let lambda = params[2];
                        let pi_2 = std::f64::consts::FRAC_PI_2;
                        phi == -pi_2 && lambda == pi_2
                    }
                    _ => false,
                }
            } else {
                true
            }
        }
        _ => false,
    }
}

/// Removes SWAP(a,b)…SWAP(a,b) pairs with no intervening ops on `{a,b}`.
///
/// O(N) via a single forward scan using a per-qubit "last swap index" map.
#[derive(Debug, Clone, Copy)]
pub struct SwapSimplificationPass;

impl Pass for SwapSimplificationPass {
    fn name(&self) -> &str {
        "SwapSimplificationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        _property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        run_in_segments(circuit, |seg| swap_simplify_segment(seg))
    }
}

fn swap_simplify_segment(circuit: &Circuit) -> Circuit {
    let n = circuit.operations.len();
    let mut alive = vec![true; n];
    // For each qubit, the index of the last pending SWAP that touches it.
    let mut pending_swap_by_qubit: HashMap<usize, usize> = HashMap::new();

    for i in 0..n {
        if !alive[i] {
            continue;
        }
        let op = &circuit.operations[i];
        match op {
            Operation::Gate {
                name: GateType::SWAP,
                qubits,
                ..
            } if qubits.len() == 2 => {
                let (a, b) = (qubits[0], qubits[1]);
                // Is there a pending swap on BOTH a and b pointing to the same earlier SWAP?
                let pa = pending_swap_by_qubit.get(&a).copied();
                let pb = pending_swap_by_qubit.get(&b).copied();
                if let (Some(pa), Some(pb)) = (pa, pb) {
                    if pa == pb {
                        if let Operation::Gate {
                            name: GateType::SWAP,
                            qubits: pq,
                            ..
                        } = &circuit.operations[pa]
                        {
                            if pq.len() == 2
                                && ((pq[0] == a && pq[1] == b) || (pq[0] == b && pq[1] == a))
                            {
                                // Cancel both.
                                alive[pa] = false;
                                alive[i] = false;
                                pending_swap_by_qubit.remove(&a);
                                pending_swap_by_qubit.remove(&b);
                                continue;
                            }
                        }
                    }
                }
                // Otherwise this SWAP becomes the new pending candidate on both wires.
                pending_swap_by_qubit.insert(a, i);
                pending_swap_by_qubit.insert(b, i);
            }
            _ => {
                // Any op that touches q invalidates the pending swap on q.
                let touched: Vec<usize> = match op {
                    Operation::Gate { qubits, .. } | Operation::Barrier { qubits } => {
                        qubits.clone()
                    }
                    Operation::Measure { qubit, .. } | Operation::Reset { qubit } => vec![*qubit],
                    Operation::Conditional { op, .. } => op.qubits().to_vec(),
                };
                for q in touched {
                    pending_swap_by_qubit.remove(&q);
                }
            }
        }
    }

    let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    out.custom_gates = circuit.custom_gates.clone();
    for (i, op) in circuit.operations.iter().enumerate() {
        if alive[i] {
            out.add_op(op.clone());
        }
    }
    out
}

fn involves_any(op: &Operation, qubits: &[usize]) -> bool {
    match op {
        Operation::Gate { qubits: oq, .. } => oq.iter().any(|q| qubits.contains(q)),
        Operation::Measure { qubit, .. } | Operation::Reset { qubit } => qubits.contains(qubit),
        Operation::Barrier { qubits: bq } => bq.iter().any(|q| qubits.contains(q)),
        Operation::Conditional { op, .. } => involves_any(op, qubits),
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ParameterSimplificationPass {
    /// Candidate threshold only. Every changed operation must also pass the
    /// local residual check and shared circuit allowance. Zero is exact-only.
    pub epsilon: f64,
}

impl Default for ParameterSimplificationPass {
    fn default() -> Self {
        Self { epsilon: 0.0 }
    }
}

impl Pass for ParameterSimplificationPass {
    fn name(&self) -> &str {
        "ParameterSimplificationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
        out.custom_gates = circuit.custom_gates.clone();
        let two_pi = 2.0 * std::f64::consts::PI;

        for op in &circuit.operations {
            match op {
                Operation::Gate {
                    name,
                    qubits,
                    params,
                } => {
                    let mut np = params.clone();
                    let mut keep = true;
                    if matches!(
                        name,
                        GateType::RX | GateType::RY | GateType::RZ | GateType::U
                    ) {
                        for p in &mut np {
                            // Preserve small negative angles. Adding 2pi can
                            // round a nonzero rotation onto the identity.
                            if p.abs() >= two_pi && p.is_finite() {
                                *p %= two_pi;
                            }
                        }
                        match name {
                            GateType::RX | GateType::RY | GateType::RZ => {
                                if let Some(theta) = np.first() {
                                    if theta.abs() <= self.epsilon {
                                        keep = false;
                                    }
                                }
                            }
                            GateType::U if np.len() >= 3 => {
                                let theta = np[0];
                                if theta.abs() <= self.epsilon {
                                    let phase_sum = (np[1] + np[2]) % two_pi;
                                    if phase_sum.abs() <= self.epsilon {
                                        keep = false;
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    let candidate = keep.then(|| Operation::Gate {
                        name: name.clone(),
                        qubits: qubits.clone(),
                        params: np,
                    });
                    if candidate.as_ref() == Some(op) {
                        out.add_op(op.clone());
                    } else if accept_rewrite(property_set, &[op], candidate.as_ref()) {
                        if let Some(candidate) = candidate {
                            out.add_op(candidate);
                        }
                    } else {
                        out.add_op(op.clone());
                    }
                }
                other => out.add_op(other.clone()),
            }
        }
        out
    }
}

#[derive(Debug, Clone, Copy)]
pub struct GateCrystallizationPass {
    /// Candidate threshold, never permission to discard an unchecked error.
    pub epsilon: f64,
}

impl Default for GateCrystallizationPass {
    fn default() -> Self {
        Self { epsilon: 0.0 }
    }
}

impl Pass for GateCrystallizationPass {
    fn name(&self) -> &str {
        "GateCrystallizationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
        out.custom_gates = circuit.custom_gates.clone();
        let pi = std::f64::consts::PI;

        for op in &circuit.operations {
            if let Operation::Gate {
                name,
                qubits,
                params,
            } = op
            {
                let mut new_name = name.clone();
                let mut new_params = params.clone();

                if params.len() == 1 {
                    let t = params[0];
                    let is_pi = (t - pi).abs() <= self.epsilon || (t + pi).abs() <= self.epsilon;
                    let is_pi2 = (t - pi / 2.0).abs() <= self.epsilon;
                    let is_mpi2 = (t + pi / 2.0).abs() <= self.epsilon;
                    let is_pi4 = (t - pi / 4.0).abs() <= self.epsilon;
                    let is_mpi4 = (t + pi / 4.0).abs() <= self.epsilon;

                    match name {
                        GateType::RX if is_pi => {
                            new_name = GateType::X;
                            new_params.clear();
                        }
                        GateType::RY if is_pi => {
                            new_name = GateType::Y;
                            new_params.clear();
                        }
                        GateType::RZ => {
                            if is_pi {
                                new_name = GateType::Z;
                                new_params.clear();
                            } else if is_pi2 {
                                new_name = GateType::S;
                                new_params.clear();
                            } else if is_mpi2 {
                                new_name = GateType::Sdg;
                                new_params.clear();
                            } else if is_pi4 {
                                new_name = GateType::T;
                                new_params.clear();
                            } else if is_mpi4 {
                                new_name = GateType::Tdg;
                                new_params.clear();
                            }
                        }
                        _ => {}
                    }
                } else if params.len() == 3 && name == &GateType::U {
                    let theta = params[0];
                    let phi = params[1];
                    let lambda = params[2];
                    if (theta - pi / 2.0).abs() <= self.epsilon
                        && phi.abs() <= self.epsilon
                        && (lambda - pi).abs() <= self.epsilon
                    {
                        new_name = GateType::H;
                        new_params.clear();
                    } else if theta.abs() <= self.epsilon && phi.abs() <= self.epsilon {
                        let is_pi = (lambda - pi).abs() <= self.epsilon
                            || (lambda + pi).abs() <= self.epsilon;
                        let is_pi2 = (lambda - pi / 2.0).abs() <= self.epsilon;
                        let is_mpi2 = (lambda + pi / 2.0).abs() <= self.epsilon;
                        let is_pi4 = (lambda - pi / 4.0).abs() <= self.epsilon;
                        let is_mpi4 = (lambda + pi / 4.0).abs() <= self.epsilon;
                        if is_pi {
                            new_name = GateType::Z;
                            new_params.clear();
                        } else if is_pi2 {
                            new_name = GateType::S;
                            new_params.clear();
                        } else if is_mpi2 {
                            new_name = GateType::Sdg;
                            new_params.clear();
                        } else if is_pi4 {
                            new_name = GateType::T;
                            new_params.clear();
                        } else if is_mpi4 {
                            new_name = GateType::Tdg;
                            new_params.clear();
                        } else {
                            new_name = GateType::RZ;
                            new_params = vec![lambda];
                        }
                    }
                }
                let candidate = Operation::Gate {
                    name: new_name,
                    qubits: qubits.clone(),
                    params: new_params,
                };
                if candidate == *op || accept_rewrite(property_set, &[op], Some(&candidate)) {
                    out.add_op(candidate);
                } else {
                    out.add_op(op.clone());
                }
            } else {
                out.add_op(op.clone());
            }
        }
        out
    }
}

#[derive(Debug, Clone, Copy)]
pub struct RotationMergePass;

impl Pass for RotationMergePass {
    fn name(&self) -> &str {
        "RotationMergePass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        run_in_segments(circuit, |seg| rotation_merge_segment(seg, property_set))
    }
}

fn rotation_merge_segment(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
    let mut dag = DAGCircuit::from(circuit);
    let mut candidates: BTreeSet<_> = dag
        .graph
        .edge_references()
        .filter(|edge| mergeable_rotations(&dag, edge.source(), edge.target()))
        .map(|edge| edge.id())
        .collect();

    // Keep both parallel edges for a controlled rotation. Starting at the
    // lowest surviving edge after every rewrite preserves arithmetic grouping
    // and repeats rejected numerical checks in their original order.
    while let Some((src, dst, replacement)) = candidates.iter().find_map(|&edge| {
        let (src, dst) = dag.graph.edge_endpoints(edge)?;
        checked_rotation_merge(&dag, src, dst, properties)
            .map(|replacement| (src, dst, replacement))
    }) {
        for edge in dag
            .graph
            .edges_directed(dst, petgraph::Direction::Incoming)
            .chain(dag.graph.edges(dst))
        {
            candidates.remove(&edge.id());
        }
        dag.graph[src] = DAGNode::Op(replacement);
        dag.remove_node(dst);

        // Both gates were consecutive on the same operands. Every bypass
        // therefore starts at src. Refresh all its outgoing edges in case an
        // existing parallel edge now satisfies the all-wire test.
        for edge in dag.graph.edges(src) {
            if mergeable_rotations(&dag, src, edge.target()) {
                candidates.insert(edge.id());
            }
        }
    }
    Circuit::from(&dag)
}

fn mergeable_rotations(dag: &DAGCircuit, src: NodeIndex, dst: NodeIndex) -> bool {
    let (
        DAGNode::Op(Operation::Gate { name, qubits, .. }),
        DAGNode::Op(Operation::Gate {
            name: next_name,
            qubits: next_wires,
            ..
        }),
    ) = (&dag.graph[src], &dag.graph[dst])
    else {
        return false;
    };
    let arity = match name {
        GateType::RX | GateType::RY | GateType::RZ => 1,
        GateType::CRX | GateType::CRY | GateType::CRZ => 2,
        _ => return false,
    };
    // A controlled rotation may have an edge on one operand while its
    // other operand has an intervening, noncommuting operation.
    name == next_name
        && qubits == next_wires
        && qubits.len() == arity
        && is_strictly_adjacent(dag, src, dst, qubits)
}

fn checked_rotation_merge(
    dag: &DAGCircuit,
    src: NodeIndex,
    dst: NodeIndex,
    properties: &mut PropertySet,
) -> Option<Operation> {
    let (
        DAGNode::Op(
            first @ Operation::Gate {
                name,
                qubits,
                params,
            },
        ),
        DAGNode::Op(second @ Operation::Gate { params: next, .. }),
    ) = (&dag.graph[src], &dag.graph[dst])
    else {
        return None;
    };
    let theta = params[0] + next[0];
    if !theta.is_finite() {
        return None;
    }
    let replacement = Operation::Gate {
        name: name.clone(),
        qubits: qubits.clone(),
        params: vec![theta],
    };
    accept_rewrite(properties, &[first, second], Some(&replacement)).then_some(replacement)
}

#[derive(Debug, Clone, Copy)]
pub struct CrossConjugationPass;

impl Pass for CrossConjugationPass {
    fn name(&self) -> &str {
        "CrossConjugationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        _property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        run_in_segments(circuit, cross_conjugation_segment)
    }
}

fn cross_conjugation_segment(circuit: &Circuit) -> Circuit {
    let mut out = Circuit::new(circuit.num_qubits, circuit.num_cbits);
    out.custom_gates = circuit.custom_gates.clone();
    let mut skip = std::collections::HashSet::new();

    for i in 0..circuit.operations.len() {
        if skip.contains(&i) {
            continue;
        }
        let op = &circuit.operations[i];
        let mut matched = false;
        if let Operation::Gate {
            name: GateType::H,
            qubits: h1,
            ..
        } = op
        {
            let q = h1[0];
            let mut j = i + 1;
            while j < circuit.operations.len() {
                let next = &circuit.operations[j];
                if involves_any(next, &[q]) {
                    if let Operation::Gate {
                        name: GateType::RZ,
                        params,
                        ..
                    } = next
                    {
                        let mut k = j + 1;
                        while k < circuit.operations.len() {
                            let fin = &circuit.operations[k];
                            if involves_any(fin, &[q]) {
                                if let Operation::Gate {
                                    name: GateType::H, ..
                                } = fin
                                {
                                    skip.insert(j);
                                    skip.insert(k);
                                    out.add_op(Operation::Gate {
                                        name: GateType::RX,
                                        qubits: vec![q],
                                        params: params.clone(),
                                    });
                                    matched = true;
                                }
                                break;
                            }
                            k += 1;
                        }
                    }
                    break;
                }
                j += 1;
            }
        }
        if !matched {
            out.add_op(op.clone());
        }
    }
    out
}

#[derive(Debug, Clone, Copy)]
pub struct InverseCancellationPass;

impl Pass for InverseCancellationPass {
    fn name(&self) -> &str {
        "InverseCancellationPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        run_in_segments(circuit, |seg| inverse_cancel_segment(seg, property_set))
    }
}

fn inverse_cancel_segment(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
    let mut dag = DAGCircuit::from(circuit);
    let mut candidates: BTreeSet<_> = dag
        .graph
        .edge_references()
        .filter(|e| is_inverse_candidate(&dag, e.source(), e.target()))
        .map(|e| e.id())
        .collect();

    // Retain each parallel edge and restart in edge-index order. A failed
    // numerical test is observable in the ledger on each visit.
    while let Some((src, dst)) = candidates.iter().find_map(|&edge| {
        let (src, dst) = dag.graph.edge_endpoints(edge)?;
        let (DAGNode::Op(first), DAGNode::Op(second)) = (&dag.graph[src], &dag.graph[dst]) else {
            return None;
        };
        if matches!(first, Operation::Gate { params, .. } if !params.is_empty())
            && !accept_rewrite(properties, &[first, second], None)
        {
            return None;
        }
        Some((src, dst))
    }) {
        // Both gates touch the same wires and are adjacent on all of them.
        // Every bypass therefore starts at an incoming neighbor of src.
        let predecessors: Vec<_> = dag
            .graph
            .neighbors_directed(src, petgraph::Direction::Incoming)
            .collect();
        // Remove obsolete IDs before StableGraph recycles them for bypasses.
        for node in [src, dst] {
            for edge in dag
                .graph
                .edges_directed(node, petgraph::Direction::Incoming)
                .chain(dag.graph.edges(node))
            {
                candidates.remove(&edge.id());
            }
        }
        dag.remove_node(src);
        dag.remove_node(dst);

        // Check all outgoing edges here. A fresh bypass may make an *older*
        // parallel edge strictly adjacent on its last outstanding operand.
        for pred in predecessors {
            for edge in dag.graph.edges(pred) {
                if is_inverse_candidate(&dag, pred, edge.target()) {
                    candidates.insert(edge.id());
                }
            }
        }
    }
    Circuit::from(&dag)
}

fn is_inverse_candidate(dag: &DAGCircuit, src: NodeIndex, dst: NodeIndex) -> bool {
    let (DAGNode::Op(first), DAGNode::Op(second)) = (&dag.graph[src], &dag.graph[dst]) else {
        return false;
    };
    // are_inverses requires identical ordered operands.
    are_inverses(first, second) && is_strictly_adjacent(dag, src, dst, first.qubits())
}

fn is_strictly_adjacent(
    dag: &DAGCircuit,
    src: NodeIndex,
    dst: NodeIndex,
    qubits: &[usize],
) -> bool {
    for &q in qubits {
        let mut found = false;
        for edge in dag.graph.edges_directed(src, petgraph::Direction::Outgoing) {
            if edge.target() == dst && edge.weight().index == q {
                found = true;
                break;
            }
        }
        if !found {
            return false;
        }
    }
    true
}

fn are_inverses(op1: &Operation, op2: &Operation) -> bool {
    match (op1, op2) {
        (
            Operation::Gate {
                name: n1,
                qubits: q1,
                params: p1,
            },
            Operation::Gate {
                name: n2,
                qubits: q2,
                params: p2,
            },
        ) => {
            if q1 != q2 {
                return false;
            }
            match (n1, n2) {
                (GateType::H, GateType::H)
                | (GateType::X, GateType::X)
                | (GateType::Y, GateType::Y)
                | (GateType::Z, GateType::Z)
                | (GateType::CX, GateType::CX)
                | (GateType::CZ, GateType::CZ)
                | (GateType::CY, GateType::CY)
                | (GateType::CH, GateType::CH)
                | (GateType::CCX, GateType::CCX)
                | (GateType::SWAP, GateType::SWAP)
                | (GateType::S, GateType::Sdg)
                | (GateType::Sdg, GateType::S)
                | (GateType::T, GateType::Tdg)
                | (GateType::Tdg, GateType::T) => true,
                (GateType::RX, GateType::RX)
                | (GateType::RY, GateType::RY)
                | (GateType::RZ, GateType::RZ) => {
                    rotation_angles_cancel(p1, p2, 2.0 * std::f64::consts::PI)
                }
                (GateType::CRX, GateType::CRX)
                | (GateType::CRY, GateType::CRY)
                | (GateType::CRZ, GateType::CRZ) => {
                    // R(2π)=-I is a global phase only for an uncontrolled
                    // rotation. Controlling it yields Z on the control wire.
                    rotation_angles_cancel(p1, p2, 4.0 * std::f64::consts::PI)
                }
                _ => false,
            }
        }
        _ => false,
    }
}

fn rotation_angles_cancel(first: &[f64], second: &[f64], period: f64) -> bool {
    let ([a], [b]) = (first, second) else {
        return false;
    };
    let sum = a + b;
    if !sum.is_finite() {
        return false;
    }
    let remainder = sum.rem_euclid(period);
    remainder == 0.0
}

/// Choose between the two exact three-CX decompositions of each SWAP.
/// A neighboring CX on the same two wires cancels the matching endpoint CX.
/// This is a local algebraic rewrite, not numerical two-qubit synthesis.
#[derive(Debug, Clone, Copy)]
pub struct OrientSwapDecompositionPass;

impl Pass for OrientSwapDecompositionPass {
    fn name(&self) -> &str {
        "OrientSwapDecompositionPass"
    }
    fn run(&self, circuit: &Circuit, _: &mut PropertySet) -> Circuit {
        let mut preference = vec![[0usize; 2]; circuit.operations.len()];
        for reverse in [false, true] {
            let mut nearest = vec![None; circuit.num_qubits];
            for offset in 0..circuit.operations.len() {
                let i = if reverse {
                    circuit.operations.len() - 1 - offset
                } else {
                    offset
                };
                if let Operation::Gate { name, qubits, .. } = &circuit.operations[i] {
                    if matches!(name, GateType::SWAP) && qubits.len() == 2 {
                        let [a, b] = [qubits[0], qubits[1]];
                        if let (Some(left), Some(right)) = (nearest[a], nearest[b]) {
                            if left == right {
                                if let Operation::Gate {
                                    name: GateType::CX,
                                    qubits: previous,
                                    ..
                                } = &circuit.operations[left]
                                {
                                    if previous == qubits {
                                        preference[i][0] += 1;
                                    } else if previous[0] == b && previous[1] == a {
                                        preference[i][1] += 1;
                                    }
                                }
                            }
                        }
                    }
                    for &q in qubits {
                        nearest[q] = Some(i);
                    }
                } else {
                    // Do not expose a cancellation across a scheduling or
                    // nonunitary boundary, even on disjoint wires.
                    nearest.fill(None);
                }
            }
        }
        let mut output = circuit.clone();
        for (i, operation) in output.operations.iter_mut().enumerate() {
            if preference[i][1] > preference[i][0] {
                if let Operation::Gate {
                    name: GateType::SWAP,
                    qubits,
                    ..
                } = operation
                {
                    qubits.swap(0, 1);
                }
            }
        }
        output
    }
}

/// Absorb logical SWAPs by relabeling subsequent gates before routing.
///
/// `p[l]` is the virtual wire carrying the state at source wire `l`. A SWAP
/// exchanges two entries of `p`; subsequent operands are replaced by `p[q]`.
/// This is exact for arbitrary inputs, including noncommuting suffix gates.
/// After routing, output logical wire `l` is read at the routed location of
/// `p[l]`. Barriers keep their position and have their operands relabeled too.
/// The public pipeline separates terminal readout before invoking this pass;
/// direct calls with nonunitary/conditional operations are left unchanged.
#[derive(Debug, Clone, Copy)]
pub struct ExtractOutputPermutationPass;

impl Pass for ExtractOutputPermutationPass {
    fn name(&self) -> &str {
        "ExtractOutputPermutationPass"
    }
    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        self.extract(circuit.clone(), properties)
    }

    fn try_run_owned(
        &self,
        circuit: Circuit,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        Ok(self.extract(circuit, properties))
    }
}

impl ExtractOutputPermutationPass {
    fn extract(&self, mut circuit: Circuit, properties: &mut PropertySet) -> Circuit {
        properties.remove::<Vec<usize>>("logical_output_permutation");
        if crate::transpiler::validate_circuit_structure(&circuit).is_err()
            || circuit
                .operations
                .iter()
                .any(|op| !matches!(op, Operation::Gate { .. } | Operation::Barrier { .. }))
        {
            return circuit;
        }
        let mut permutation: Vec<usize> = (0..circuit.num_qubits).collect();
        let mut absorbed = false;
        circuit.operations.retain_mut(|op| {
            match op {
                Operation::Gate {
                    name: GateType::SWAP,
                    qubits,
                    ..
                } => {
                    permutation.swap(qubits[0], qubits[1]);
                    absorbed = true;
                    return false;
                }
                Operation::Gate { qubits, .. } | Operation::Barrier { qubits } => {
                    for q in qubits {
                        *q = permutation[*q];
                    }
                }
                _ => unreachable!("nonunitary operations were excluded above"),
            }
            true
        });
        if absorbed {
            properties.insert("logical_output_permutation", permutation);
        }
        circuit
    }
}

/// Absorb newly introduced SWAPs after an earlier extraction, preserving its
/// output-wire contract. If the old logical output `l` is on wire `p1[l]`,
/// and this extraction moves wire `q` to `p2[q]`, the composed map is `p2[p1[l]]`.
#[derive(Debug, Clone, Copy)]
pub struct ComposeOutputPermutationPass;

impl Pass for ComposeOutputPermutationPass {
    fn name(&self) -> &str {
        "ComposeOutputPermutationPass"
    }
    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        self.compose(circuit.clone(), properties)
    }

    fn try_run_owned(
        &self,
        circuit: Circuit,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        Ok(self.compose(circuit, properties))
    }
}

impl ComposeOutputPermutationPass {
    fn compose(&self, circuit: Circuit, properties: &mut PropertySet) -> Circuit {
        if let Some(previous) = properties.get::<Vec<usize>>("logical_output_permutation") {
            // Fail closed for malformed metadata before consuming the circuit.
            let mut sorted = previous.clone();
            sorted.sort_unstable();
            if sorted.iter().copied().ne(0..circuit.num_qubits) {
                return circuit;
            }
        }
        let mut fresh = PropertySet::new();
        let output = ExtractOutputPermutationPass.extract(circuit, &mut fresh);
        if let Some(next) = fresh.remove::<Vec<usize>>("logical_output_permutation") {
            let composed = if let Some(previous) =
                properties.get::<Vec<usize>>("logical_output_permutation")
            {
                previous.iter().map(|&q| next[q]).collect()
            } else {
                *next
            };
            properties.insert("logical_output_permutation", composed);
        }
        output
    }
}

/// Compose an extracted logical permutation with the physical output mapping.
#[derive(Debug, Clone, Copy)]
pub struct ApplyOutputPermutationPass;

impl Pass for ApplyOutputPermutationPass {
    fn name(&self) -> &str {
        "ApplyOutputPermutationPass"
    }
    fn run(&self, circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        self.apply(properties);
        circuit.clone()
    }

    fn try_run_owned(
        &self,
        circuit: Circuit,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        self.apply(properties);
        Ok(circuit)
    }
}

impl ApplyOutputPermutationPass {
    fn apply(&self, properties: &mut PropertySet) {
        if let (Some(permutation), Some(layout)) = (
            properties.remove::<Vec<usize>>("logical_output_permutation"),
            properties.get::<Vec<usize>>("final_layout"),
        ) {
            let composed: Vec<usize> = permutation.iter().map(|&q| layout[q]).collect();
            properties.insert("final_layout", composed);
        }
    }
}

/// Elides trailing `SWAP` gates by folding them into the output layout.
///
/// A `SWAP` whose two qubits carry no subsequent gate merely permutes the
/// output wires; by the permutation-aware equivalence of the verification
/// harness, it need not be realised in gates at all. This pass removes every
/// such trailing `SWAP` and composes its permutation into the `"final_layout"`
/// property, so that downstream measurement (and the verifier) read the output
/// from the correct physical wires. On the QFT this eliminates the entire
/// bit-reversal `SWAP` network at zero gate cost, matching the virtual-
/// permutation optimisation performed by Qiskit and t|ket>.
///
/// Intended to run *after* routing (which establishes `"final_layout"`) and
/// *before* basis decomposition (while SWAPs are still `SWAP` gates). A no-op
/// when no trailing `SWAP` is present.
#[derive(Debug, Clone, Copy)]
pub struct TrailingSwapElisionPass;

impl Pass for TrailingSwapElisionPass {
    fn name(&self) -> &str {
        "TrailingSwapElisionPass"
    }

    fn run(
        &self,
        circuit: &Circuit,
        property_set: &mut crate::transpiler::property_set::PropertySet,
    ) -> Circuit {
        self.elide(circuit.clone(), property_set)
    }

    fn try_run_owned(
        &self,
        circuit: Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        Ok(self.elide(circuit, property_set))
    }
}

impl TrailingSwapElisionPass {
    fn elide(&self, mut circuit: Circuit, property_set: &mut PropertySet) -> Circuit {
        let n = circuit.num_qubits;
        let ops = &circuit.operations;
        // Mark trailing-elidable SWAPs: both qubits untouched by any later op.
        let mut used = vec![false; n];
        let mut elide = vec![false; ops.len()];
        for i in (0..ops.len()).rev() {
            match &ops[i] {
                Operation::Gate { name, qubits, .. }
                    if matches!(name, GateType::SWAP)
                        && qubits.len() == 2
                        && qubits[0] < n
                        && qubits[1] < n
                        && !used[qubits[0]]
                        && !used[qubits[1]] =>
                {
                    // Elidable: leave both qubits free so earlier SWAPs on them
                    // remain elidable too.
                    elide[i] = true;
                }
                Operation::Gate { qubits, .. } => {
                    for &q in qubits {
                        if q < n {
                            used[q] = true;
                        }
                    }
                }
                // Conservatively treat any non-gate op (measure/reset/barrier)
                // as touching every wire, so no SWAP before it is elided.
                _ => used.iter_mut().for_each(|u| *u = true),
            }
        }
        if !elide.iter().any(|&e| e) {
            return circuit;
        }

        // Net permutation of the elided swap network (circuit order):
        // pos[v] = final wire of the value originating on wire v.
        let mut pos: Vec<usize> = (0..n).collect();
        for (i, op) in ops.iter().enumerate() {
            if elide[i] {
                if let Operation::Gate { qubits, .. } = op {
                    let (a, b) = (qubits[0], qubits[1]);
                    for v in pos.iter_mut() {
                        if *v == a {
                            *v = b;
                        } else if *v == b {
                            *v = a;
                        }
                    }
                }
            }
        }
        // final_layout_elided[l] = pos^{-1}(final_layout_full[l]).
        let mut inv_pos = vec![0usize; n];
        for (v, &p) in pos.iter().enumerate() {
            inv_pos[p] = v;
        }
        let full_fl: Vec<usize> = property_set
            .get::<Vec<usize>>("final_layout")
            .cloned()
            .unwrap_or_else(|| (0..n).collect());
        let new_fl: Vec<usize> = full_fl.iter().map(|&p| inv_pos[p]).collect();
        property_set.insert("final_layout", new_fl);

        let mut decisions = elide.into_iter();
        circuit
            .operations
            .retain(|_| !decisions.next().expect("one decision per operation"));
        circuit
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transpiler::property_set::PropertySet;

    fn gate(name: GateType, qubits: Vec<usize>) -> Operation {
        Operation::Gate {
            name,
            qubits,
            params: vec![],
        }
    }

    #[test]
    fn rotation_index_matches_full_scan_and_numerical_ledger() {
        use crate::transpiler::numerical_policy::{
            snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };

        // Use the same local gate checks but the original edge traversal.
        fn full_scan(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
            let mut dag = DAGCircuit::from(circuit);
            loop {
                let next = dag.graph.edge_indices().find_map(|edge| {
                    let (src, dst) = dag.graph.edge_endpoints(edge)?;
                    if !mergeable_rotations(&dag, src, dst) {
                        return None;
                    }
                    checked_rotation_merge(&dag, src, dst, properties)
                        .map(|replacement| (src, dst, replacement))
                });
                let Some((src, dst, replacement)) = next else {
                    break;
                };
                dag.graph[src] = DAGNode::Op(replacement);
                dag.remove_node(dst);
            }
            Circuit::from(&dag)
        }

        let rotation = |name, wires: &[usize], theta| Operation::Gate {
            name,
            qubits: wires.to_vec(),
            params: vec![theta],
        };
        let mut circuit = Circuit::new(5, 1);
        for op in [
            rotation(GateType::CRZ, &[0, 1], 0.11),
            rotation(GateType::RX, &[2], 0.17),
            rotation(GateType::CRZ, &[0, 1], 0.53),
            rotation(GateType::RX, &[2], -0.29),
            rotation(GateType::CRZ, &[0, 1], -0.23),
            rotation(GateType::RX, &[2], 0.61),
            rotation(GateType::CRZ, &[1, 0], 0.37),
            gate(GateType::H, vec![1]),
            rotation(GateType::CRZ, &[1, 0], 0.43),
            rotation(GateType::RY, &[3], f64::MAX),
            rotation(GateType::RY, &[3], f64::MAX),
            rotation(GateType::CRY, &[4, 3], 0.31),
            Operation::Reset { qubit: 3 },
            rotation(GateType::CRY, &[4, 3], 0.71),
            Operation::Measure { qubit: 4, cbit: 0 },
            rotation(GateType::CRY, &[4, 3], 0.47),
            Operation::Barrier { qubits: vec![3, 4] },
            rotation(GateType::CRY, &[4, 3], 0.83),
            rotation(GateType::CRY, &[4, 3], -0.57),
        ] {
            circuit.add_op(op);
        }

        for charged_error in [0.0, CIRCUIT_ERROR_ALLOWANCE] {
            let mut old = PropertySet::new();
            let mut new = PropertySet::new();
            for properties in [&mut old, &mut new] {
                properties.insert(
                    "numerical_budget",
                    NumericalBudget {
                        charged_error,
                        ..Default::default()
                    },
                );
            }
            let expected = run_in_segments(&circuit, |segment| full_scan(segment, &mut old));
            let actual = RotationMergePass.run(&circuit, &mut new);
            assert_eq!(actual, expected);
            assert_eq!(snapshot(&new), snapshot(&old));
            if charged_error == 0.0 {
                assert_eq!(snapshot(&new).accepted, 5);
            } else {
                // Six controlled-rotation edges and two single-wire edges
                // reach the numerical check even with an exhausted budget.
                assert_eq!(snapshot(&new).rejected, 8);
            }
        }
    }

    // Reference traversal from before inverse candidates were indexed.
    fn inverse_by_full_scan(circuit: &Circuit, properties: &mut PropertySet) -> Circuit {
        let mut dag = DAGCircuit::from(circuit);
        loop {
            let pair = dag.graph.edge_indices().find_map(|edge| {
                let (src, dst) = dag.graph.edge_endpoints(edge)?;
                let (DAGNode::Op(a), DAGNode::Op(b)) = (&dag.graph[src], &dag.graph[dst]) else {
                    return None;
                };
                if !are_inverses(a, b) {
                    return None;
                }
                let shared: Vec<_> = a
                    .qubits()
                    .iter()
                    .copied()
                    .filter(|q| b.qubits().contains(q))
                    .collect();
                if !is_strictly_adjacent(&dag, src, dst, &shared) {
                    return None;
                }
                if matches!(a, Operation::Gate { params, .. } if !params.is_empty())
                    && !accept_rewrite(properties, &[a, b], None)
                {
                    return None;
                }
                Some((src, dst))
            });
            let Some((src, dst)) = pair else { break };
            dag.remove_node(src);
            dag.remove_node(dst);
        }
        Circuit::from(&dag)
    }

    #[test]
    fn inverse_index_matches_scan_with_recycled_edges_fences_and_repeated_rejections() {
        use crate::transpiler::numerical_policy::{
            snapshot, NumericalBudget, CIRCUIT_ERROR_ALLOWANCE,
        };
        let mut circuit = Circuit::new(5, 1);
        for theta in [0.375, -0.375] {
            circuit.add_op(Operation::Gate {
                name: GateType::CRZ,
                qubits: vec![3, 4],
                params: vec![theta],
            });
        }
        // Removing H/H enables CX/CX on a second wire. Only after removing
        // those can CCX/CCX be cancelled on all three wires.
        for (name, wires) in [
            (GateType::CCX, vec![0, 1, 2]),
            (GateType::CX, vec![0, 1]),
            (GateType::H, vec![1]),
            (GateType::H, vec![1]),
            (GateType::CX, vec![0, 1]),
            (GateType::CCX, vec![0, 1, 2]),
            (GateType::X, vec![1]),
            (GateType::X, vec![1]),
            (GateType::X, vec![1]),
        ] {
            circuit.add_op(gate(name, wires));
        }
        circuit.add_op(Operation::Barrier { qubits: vec![1] });
        circuit.add_op(gate(GateType::X, vec![1]));
        circuit.add_op(gate(GateType::CX, vec![0, 2]));
        circuit.add_op(Operation::Measure { qubit: 2, cbit: 0 });
        circuit.add_op(gate(GateType::CX, vec![0, 2]));
        circuit.add_op(gate(GateType::H, vec![4]));
        circuit.add_op(Operation::Reset { qubit: 4 });
        circuit.add_op(gate(GateType::H, vec![4]));

        for charged_error in [0.0, CIRCUIT_ERROR_ALLOWANCE] {
            let mut old = PropertySet::new();
            let mut new = PropertySet::new();
            for p in [&mut old, &mut new] {
                p.insert(
                    "numerical_budget",
                    NumericalBudget {
                        charged_error,
                        ..Default::default()
                    },
                );
            }
            let expected = run_in_segments(&circuit, |seg| inverse_by_full_scan(seg, &mut old));
            let actual = InverseCancellationPass.run(&circuit, &mut new);
            assert_eq!(actual, expected);
            assert_eq!(snapshot(&old), snapshot(&new));
            assert_eq!(
                actual.operations.len(),
                if charged_error == 0.0 { 9 } else { 11 }
            );
            if charged_error > 0.0 {
                // Two parallel CRZ edges are revisited after structural cancellations.
                assert!(snapshot(&new).rejected > 2);
            }
        }
    }

    #[test]
    fn test_trailing_swap_elision_folds_into_layout() {
        // H q0; CX q0,q1; SWAP q0,q1  -- the SWAP is trailing.
        let mut c = Circuit::new(2, 0);
        c.add_op(gate(GateType::H, vec![0]));
        c.add_op(gate(GateType::CX, vec![0, 1]));
        c.add_op(gate(GateType::SWAP, vec![0, 1]));
        let mut ps = PropertySet::new();
        ps.insert("final_layout", vec![0usize, 1]); // identity input layout
        let out = TrailingSwapElisionPass.run(&c, &mut ps);
        // SWAP removed; two gates remain.
        assert_eq!(out.operations.len(), 2);
        assert!(!out.operations.iter().any(|op| matches!(
            op,
            Operation::Gate {
                name: GateType::SWAP,
                ..
            }
        )));
        let fl = ps.get::<Vec<usize>>("final_layout").unwrap().clone();
        assert_eq!(fl, vec![1, 0], "output permutation must record the swap");
        // The elided circuit + recorded layout must equal the original.
        let fid = crate::simulator::equivalence_by_sampling_with_layout(
            &c,
            &out,
            &[0, 1],
            &fl,
            4,
            0xBEEF,
        )
        .unwrap();
        assert!(
            (fid - 1.0).abs() < 1e-9,
            "elision must preserve semantics, got {fid}"
        );
    }

    #[test]
    fn test_trailing_swap_elision_noop_when_swap_not_trailing() {
        // SWAP followed by a gate on one of its qubits is NOT elidable.
        let mut c = Circuit::new(2, 0);
        c.add_op(gate(GateType::SWAP, vec![0, 1]));
        c.add_op(gate(GateType::H, vec![0]));
        let mut ps = PropertySet::new();
        let out = TrailingSwapElisionPass.run(&c, &mut ps);
        assert_eq!(out.operations, c.operations);
    }
    use std::f64::consts::PI;

    fn new_props() -> crate::transpiler::property_set::PropertySet {
        crate::transpiler::property_set::PropertySet::new()
    }

    #[test]
    fn test_gate_fusion_simple() {
        let mut c = Circuit::new(1, 0);
        c.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![PI / 2.0, 0.0, PI],
        });
        c.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![PI / 2.0, 0.0, PI],
        });
        let r = GateFusionPass.run(&c, &mut new_props());
        assert_eq!(r.operations.len(), 1);
    }

    #[test]
    fn test_cx_cancellation() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        let r = CommutationCancellationPass.run(&c, &mut new_props());
        assert_eq!(r.operations.len(), 0);
    }

    #[test]
    fn test_barrier_stops_fusion() {
        let mut c = Circuit::new(1, 0);
        c.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![PI / 2.0, 0.0, PI],
        });
        c.add_op(Operation::Barrier { qubits: vec![0] });
        c.add_op(Operation::Gate {
            name: GateType::U,
            qubits: vec![0],
            params: vec![PI / 2.0, 0.0, PI],
        });
        let r = GateFusionPass.run(&c, &mut new_props());
        // Still 2 U gates + 1 barrier (no fusion across barrier).
        assert_eq!(r.operations.len(), 3);
    }

    #[test]
    fn test_swap_cancellation_simple() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        let r = SwapSimplificationPass.run(&c, &mut new_props());
        assert_eq!(r.operations.len(), 0);
    }

    #[test]
    fn test_swap_stops_on_touching_op() {
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::X,
            qubits: vec![0],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::SWAP,
            qubits: vec![0, 1],
            params: vec![],
        });
        let r = SwapSimplificationPass.run(&c, &mut new_props());
        assert_eq!(r.operations.len(), 3);
    }

    #[test]
    fn test_parameter_simplification_drops_zero_rx() {
        let mut c = Circuit::new(1, 0);
        c.add_op(Operation::Gate {
            name: GateType::RX,
            qubits: vec![0],
            params: vec![0.0],
        });
        let out = ParameterSimplificationPass::default().run(&c, &mut new_props());
        assert_eq!(out.operations.len(), 0);
    }
}
