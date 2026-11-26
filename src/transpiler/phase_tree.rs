//! Fixed-placement synthesis of growing controlled-phase stars on a coupling tree.

use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};

fn local_wire(op: &Operation) -> Option<usize> {
    if let Operation::Gate { qubits, .. } = op {
        if let &[q] = qubits.as_slice() {
            return Some(q);
        }
    }
    None
}

fn is_cu1(op: &Operation) -> bool {
    matches!(
        op,
        Operation::Gate {
            name: GateType::CU1,
            ..
        }
    )
}

/// Return a root-first tree containing every active vertex. In the second search,
/// unrequested qubits may act as dirty intermediates. Unrelated branches are pruned.
pub(super) fn connecting_tree(
    neighbors: &[Vec<usize>],
    root: usize,
    active: &[bool],
) -> Option<Vec<(usize, usize)>> {
    for allow_intermediates in [false, true] {
        let mut parent = vec![None; neighbors.len()];
        let mut queue = vec![root];
        parent[root] = Some(root);
        let mut cursor = 0;
        while cursor < queue.len() {
            let u = queue[cursor];
            for &v in &neighbors[u] {
                if parent[v].is_none() && (active[v] || allow_intermediates) {
                    parent[v] = Some(u);
                    queue.push(v);
                }
            }
            cursor += 1;
        }
        if active
            .iter()
            .enumerate()
            .any(|(v, &yes)| yes && parent[v].is_none())
        {
            continue;
        }
        let mut keep = active.to_vec();
        let mut edges = Vec::new();
        for &v in queue[1..].iter().rev() {
            if keep[v] {
                let u = parent[v]?;
                keep[u] = true;
                edges.push((u, v));
            }
        }
        edges.reverse();
        return Some(edges);
    }
    None
}

/// Grow the root's active component, joining the nearest remaining component
/// by its shortest connector. Charge each breadth-first search to the shared
/// per-circuit budget. The caller keeps the previous tree on exhaustion or ties.
pub(super) fn component_tree(
    neighbors: &[Vec<usize>],
    root: usize,
    active: &[bool],
    searches_left: &mut usize,
) -> Option<Vec<(usize, usize)>> {
    let mut kept = vec![false; neighbors.len()];
    kept[root] = true;
    loop {
        *searches_left = searches_left.checked_sub(1)?;
        let mut queue: Vec<_> = (0..kept.len()).filter(|&q| kept[q]).collect();
        let mut cursor = 0;
        while cursor < queue.len() {
            for &v in &neighbors[queue[cursor]] {
                if active[v] && !kept[v] {
                    kept[v] = true;
                    queue.push(v);
                }
            }
            cursor += 1;
        }
        if active.iter().zip(&kept).all(|(&a, &k)| !a || k) {
            *searches_left = searches_left.checked_sub(1)?;
            return connecting_tree(neighbors, root, &kept);
        }

        *searches_left = searches_left.checked_sub(1)?;
        queue.clear();
        let mut parent = vec![None; kept.len()];
        for (q, &included) in kept.iter().enumerate() {
            if included {
                queue.push(q);
                parent[q] = Some(q);
            }
        }
        cursor = 0;
        let mut end = 'search: loop {
            let &u = queue.get(cursor)?;
            cursor += 1;
            for &v in &neighbors[u] {
                if parent[v].is_none() {
                    parent[v] = Some(u);
                    if active[v] {
                        break 'search v;
                    }
                    queue.push(v);
                }
            }
        };
        while !kept[end] {
            kept[end] = true;
            end = parent[end]?;
        }
    }
}

pub(super) fn tree_cx_count(tree: &[(usize, usize)], pivot: usize) -> usize {
    2 * (tree.len() + tree.iter().filter(|&&(parent, _)| parent != pivot).count())
}

fn phase(q: usize, angle: f64) -> Operation {
    Operation::Gate {
        name: GateType::U,
        qubits: vec![q],
        params: vec![0.0, 0.0, angle],
    }
}

fn cx((a, b): (usize, usize)) -> Operation {
    Operation::Gate {
        name: GateType::CX,
        qubits: vec![a, b],
        params: vec![],
    }
}

pub(super) fn emit_star(
    out: &mut Circuit,
    pivot: usize,
    phases: &[(usize, f64)],
    tree: &[(usize, usize)],
) -> usize {
    for &(partner, half) in phases {
        out.add_op(phase(pivot, half));
        out.add_op(phase(partner, half));
    }
    // Bottom-up preconditioning cancels every intermediate vertex's unknown
    // bit during the top-down fanout. The root never changes. At the center
    // of the sequence each tree vertex holds its original bit XOR the root.
    let nonroot = |edge: &&(usize, usize)| edge.0 != pivot;
    let fanout: Vec<_> = tree
        .iter()
        .rev()
        .filter(nonroot)
        .chain(tree.iter())
        .copied()
        .collect();
    out.operations.extend(fanout.iter().copied().map(cx));
    for &(partner, half) in phases {
        // s[p + t - (p XOR t)] = 2 s p t, without a discarded global phase.
        out.add_op(phase(partner, -half));
    }
    out.operations.extend(fanout.iter().rev().copied().map(cx));
    fanout.len() * 2
}

/// Try the fixed identity placement. The caller selects the U/CX hardware
/// configuration and must preserve this placement at both endpoints.
pub(super) fn try_route(circuit: &Circuit, backend: &Backend) -> Option<Circuit> {
    try_route_with_budget(circuit, backend, &mut None)
}

/// Multiple placements of the same logical input share the existing cap on
/// discretionary connector searches. Basic trees keep their original priority.
pub(super) fn try_route_with_budget(
    circuit: &Circuit,
    backend: &Backend,
    remaining_connector_searches: &mut Option<usize>,
) -> Option<Circuit> {
    let width = circuit.num_qubits;
    if width != backend.num_qubits
        || backend.coupling_map.node_count() != width
        || !circuit.operations.iter().any(is_cu1)
    {
        return None;
    }
    super::validate_circuit_structure(circuit).ok()?;
    let neighbors: Vec<_> = (0..width)
        .map(|q| {
            let mut out = backend.neighbors(q);
            out.sort_unstable();
            out.dedup();
            out
        })
        .collect();
    let mut over_limit = Vec::new();
    if let Some(output) = original_route(circuit, &neighbors, &mut over_limit) {
        return Some(output);
    }
    let ordered = order_dense_stars(circuit);
    if let Some(candidate) = ordered.as_ref().filter(|&c| c != circuit) {
        if let Some(output) = original_route(candidate, &neighbors, &mut over_limit) {
            return Some(output);
        }
    }
    if over_limit.is_empty() {
        return None;
    }

    // Charge worst-case vertex and edge visits before each extra BFS. Share
    // this finite work budget across all stars and accepted serializations.
    let searches_left = remaining_connector_searches.get_or_insert_with(|| {
        let graph_size = neighbors
            .iter()
            .fold(width, |size, ns| size.saturating_add(ns.len()));
        4_000_000 / graph_size.max(1)
    });
    for candidate in over_limit {
        if *searches_left == 0 {
            break;
        }
        if let Some(StarRoute::Routed(output)) = route_stars(candidate, &neighbors, searches_left) {
            return Some(output);
        }
    }
    None
}

enum StarRoute {
    Routed(Circuit),
    OverLimit,
}

fn original_route<'a>(
    circuit: &'a Circuit,
    neighbors: &[Vec<usize>],
    over_limit: &mut Vec<&'a Circuit>,
) -> Option<Circuit> {
    match route_stars(circuit, neighbors, &mut 0)? {
        StarRoute::Routed(output) => Some(output),
        StarRoute::OverLimit => {
            over_limit.push(circuit);
            None
        }
    }
}

/// Recognize one local gate per wire and exactly one CU1 per unordered pair.
/// Each CU1 must lie between the local gates on its two wires. Put it just
/// before the later local gate: it stays on the same side of both touching
/// local gates, and every controlled phase it crosses commutes with it.
/// The caller has already validated all gate arities, operands, and angles.
pub(super) fn order_dense_stars(circuit: &Circuit) -> Option<Circuit> {
    let width = circuit.num_qubits;
    let pairs = width.checked_mul(width.checked_sub(1)?)? / 2;
    if width < 3 || circuit.operations.len() != pairs.checked_add(width)? {
        return None;
    }

    let mut rank = vec![None; width];
    let mut locals = Vec::with_capacity(width);
    for (i, op) in circuit.operations.iter().enumerate() {
        if let Some(q) = local_wire(op) {
            if rank[q].replace(locals.len()).is_some() {
                return None;
            }
            locals.push(i);
        } else if !is_cu1(op) {
            return None;
        }
    }
    if locals.len() != width {
        return None;
    }

    let mut stars: Vec<_> = (0..width).map(|later| vec![None; later]).collect();
    for (i, op) in circuit.operations.iter().enumerate() {
        if is_cu1(op) {
            let qs = op.qubits();
            let (a, b) = (rank[qs[0]]?, rank[qs[1]]?);
            let (earlier, later) = (a.min(b), a.max(b));
            if !(locals[earlier] < i && i < locals[later]) {
                return None;
            }
            if stars[later][earlier].replace(i).is_some() {
                return None;
            }
        }
    }

    let mut ordered = Circuit::new(width, circuit.num_cbits);
    ordered.custom_gates = circuit.custom_gates.clone();
    ordered.operations.reserve(circuit.operations.len());
    for (local, star) in locals.into_iter().zip(stars) {
        for controlled_phase in star {
            ordered.add_op(circuit.operations[controlled_phase?].clone());
        }
        ordered.add_op(circuit.operations[local].clone());
    }
    Some(ordered)
}

/// Each maximal CU1 run must end at a fresh pivot's one-qubit gate and cover
/// all previously introduced wires exactly once, in arbitrary operand order.
fn route_stars(
    circuit: &Circuit,
    neighbors: &[Vec<usize>],
    searches_left: &mut usize,
) -> Option<StarRoute> {
    let width = circuit.num_qubits;
    let mut introduced = vec![false; width];
    let mut introduced_count = 0;
    let mut out = Circuit::new(width, circuit.num_cbits);
    out.custom_gates = circuit.custom_gates.clone();
    let mut index = 0;
    let mut stars = 0;
    let mut largest = 0;
    let mut nonzero_phases = 0;
    let mut cx_count = 0;
    let ops = &circuit.operations;
    while index < ops.len() {
        if let Some(q) = local_wire(&ops[index]) {
            if !introduced[q] {
                introduced[q] = true;
                introduced_count += 1;
            }
            out.add_op(ops[index].clone());
            index += 1;
            continue;
        }
        let start = index;
        while index < ops.len() && is_cu1(&ops[index]) {
            index += 1;
        }
        if start == index || index - start != introduced_count {
            return None;
        }
        let pivot = local_wire(ops.get(index)?)?;
        if introduced[pivot] {
            return None;
        }
        let mut seen = vec![false; width];
        let mut active = vec![false; width];
        active[pivot] = true;
        let mut phases = Vec::new();
        for op in &ops[start..index] {
            let Operation::Gate { qubits, params, .. } = op else {
                return None;
            };
            let other = if qubits[0] == pivot {
                qubits[1]
            } else if qubits[1] == pivot {
                qubits[0]
            } else {
                return None;
            };
            if !introduced[other] || seen[other] {
                return None;
            }
            seen[other] = true;
            let theta = params[0];
            if theta != 0.0 {
                let s = theta * 0.5;
                if s + s != theta {
                    return None;
                }
                phases.push((other, s));
                active[other] = true;
            }
        }
        if !phases.is_empty() {
            let mut tree = connecting_tree(neighbors, pivot, &active)?;
            if *searches_left > 0 && tree.len() > phases.len() {
                if let Some(alternative) = component_tree(neighbors, pivot, &active, searches_left)
                {
                    if tree_cx_count(&alternative, pivot) < tree_cx_count(&tree, pivot) {
                        tree = alternative;
                    }
                }
            }
            cx_count += emit_star(&mut out, pivot, &phases, &tree);
        }
        stars += 1;
        largest = largest.max(phases.len());
        nonzero_phases += phases.len();
    }
    // Bound the cost of detours through dirty qubits. For a connected active
    // subtree with k partners, uncomputation costs at most 4k - 2 CX gates.
    if stars < 2 || largest < 2 {
        return None;
    }
    if cx_count > 4 * nonzero_phases {
        return Some(StarRoute::OverLimit);
    }
    Some(StarRoute::Routed(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64 as C;

    fn gate(name: GateType, qs: &[usize], ps: &[f64]) -> Operation {
        Operation::Gate {
            name,
            qubits: qs.to_vec(),
            params: ps.to_vec(),
        }
    }

    fn example(width: usize, a: usize, b: usize, d: usize) -> Circuit {
        let mut c = Circuit::new(width, 0);
        c.operations = vec![
            gate(GateType::H, &[a], &[]),
            gate(GateType::CU1, &[b, a], &[0.37]),
            gate(GateType::X, &[b], &[]),
            gate(GateType::CU1, &[a, d], &[-0.61]),
            gate(GateType::CU1, &[d, b], &[0.22]),
            gate(GateType::H, &[d], &[]),
        ];
        c
    }

    // Independent column evolution on arbitrary unknown bits, using the
    // analytic definitions of H, X, P and controlled phase.
    fn column(c: &Circuit, column: usize) -> Vec<C> {
        let mut state = vec![C::new(0.0, 0.0); 1 << c.num_qubits];
        state[column] = C::new(1.0, 0.0);
        for op in &c.operations {
            let Operation::Gate {
                name,
                qubits,
                params,
            } = op
            else {
                panic!("non-gate in oracle")
            };
            let a = 1 << qubits[0];
            for i in 0..state.len() {
                match name {
                    GateType::CU1 if i & a != 0 && i & (1 << qubits[1]) != 0 => {
                        state[i] *= C::from_polar(1.0, params[0])
                    }
                    GateType::U if i & a != 0 => {
                        assert_eq!(params[..2], [0.0, 0.0]);
                        state[i] *= C::from_polar(1.0, params[2]);
                    }
                    GateType::CX if i & a != 0 && i & (1 << qubits[1]) == 0 => {
                        state.swap(i, i | (1 << qubits[1]))
                    }
                    GateType::X if i & a == 0 => state.swap(i, i | a),
                    GateType::H if i & a == 0 => {
                        let (lo, hi) = (state[i], state[i | a]);
                        state[i] = (lo + hi) * std::f64::consts::FRAC_1_SQRT_2;
                        state[i | a] = (lo - hi) * std::f64::consts::FRAC_1_SQRT_2;
                    }
                    GateType::CU1 | GateType::CX | GateType::U | GateType::X | GateType::H => {}
                    _ => panic!("unknown operation"),
                }
            }
        }
        state
    }

    #[test]
    fn restores_every_basis_column_on_direct_paths_and_dirty_intermediates() {
        for (width, last) in [(3, 2), (4, 3)] {
            let src = example(width, 0, 1, last);
            let graph = Backend::linear(width);
            let out = try_route(&src, &graph).unwrap();
            for op in &out.operations {
                if let Operation::Gate {
                    name: GateType::CX,
                    qubits,
                    ..
                } = op
                {
                    assert!(graph.has_directed_edge(qubits[0], qubits[1]));
                }
            }
            for ket in 0..1 << width {
                let original = column(&src, ket);
                let routed = column(&out, ket);
                assert!(original
                    .iter()
                    .zip(routed)
                    .all(|(x, y)| (*x - y).norm() < 2e-14));
            }
        }
    }

    // The wire DAG can serialize all outgoing phases on each target before
    // the next local gate. Alternate operand order because CU1 is symmetric.
    fn target_major() -> Circuit {
        let mut c = Circuit::new(4, 0);
        c.operations = vec![
            gate(GateType::H, &[0], &[]),
            gate(GateType::CU1, &[1, 0], &[0.37]),
            gate(GateType::CU1, &[0, 2], &[-0.61]),
            gate(GateType::CU1, &[3, 0], &[0.19]),
            gate(GateType::X, &[1], &[]),
            gate(GateType::CU1, &[2, 1], &[0.22]),
            gate(GateType::CU1, &[1, 3], &[-0.0]),
            gate(GateType::H, &[2], &[]),
            gate(GateType::CU1, &[3, 2], &[-0.53]),
            gate(GateType::H, &[3], &[]),
        ];
        c
    }

    #[test]
    fn dense_star_routing_preserves_all_columns_in_target_major_order() {
        let src = target_major();
        let graph = Backend::linear(4);
        let ordered = order_dense_stars(&src).unwrap();
        let expected = [0, 1, 4, 2, 5, 7, 3, 6, 8, 9];
        for (op, index) in ordered.operations.iter().zip(expected) {
            assert_eq!(op, &src.operations[index]);
            if let Operation::Gate {
                name: GateType::CU1,
                params,
                ..
            } = op
            {
                let Operation::Gate {
                    params: original, ..
                } = &src.operations[index]
                else {
                    unreachable!()
                };
                assert_eq!(params[0].to_bits(), original[0].to_bits());
            }
        }
        let routed = try_route(&src, &graph).unwrap();
        assert_eq!(routed, try_route(&ordered, &graph).unwrap());
        for ket in 0..16 {
            let original = column(&src, ket);
            assert!(original
                .iter()
                .zip(column(&routed, ket))
                .all(|(a, b)| (*a - b).norm() < 2e-14));
        }
    }

    #[test]
    fn dense_star_routing_rejects_unbracketed_duplicate_or_missing_pairs() {
        let graph = Backend::linear(4);
        let mut before_both = target_major();
        before_both.operations.swap(0, 1);
        let mut after_both = target_major();
        let late = after_both.operations.remove(3);
        after_both.add_op(late);
        let mut duplicate = target_major();
        duplicate.operations[3] = gate(GateType::CU1, &[2, 0], &[0.19]);
        let mut missing = target_major();
        missing.operations.remove(3);
        for src in [before_both, after_both, duplicate, missing] {
            assert!(try_route(&src, &graph).is_none());
        }
    }

    #[test]
    fn connector_recovers_an_over_limit_star_and_keeps_existing_routes() {
        let links = [(1, 0), (2, 1), (3, 0), (3, 2), (4, 1), (5, 1), (5, 4)];
        let mut graph = Backend::new("connector", 6);
        graph.set_coupling_map(links.into_iter().flat_map(|(a, b)| [(a, b), (b, a)]));
        let neighbors: Vec<_> = (0..6)
            .map(|q| {
                let mut adjacent = graph.neighbors(q);
                adjacent.sort_unstable();
                adjacent
            })
            .collect();

        let active = [false, false, true, true, true, true];
        let old_tree = connecting_tree(&neighbors, 5, &active).unwrap();
        assert_eq!(tree_cx_count(&old_tree, 5), 16);
        assert!(component_tree(&neighbors, 5, &active, &mut 1).is_none());
        let alternative = component_tree(&neighbors, 5, &active, &mut 20).unwrap();
        assert_eq!(tree_cx_count(&alternative, 5), 12);

        for cheap_early_pairs in [false, true] {
            let mut src = Circuit::new(6, 0);
            for pivot in 0..6 {
                for partner in 0..pivot {
                    let angle = match (pivot, partner) {
                        (5, 2) => -0.31,
                        (5, 3) => 0.53,
                        (5, 4) => -0.97,
                        (1, 0) | (2, 1) if cheap_early_pairs => 0.62,
                        _ => 0.0,
                    };
                    src.add_op(gate(GateType::CU1, &[pivot, partner], &[angle]));
                }
                src.add_op(gate(GateType::H, &[pivot], &[]));
            }
            let routed = try_route(&src, &graph).unwrap();
            let original = route_stars(&src, &neighbors, &mut 0).unwrap();
            if cheap_early_pairs {
                let StarRoute::Routed(incumbent) = original else {
                    panic!("expected admitted original")
                };
                assert_eq!(routed, incumbent);
            } else {
                assert!(matches!(original, StarRoute::OverLimit));
            }
            let mut cx = 0;
            for op in &routed.operations {
                if let Operation::Gate {
                    name: GateType::CX,
                    qubits,
                    ..
                } = op
                {
                    cx += 1;
                    assert!(graph.has_directed_edge(qubits[0], qubits[1]));
                }
            }
            assert_eq!(cx, if cheap_early_pairs { 20 } else { 12 });
            for ket in 0..64 {
                assert!(column(&src, ket)
                    .iter()
                    .zip(column(&routed, ket))
                    .all(|(a, b)| (*a - b).norm() < 2e-14));
            }
        }
    }

    #[test]
    fn rejects_inconsistent_prefixes_illegal_routing_and_nonrepresentable_halves() {
        let src = example(3, 0, 1, 2);
        let graph = Backend::linear(3);
        for bad in [
            gate(GateType::CU1, &[2, 0], &[0.22]),
            gate(GateType::CU1, &[0, 1], &[0.22]),
            gate(GateType::CU1, &[1, 2], &[f64::from_bits(1)]),
            Operation::Barrier { qubits: vec![2] },
            Operation::Reset { qubit: 2 },
        ] {
            let mut changed = src.clone();
            changed.operations[4] = bad;
            assert!(try_route(&changed, &graph).is_none());
        }
        assert!(try_route(&src, &Backend::linear(4)).is_none());
        let mut directed = Backend::new("one-way", 3);
        directed.set_coupling_map([(0, 1), (1, 2)]);
        assert!(try_route(&src, &directed).is_none());
        assert!(try_route(&example(7, 0, 1, 6), &Backend::linear(7)).is_none());
    }

    #[test]
    fn zero_phase_star_introduces_no_entangling_gates() {
        let mut src = example(3, 0, 1, 2);
        src.operations[1] = gate(GateType::CU1, &[0, 1], &[-0.0]);
        let out = try_route(&src, &Backend::linear(3)).unwrap();
        assert!(matches!(
            &out.operations[..2],
            [
                Operation::Gate {
                    name: GateType::H,
                    ..
                },
                Operation::Gate {
                    name: GateType::X,
                    ..
                }
            ]
        ));
        for ket in 0..8 {
            assert!(column(&src, ket)
                .iter()
                .zip(column(&out, ket))
                .all(|(x, y)| (*x - y).norm() < 2e-14));
        }
    }
}
