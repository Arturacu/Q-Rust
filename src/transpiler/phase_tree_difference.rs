//! Maintain edge differences between dense controlled-phase stars. A newly
//! introduced wire stays in its original basis until its local RY/RX group.
//! The other physical wires store the bits of the previous logical outputs in
//! a reversible tree encoding. The final cascade restores all logical bits.

use super::candidate_selection::output_cost;
use super::phase_tree::order_dense_stars;
use super::phase_tree_encoding::local_rotation;
use super::phase_tree_line::physical_path;
use super::report::PhaseTreeDepthChoice;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{FRAC_PI_2, PI};

pub(super) struct Routed {
    pub circuit: Circuit,
    pub layout: Vec<usize>,
    pub cx_count: usize,
    pub depth_choice: Option<PhaseTreeDepthChoice>,
}

struct Placement {
    order: Vec<usize>,
    parent: Vec<usize>,
    neighbors: Vec<Vec<usize>>,
}

impl Placement {
    // Form one deterministic breadth-first spanning tree of bidirectional edges.
    // DFS preorder on that tree makes each new attachment an ancestor of the
    // previous site. Each edge therefore needs at most one upward reroot.
    fn new(backend: &Backend, root: usize) -> Option<Self> {
        let width = backend.num_qubits;
        if width == 0 || backend.coupling_map.node_count() != width {
            return None;
        }
        let mut parent = vec![usize::MAX; width];
        let mut children = vec![Vec::new(); width];
        let mut neighbors = vec![Vec::new(); width];
        let mut queue = vec![root];
        parent[root] = root;
        let mut cursor = 0;
        while cursor < queue.len() {
            let a = queue[cursor];
            let mut next = backend.neighbors(a);
            next.sort_unstable();
            for b in next {
                if parent[b] == usize::MAX && backend.has_directed_edge(b, a) {
                    parent[b] = a;
                    children[a].push(b);
                    neighbors[a].push(b);
                    neighbors[b].push(a);
                    queue.push(b);
                }
            }
            cursor += 1;
        }
        if queue.len() != width {
            return None;
        }
        let mut order = Vec::with_capacity(width);
        let mut stack = vec![root];
        while let Some(a) = stack.pop() {
            order.push(a);
            stack.extend(children[a].iter().rev().copied());
        }
        Some(Self {
            order,
            parent,
            neighbors,
        })
    }

    // Roots and differences are restored by reversing this exact edge sequence.
    fn active_edges(
        &self,
        root: usize,
        active: &[bool],
        longest_first: bool,
    ) -> Vec<(usize, usize)> {
        let mut edges = Vec::new();
        let mut queue = vec![(root, root)];
        let mut cursor = 0;
        while cursor < queue.len() {
            let (a, from) = queue[cursor];
            for &b in &self.neighbors[a] {
                if active[b] && b != from {
                    edges.push((a, b));
                    queue.push((b, a));
                }
            }
            cursor += 1;
        }
        if longest_first {
            prioritize_broadcast(root, active.len(), &edges)
        } else {
            edges
        }
    }
}

// Each parent sends once to each child; only its own sends must be serial.
// Starting the longest downstream broadcast first minimizes max(i + time[i])
// for this rooted fanout. The inverse still reverses the actual edge sequence.
fn prioritize_broadcast(
    root: usize,
    width: usize,
    edges: &[(usize, usize)],
) -> Vec<(usize, usize)> {
    let mut children = vec![Vec::new(); width];
    for &(p, q) in edges {
        children[p].push(q);
    }
    let mut length = vec![0; width];
    for parent in edges
        .iter()
        .rev()
        .map(|edge| edge.1)
        .chain(std::iter::once(root))
    {
        let next = &mut children[parent];
        next.sort_unstable_by_key(|&q| (std::cmp::Reverse(length[q]), q));
        length[parent] = next
            .iter()
            .enumerate()
            .map(|(i, &q)| i + 1 + length[q])
            .max()
            .unwrap_or(0);
    }
    let mut queue = vec![root];
    let mut ordered = Vec::with_capacity(edges.len());
    let mut i = 0;
    while i < queue.len() {
        let p = queue[i];
        for &q in &children[p] {
            queue.push(q);
            ordered.push((p, q));
        }
        i += 1;
    }
    ordered
}

// Bound the one optional center search on large or dense backends.
fn center(backend: &Backend) -> Option<usize> {
    let n = backend.num_qubits;
    if n == 0 || n > 256 || backend.coupling_map.edge_count() > 8 * n {
        return None;
    }
    let neighbors: Vec<Vec<usize>> = (0..n)
        .map(|a| {
            backend
                .neighbors(a)
                .into_iter()
                .filter(|&b| backend.has_directed_edge(b, a))
                .collect()
        })
        .collect();
    let mut best = None;
    for start in 0..n {
        let mut queue = vec![start];
        let mut d = vec![usize::MAX; n];
        d[start] = 0;
        let mut i = 0;
        while i < queue.len() {
            let a = queue[i];
            for &b in &neighbors[a] {
                if d[b] == usize::MAX {
                    d[b] = d[a] + 1;
                    queue.push(b);
                }
            }
            i += 1;
        }
        if queue.len() != n {
            return None;
        }
        let score = (*d.iter().max()?, d.iter().sum::<usize>(), start);
        if best.is_none_or(|old| score < old) {
            best = Some(score);
        }
    }
    best.map(|(_, _, q)| q)
}

fn cx(circuit: &mut Circuit, a: usize, b: usize) {
    circuit.add_op(Operation::Gate {
        name: GateType::CX,
        qubits: vec![a, b],
        params: vec![],
    });
}

#[derive(Clone, Copy)]
enum PhaseStyle {
    Rotation,
    Native,
}

impl PhaseStyle {
    fn phase(self, circuit: &mut Circuit, wire: usize, angle: f64) {
        if angle == 0.0 {
            return;
        }
        match self {
            Self::Rotation => circuit.add_op(local_rotation(GateType::RZ, wire, angle)),
            Self::Native => circuit.add_op(Operation::Gate {
                name: GateType::U,
                qubits: vec![wire],
                params: vec![0.0, 0.0, angle],
            }),
        }
    }

    fn marker(self, circuit: &mut Circuit, wire: usize) {
        match self {
            Self::Rotation => {
                circuit.add_op(local_rotation(GateType::RY, wire, FRAC_PI_2));
                circuit.add_op(local_rotation(GateType::RX, wire, PI));
            }
            Self::Native => circuit.add_op(Operation::Gate {
                name: GateType::U,
                qubits: vec![wire],
                params: vec![FRAC_PI_2, 0.0, PI],
            }),
        }
    }
}

pub(super) fn try_route(prepared: &Circuit, backend: &Backend, depth_mode: bool) -> Option<Routed> {
    let width = prepared.num_qubits;
    if width < 3 || width != backend.num_qubits {
        return None;
    }
    // The shared recognizer proves there is exactly one pair phase between
    // the two endpoint markers, one H marker per logical wire, and no fences.
    let ordered = order_dense_stars(prepared)?;
    let tree = Placement::new(backend, 0)?;
    let phases = super::phase_tree_encoding::dense_phases(&ordered)?;
    let mut stock = emit(prepared, &phases, &tree, false, PhaseStyle::Rotation)?;
    if !depth_mode {
        return Some(stock);
    }
    let Some([_, _, stock_depth]) = output_cost(&stock.circuit) else {
        return Some(stock);
    };
    stock.depth_choice = Some(PhaseTreeDepthChoice {
        changed: false,
        root: 0,
        two_qubit_depth: stock_depth,
    });
    let Some(placement) = center(backend).and_then(|root| Placement::new(backend, root)) else {
        return Some(stock);
    };
    let Some(mut alternative) = emit(prepared, &phases, &placement, true, PhaseStyle::Rotation)
    else {
        return Some(stock);
    };
    if alternative.cx_count > stock.cx_count {
        return Some(stock);
    }
    let Some([_, _, depth]) = output_cost(&alternative.circuit) else {
        return Some(stock);
    };
    if depth >= stock_depth {
        return Some(stock);
    }
    alternative.depth_choice = Some(PhaseTreeDepthChoice {
        changed: true,
        root: placement.order[0],
        two_qubit_depth: depth,
    });
    Some(alternative)
}

/// Choose between a peripheral and a central placement using the actual
/// scheduled gate counts. Restrict parity broadcasts to the needed branches.
pub(super) fn route_sparse_phases(
    prepared: &Circuit,
    backend: &Backend,
    phases: &super::phase_tree_encoding::DensePhases,
) -> Option<Routed> {
    let middle = if backend.num_qubits > 256 {
        // A reciprocal line has one or two centers. Their total distances
        // also agree when there are two, so reuse center's site-label tie-break.
        let path = physical_path(backend)?;
        path[(path.len() - 1) / 2].min(path[path.len() / 2])
    } else {
        center(backend)?
    };
    [0, middle]
        .into_iter()
        .enumerate()
        .filter(|&(index, root)| index == 0 || root != 0)
        .filter_map(|(_, root)| {
            let placement = Placement::new(backend, root)?;
            let mut route = emit(prepared, phases, &placement, true, PhaseStyle::Native)?;
            let [cx, depth, cx_depth] = output_cost(&route.circuit)?;
            route.depth_choice = Some(PhaseTreeDepthChoice {
                changed: root != 0,
                root,
                two_qubit_depth: cx_depth,
            });
            Some(((cx, cx_depth, depth, root), route))
        })
        .min_by_key(|(cost, _)| *cost)
        .map(|(_, route)| route)
}

fn prune_cascade(edges: &mut Vec<(usize, usize)>, width: usize, placed: &[usize], halves: &[f64]) {
    let mut needed = vec![false; width];
    for (&physical, &half) in placed.iter().zip(halves) {
        needed[physical] = half != 0.0;
    }
    for &(parent, child) in edges.iter().rev() {
        needed[parent] |= needed[child];
    }
    edges.retain(|&(_, child)| needed[child]);
}

fn emit(
    prepared: &Circuit,
    phases: &super::phase_tree_encoding::DensePhases,
    tree: &Placement,
    longest_first: bool,
    style: PhaseStyle,
) -> Option<Routed> {
    let width = prepared.num_qubits;
    let halves = &phases.halves;
    let mut layout = vec![0; width];
    for (&logical, &physical) in phases.logical_order.iter().zip(&tree.order) {
        layout[logical] = physical;
    }
    let mut out = Circuit::new(width, prepared.num_cbits);
    out.custom_gates = prepared.custom_gates.clone();
    let mut active = vec![false; width];
    let mut root = tree.order[0];
    let mut count = 0;
    for (j, &p) in tree.order.iter().enumerate() {
        let r = tree.parent[p];
        while root != r {
            let next = tree.parent[root];
            // (x_a, x_a XOR x_b) -> (x_a XOR x_b, x_b).
            cx(&mut out, root, next);
            cx(&mut out, next, root);
            count += 2;
            root = next;
        }
        // For a pair (i,j), the +s single-wire factor on j can move just
        // before its local group, and that on i just after its local group:
        // every crossed operation is diagonal or on a different wire.
        for &s in &halves[j] {
            style.phase(&mut out, p, s);
        }
        if halves[j].iter().any(|&s| s != 0.0) {
            let mut cascade = vec![(p, r)];
            cascade.extend(tree.active_edges(r, &active, longest_first));
            if matches!(style, PhaseStyle::Native) {
                prune_cascade(&mut cascade, width, &tree.order[..j], &halves[j]);
            }
            for &(a, b) in &cascade {
                cx(&mut out, a, b);
            }
            for (i, &s) in halves[j].iter().enumerate() {
                // After the cascade, site i contains x_p XOR x_i.
                style.phase(&mut out, tree.order[i], -s);
            }
            for &(a, b) in cascade.iter().rev() {
                cx(&mut out, a, b);
            }
            count += 2 * cascade.len();
        }
        style.marker(&mut out, p);
        for later in &halves[j + 1..] {
            style.phase(&mut out, p, later[j]);
        }
        if j != 0 {
            // p holds its newly transformed value. Make it the root and store
            // x_r XOR x_p at r. Existing edge differences keep their meaning.
            cx(&mut out, p, r);
            count += 1;
        }
        active[p] = true;
        root = p;
    }
    let decode = tree.active_edges(root, &active, longest_first);
    for &(a, b) in &decode {
        cx(&mut out, a, b);
    }
    count += decode.len();
    if count > 4 * phases.nonzero {
        return None;
    }
    Some(Routed {
        circuit: out,
        layout,
        cx_count: count,
        depth_choice: None,
    })
}
