//! Linear-nearest-neighbor phase-and-exchange schedule (Maslov, Phys. Rev. A
//! 76, 052310, 2007; Holmes et al., Quantum Sci. Technol. 5, 025009, 2020).
//! The recognizer supplies
//! the actual angles and marker order; a Fourier-angle pattern is unnecessary.

use super::phase_tree::order_dense_stars;
use super::phase_tree_encoding::{dense_phases, local_rotation};
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use std::f64::consts::{FRAC_PI_2, PI};

pub(super) struct LineRoute {
    pub circuit: Circuit,
    pub initial: Vec<usize>,
    pub final_layout: Vec<usize>,
    pub cx_count: usize,
}

pub(super) fn physical_path(backend: &Backend) -> Option<Vec<usize>> {
    let n = backend.num_qubits;
    if n < 3
        || backend.coupling_map.node_count() != n
        || backend.coupling_map.edge_count() != 2 * (n - 1)
    {
        return None;
    }
    let neighbors: Vec<_> = (0..n).map(|q| backend.neighbors(q)).collect();
    if neighbors.iter().enumerate().any(|(q, adj)| {
        !(1..=2).contains(&adj.len())
            || adj
                .iter()
                .any(|&other| other == q || !backend.has_directed_edge(other, q))
            || (adj.len() == 2 && adj[0] == adj[1])
    }) {
        return None;
    }
    // Smallest-labelled endpoint fixes the otherwise arbitrary orientation.
    let mut q = neighbors.iter().position(|adj| adj.len() == 1)?;
    let mut previous = None;
    let mut path = Vec::with_capacity(n);
    loop {
        path.push(q);
        let Some(&next) = neighbors[q].iter().find(|&&other| Some(other) != previous) else {
            break;
        };
        previous = Some(q);
        q = next;
    }
    // With maximum degree two, a component reached from an endpoint is a
    // simple path. Other components (including disjoint cycles) are rejected.
    (path.len() == n).then_some(path)
}

fn cx(out: &mut Circuit, control: usize, target: usize) {
    out.add_op(Operation::Gate {
        name: GateType::CX,
        qubits: vec![control, target],
        params: vec![],
    });
}

fn crossing(out: &mut Circuit, left: usize, right: usize, s: f64) {
    // On bits (a,b) the phases see a, a XOR b and b, and the three CXs
    // exchange the bits. Keeping RZ instead of P preserves the source shell's
    // scalar as well as its controlled phase and the signs of its operands.
    if s != 0.0 {
        out.add_op(local_rotation(GateType::RZ, left, s));
    }
    cx(out, left, right);
    if s != 0.0 {
        out.add_op(local_rotation(GateType::RZ, right, -s));
    }
    cx(out, right, left);
    cx(out, left, right);
    if s != 0.0 {
        out.add_op(local_rotation(GateType::RZ, left, s));
    }
}

pub(super) fn try_route(
    prepared: &Circuit,
    backend: &Backend,
    incumbent_depth: Option<usize>,
) -> Option<LineRoute> {
    let n = prepared.num_qubits;
    if n != backend.num_qubits {
        return None;
    }
    let path = physical_path(backend)?;
    let phases = dense_phases(&order_dense_stars(prepared)?)?;
    let pairs = n.checked_mul(n - 1)? / 2;
    let cx_count = 3usize.checked_mul(pairs)?;
    let needs_depth_margin = cx_count > 4usize.checked_mul(phases.nonzero)?;
    // For a dense shell with zero rotations, the exchanges for the whole
    // crossing network can exceed the original count bound. Require at least
    // half the pairs to carry phases and a verified incumbent depth to justify
    // that trade-off. Crossing count remains at most three times the pairs.
    if needs_depth_margin && (phases.nonzero < pairs.div_ceil(2) || incumbent_depth.is_none()) {
        return None;
    }
    let mut out = Circuit::new(n, prepared.num_cbits);
    out.custom_gates = prepared.custom_gates.clone();
    // Each pair crosses once, at t=i+j. Just before that crossing rank i is
    // at offset j-i-1 and rank j at j-i. Edges in the same wave are disjoint.
    // At its marker t=2i, rank i occupies the idle left endpoint; its incoming
    // pair phases have all run and its outgoing phases are still to come.
    for t in 0..=2 * (n - 1) {
        if t % 2 == 0 {
            out.add_op(local_rotation(GateType::RY, path[0], FRAC_PI_2));
            out.add_op(local_rotation(GateType::RX, path[0], PI));
        }
        for i in t.saturating_sub(n - 1)..t.div_ceil(2) {
            let j = t - i;
            let right = j - i;
            crossing(&mut out, path[right - 1], path[right], phases.halves[j][i]);
        }
    }
    if let Some(depth) = incumbent_depth {
        let routed_depth = out.depth();
        if routed_depth >= depth || (needs_depth_margin && routed_depth > depth / 2) {
            return None;
        }
    }
    let mut initial = vec![0; n];
    let mut final_layout = vec![0; n];
    for (rank, &logical) in phases.logical_order.iter().enumerate() {
        initial[logical] = path[rank];
        final_layout[logical] = path[n - 1 - rank];
    }
    Some(LineRoute {
        circuit: out,
        initial,
        final_layout,
        cx_count,
    })
}
