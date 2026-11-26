//! Exact placement and routed gate scheduling for layers of disjoint repeated interactions.
mod beam;
pub(super) mod sparse;
#[cfg(test)]
mod tests;

use super::report::MatchingLineWitness;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};

const MAX_WIRES: usize = 128;
const MAX_LAYERS: usize = 256;
const MAX_INPUT_OPS: usize = 512_000;
const MAX_ROUTE_OPS: usize = 2_000_000;

pub(super) struct Route {
    pub circuit: Circuit,
    pub initial: Vec<usize>,
    pub final_map: Vec<usize>,
    pub swaps: usize,
    pub layers: usize,
    pub witness: Option<MatchingLineWitness>,
}

struct Block {
    pair: (usize, usize),
    operations: Vec<usize>,
    cx_count: usize,
}

struct Program {
    layers: Vec<Vec<Block>>,
    tail: Vec<usize>,
}

fn physical_path(backend: &Backend, n: usize) -> Option<Vec<usize>> {
    if backend.num_qubits != n || !(4..=MAX_WIRES).contains(&n) {
        return None;
    }
    let mut neighbors = vec![Vec::new(); n];
    for a in 0..n {
        for b in a + 1..n {
            let forward = backend.has_directed_edge(a, b);
            if forward != backend.has_directed_edge(b, a) {
                return None;
            }
            if forward {
                neighbors[a].push(b);
                neighbors[b].push(a);
            }
        }
    }
    if neighbors.iter().any(|g| g.is_empty() || g.len() > 2)
        || neighbors.iter().filter(|g| g.len() == 1).count() != 2
    {
        return None;
    }
    let mut next = Some(neighbors.iter().position(|g| g.len() == 1)?);
    let mut previous = None;
    let mut path = Vec::with_capacity(n);
    while let Some(p) = next {
        path.push(p);
        next = neighbors[p].iter().copied().find(|&q| Some(q) != previous);
        previous = Some(p);
    }
    (path.len() == n).then_some(path)
}

fn blocks(circuit: &Circuit) -> Option<Program> {
    // Maximal runs with the same last interaction on both wires. Local rotations
    // wait on their own wire until its next interaction, or the circuit tail.
    let n = circuit.num_qubits;
    if circuit.operations.len() > MAX_INPUT_OPS {
        return None;
    }
    let mut pending = vec![Vec::new(); n];
    let mut last: Vec<Option<(usize, usize)>> = vec![None; n];
    let mut layers: Vec<Vec<Block>> = Vec::new();
    let (mut rx, mut rz) = (false, false);
    for (index, op) in circuit.operations.iter().enumerate() {
        let Operation::Gate {
            name,
            qubits,
            params,
        } = op
        else {
            return None;
        };
        match (name, qubits.as_slice(), params.as_slice()) {
            (GateType::RX | GateType::RZ, [q], [angle]) if *q < n && angle.is_finite() => {
                rx |= *name == GateType::RX;
                rz |= *name == GateType::RZ;
                pending[*q].push(index);
            }
            (GateType::CX, [c, t], []) if *c < n && *t < n && c != t => {
                let (a, b) = ((*c).min(*t), (*c).max(*t));
                let existing = last[a].filter(|&found| Some(found) == last[b]);
                let (level, j) = if let Some(found) = existing {
                    found
                } else {
                    let level = [last[a], last[b]]
                        .into_iter()
                        .flatten()
                        .map(|(l, _)| l + 1)
                        .max()
                        .unwrap_or(0);
                    if level >= MAX_LAYERS {
                        return None;
                    }
                    if level == layers.len() {
                        layers.push(Vec::new());
                    }
                    let j = layers[level].len();
                    layers[level].push(Block {
                        pair: (a, b),
                        operations: Vec::new(),
                        cx_count: 0,
                    });
                    last[a] = Some((level, j));
                    last[b] = Some((level, j));
                    (level, j)
                };
                let block = &mut layers[level][j];
                let begin = block.operations.len();
                block.operations.append(&mut pending[a]);
                block.operations.append(&mut pending[b]);
                block.operations[begin..].sort_unstable();
                block.operations.push(index);
                block.cx_count += 1;
            }
            _ => return None,
        }
    }
    // Admission is structural: a changing matching of repeated three-CX blocks.
    // Repeated interactions on the same pair can merge two or more such blocks.
    if !(rx && rz)
        || layers.len() < 2
        || !layers.iter().any(|layer| layer.len() >= 2)
        || layers.iter().flatten().any(|b| b.cx_count % 3 != 0)
    {
        return None;
    }
    let mut tail: Vec<_> = pending.into_iter().flatten().collect();
    tail.sort_unstable();
    Some(Program { layers, tail })
}

fn locations(tokens: &[usize], path: &[usize]) -> Vec<usize> {
    let mut logical_to_physical = vec![0; tokens.len()];
    for (&q, &p) in tokens.iter().zip(path) {
        logical_to_physical[q] = p;
    }
    logical_to_physical
}

fn mapped(op: &Operation, positions: &[usize]) -> Option<Operation> {
    let Operation::Gate {
        name,
        qubits,
        params,
    } = op
    else {
        return None;
    };
    Some(Operation::Gate {
        name: name.clone(),
        qubits: qubits.iter().map(|&q| positions[q]).collect(),
        params: params.clone(),
    })
}

fn cx(c: usize, t: usize) -> Operation {
    Operation::Gate {
        name: GateType::CX,
        qubits: vec![c, t],
        params: vec![],
    }
}

pub(super) fn route(circuit: &Circuit, backend: &Backend, capture: bool) -> Option<Route> {
    let n = circuit.num_qubits;
    let path = physical_path(backend, n)?;
    let program = blocks(circuit)?;
    let layers: Vec<_> = program
        .layers
        .iter()
        .map(|l| l.iter().map(|b| b.pair).collect())
        .collect();
    let (expected, layouts) = beam::solve(&layers, n)?;
    let size = circuit
        .operations
        .len()
        .checked_add(expected.checked_mul(3)?)?;
    if size > MAX_ROUTE_OPS || layouts.len() != program.layers.len() {
        return None;
    }
    let mut tokens = layouts.first()?.clone();
    let initial = locations(&tokens, &path);
    let mut out = Circuit::new(n, circuit.num_cbits);
    out.custom_gates = circuit.custom_gates.clone();
    out.operations.reserve(size);
    let mut swaps = 0;
    for (target, layer) in layouts.iter().zip(&program.layers) {
        let mut rank = vec![0; n];
        for (i, &q) in target.iter().enumerate() {
            rank[q] = i;
        }
        for pass in 0..=n {
            if tokens == *target {
                break;
            }
            for i in (pass % 2..n - 1).step_by(2) {
                if rank[tokens[i]] > rank[tokens[i + 1]] {
                    tokens.swap(i, i + 1);
                    let (a, b) = (path[i], path[i + 1]);
                    out.operations.extend([cx(a, b), cx(b, a), cx(a, b)]);
                    swaps += 1;
                }
            }
        }
        if tokens != *target {
            return None;
        }
        let position = locations(&tokens, &path);
        for block in layer {
            let (a, b) = block.pair;
            if rank[a].abs_diff(rank[b]) != 1 {
                return None;
            }
            for &index in &block.operations {
                out.operations
                    .push(mapped(&circuit.operations[index], &position)?);
            }
        }
    }
    let final_map = locations(&tokens, &path);
    for index in program.tail {
        out.operations
            .push(mapped(&circuit.operations[index], &final_map)?);
    }
    if swaps != expected || out.operations.len() != size {
        return None;
    }
    let count = layouts.len();
    let witness = capture.then(|| MatchingLineWitness {
        physical_path: path,
        layer_tokens: layouts,
        initial_layout: initial.clone(),
        final_layout: final_map.clone(),
        routed_qasm: out.to_qasm(None),
    });
    Some(Route {
        circuit: out,
        initial,
        final_map,
        swaps,
        layers: count,
        witness,
    })
}
