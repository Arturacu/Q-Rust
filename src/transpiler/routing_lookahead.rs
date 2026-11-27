//! Scratch space for simulating a bounded number of future routing decisions.

use super::routing::TwoQGate;
use std::hash::{DefaultHasher, Hash, Hasher};

/// Scoring may jump to the end of an uninterrupted same-pair chain. The gate
/// and dependency arrays used by execution stay intact. Forward and reversed
/// gate graphs are both numbered in topological order.
pub(super) fn block_tails(gates: &[TwoQGate], preds: &[usize], fences: &[usize]) -> Vec<usize> {
    let mut tails: Vec<_> = (0..gates.len()).collect();
    for (i, gate) in gates.iter().enumerate().rev() {
        if let [next] = gate.successors.as_slice() {
            let [a, b] = gate.logical_qubits;
            let pair = gates[*next].logical_qubits;
            let next_index = gates[*next].circuit_index;
            let lo = next_index.min(gate.circuit_index);
            let hi = next_index.max(gate.circuit_index);
            let crosses_fence = fences
                .get(fences.partition_point(|&f| f < lo))
                .is_some_and(|&f| f < hi);
            if preds[*next] == 1 && (pair == [a, b] || pair == [b, a]) && !crosses_fence {
                tails[i] = tails[*next];
            }
        }
    }
    tails
}

pub(super) struct LookaheadScratch {
    released: Vec<usize>,
    touched: Vec<usize>,
    layer: Vec<usize>,
}

impl LookaheadScratch {
    pub(super) fn new(gate_count: usize) -> Self {
        Self {
            released: vec![0; gate_count],
            touched: Vec::new(),
            layer: Vec::new(),
        }
    }

    pub(super) fn extended_layer<T>(
        &mut self,
        front: &[usize],
        gates: &[T],
        remaining: impl Fn(usize) -> usize,
        limit: usize,
        successors: fn(&T) -> &[usize],
    ) -> &[usize] {
        self.traverse(front, remaining, limit, |gate| successors(&gates[gate]))
    }

    pub(super) fn routing_layer(
        &mut self,
        front: &[usize],
        gates: &[TwoQGate],
        remaining: impl Fn(usize) -> usize,
        limit: usize,
        tails: &[usize],
    ) -> &[usize] {
        if tails.is_empty() {
            return self.extended_layer(front, gates, remaining, limit, |g| &g.successors);
        }
        // All incoming edges enter at the head. All outgoing edges leave at
        // the tail. Each external dependency therefore releases exactly once.
        self.traverse(front, remaining, limit, |gate| {
            &gates[tails[gate]].successors
        })
    }

    fn traverse<'a>(
        &mut self,
        front: &[usize],
        remaining: impl Fn(usize) -> usize,
        limit: usize,
        successors: impl Fn(usize) -> &'a [usize],
    ) -> &[usize] {
        self.layer.clear();
        if limit == 0 {
            for &gate in front {
                self.layer.extend_from_slice(successors(gate));
            }
            self.layer.sort_unstable();
            self.layer.dedup();
            return &self.layer;
        }

        for gate in self.touched.drain(..) {
            self.released[gate] = 0;
        }
        // The original frontier precedes every newly ready gate in BFS order.
        // The growing output doubles as the remainder of the traversal queue.
        let mut cursor = 0;
        while cursor < front.len() + self.layer.len() {
            let gate = if cursor < front.len() {
                front[cursor]
            } else {
                self.layer[cursor - front.len()]
            };
            for &next in successors(gate) {
                let released = &mut self.released[next];
                if *released == 0 {
                    self.touched.push(next);
                }
                *released += 1;
                if *released == remaining(next) {
                    self.layer.push(next);
                    if self.layer.len() == limit {
                        return &self.layer;
                    }
                }
            }
            cursor += 1;
        }
        &self.layer
    }
}

const CACHE_SLOTS: usize = 32;
const MAX_CACHED_FRONTIER: usize = 128;
const MAX_CACHED_LAYER: usize = 64;

#[derive(Default)]
struct CachedLayer {
    front: Vec<usize>,
    extended: Vec<usize>,
}

/// SWAPs can change a beam's layout without changing the ordered ready gates.
/// On a fixed DAG the ready gates determine every remaining dependency count,
/// so such beams share the same extended layer. Keep the order in the key to
/// preserve both traversal order and the order of the floating-point sums.
pub(super) struct CachedRoutingLookahead<'a> {
    gates: &'a [TwoQGate],
    tails: &'a [usize],
    limit: usize,
    scratch: LookaheadScratch,
    entries: [CachedLayer; CACHE_SLOTS],
}

impl<'a> CachedRoutingLookahead<'a> {
    pub(super) fn new(gates: &'a [TwoQGate], limit: usize, tails: &'a [usize]) -> Self {
        Self {
            gates,
            tails,
            limit,
            scratch: LookaheadScratch::new(gates.len()),
            entries: std::array::from_fn(|_| CachedLayer::default()),
        }
    }

    pub(super) fn routing_layer(
        &mut self,
        front: &[usize],
        remaining: impl Fn(usize) -> usize,
    ) -> &[usize] {
        if front.is_empty() || front.len() > MAX_CACHED_FRONTIER || self.limit > MAX_CACHED_LAYER {
            return self
                .scratch
                .routing_layer(front, self.gates, remaining, self.limit, self.tails);
        }

        // Sample the key to choose a slot cheaply. Compare the full key so
        // even a collision between frontiers in the same beam is harmless.
        let mut hasher = DefaultHasher::new();
        (
            front.len(),
            front[0],
            front[front.len() / 2],
            front[front.len() - 1],
        )
            .hash(&mut hasher);
        let entry = &mut self.entries[(hasher.finish() as usize) % CACHE_SLOTS];
        if entry.front == front {
            return &entry.extended;
        }

        let extended = self
            .scratch
            .routing_layer(front, self.gates, remaining, self.limit, self.tails);
        if extended.len() > MAX_CACHED_LAYER {
            return extended;
        }
        entry.front.clear();
        entry.front.reserve_exact(front.len());
        entry.front.extend_from_slice(front);
        entry.extended.clear();
        entry.extended.reserve_exact(extended.len());
        entry.extended.extend_from_slice(extended);
        &entry.extended
    }
}

#[cfg(test)]
mod tests {
    use super::{CachedRoutingLookahead, LookaheadScratch, TwoQGate};

    #[test]
    fn lookahead_tracks_shared_successors_and_resets_between_frontiers() {
        // Gate 4 becomes ready when both 0 and 1 have released it. Gate 6
        // similarly waits for 4 and 5. Successors intentionally differ from
        // index order to exercise the order in which score terms are added.
        let graph = [
            vec![3, 4],
            vec![5, 4],
            vec![],
            vec![],
            vec![6],
            vec![6],
            vec![],
        ];
        let original = [0, 0, 0, 1, 2, 1, 2];
        let after_one = [0, 0, 0, 1, 1, 0, 2];
        let mut scratch = LookaheadScratch::new(graph.len());
        for (front, remaining, limit, expected) in [
            (&[0, 1][..], &original, 1, &[3][..]),
            (&[1, 0], &original, 0, &[3, 4, 5]),
            (&[1, 0], &original, 4, &[5, 3, 4, 6]),
            (&[0, 5], &after_one, 12, &[3, 4, 6]),
            (&[], &original, 1, &[]),
            (&[0, 1], &original, 12, &[3, 5, 4, 6]),
        ] {
            assert_eq!(
                scratch.extended_layer(front, &graph, |gate| remaining[gate], limit, Vec::as_slice),
                expected
            );
        }
    }

    #[test]
    fn cached_layer_checks_the_full_ordered_frontier() {
        let graph = [
            vec![7],
            vec![5],
            vec![8],
            vec![9],
            vec![10],
            vec![6],
            vec![],
            vec![],
            vec![],
            vec![],
            vec![],
        ];
        let gates: Vec<_> = graph
            .into_iter()
            .enumerate()
            .map(|(index, successors)| TwoQGate {
                circuit_index: index,
                logical_qubits: [0, 1],
                successors,
            })
            .collect();
        let mut cache = CachedRoutingLookahead::new(&gates, 4, &[]);
        let initial = [0, 1, 2, 3, 4];
        let advanced = [0, 5, 2, 3, 4];
        let reordered = [5, 0, 2, 3, 4];

        assert_eq!(cache.routing_layer(&initial, |_| 1), [7, 5, 8, 9]);
        assert_eq!(
            cache.routing_layer(&initial, |_| panic!("the layer should be cached")),
            [7, 5, 8, 9]
        );
        // The slot hash samples the same positions for these two frontiers.
        assert_eq!(cache.routing_layer(&advanced, |_| 1), [7, 6, 8, 9]);
        assert_eq!(cache.routing_layer(&reordered, |_| 1), [6, 7, 8, 9]);
        assert_eq!(cache.routing_layer(&initial, |_| 1), [7, 5, 8, 9]);
    }
}
