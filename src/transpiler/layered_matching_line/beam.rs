//! Deterministic placement search for successive layers of disjoint pairs.
use std::collections::{BTreeMap, BTreeSet};

const BEAM: usize = 16;
const WEIGHTS: [usize; 5] = [0, 1, 2, 3, 4];

type Group = (usize, usize);
type Layout = Vec<usize>; // Physical site -> logical wire.

fn groups(layer: &[Group], width: usize) -> Option<Vec<Group>> {
    if layer.is_empty() || layer.len() > width / 2 {
        return None;
    }
    let mut occupied = vec![false; width];
    for &(a, b) in layer {
        if a >= width || b >= width || a == b || occupied[a] || occupied[b] {
            return None;
        }
        occupied[a] = true;
        occupied[b] = true;
    }
    let mut groups = layer.to_vec();
    groups.extend((0..width).filter(|&q| !occupied[q]).map(|q| (q, q)));
    Some(groups)
}

/// Place each group contiguously, maintaining its original internal order.
/// The cost is the exact number of adjacent exchanges, independent of how they are scheduled.
fn placements(
    tokens: &[usize],
    groups: &[Group],
    weights: &[usize],
    mut visit: impl FnMut(&[usize], usize),
) {
    let mut pos = [0; 128];
    for (i, &token) in tokens.iter().enumerate() {
        pos[token] = i;
    }
    let mut sites: Vec<_> = groups
        .iter()
        .map(|&(a, b)| (pos[a].min(pos[b]), pos[a].max(pos[b])))
        .collect();
    let mut target = Vec::with_capacity(tokens.len());
    for &w in weights {
        // Distinct groups have distinct left endpoints, including the singletons.
        sites.sort_unstable_by_key(|&(left, right)| ((4 - w) * left + w * right, left));
        target.clear();
        let mut emitted = 0_u128;
        let mut swaps = 0;
        for &(left, right) in &sites {
            // Previous emissions to the right of this source position are inversions.
            swaps += (emitted >> left).count_ones() as usize;
            emitted |= 1_u128 << left;
            target.push(tokens[left]);
            if right != left {
                swaps += (emitted >> right).count_ones() as usize;
                emitted |= 1_u128 << right;
                target.push(tokens[right]);
            }
        }
        visit(&target, swaps);
    }
}

struct State {
    layout: Layout,
    cost: usize,
    parent: usize, // Index into the previous, immutable beam.
}

/// Return the minimum-cost final state of the registered beam and its full placement path.
/// The width limit permits an exact single-word inversion count.
pub(super) fn solve(layers: &[Vec<(usize, usize)>], width: usize) -> Option<(usize, Vec<Layout>)> {
    if !(2..=128).contains(&width) || layers.is_empty() {
        return None;
    }
    let groups: Vec<_> = layers
        .iter()
        .map(|l| groups(l, width))
        .collect::<Option<_>>()?;
    let identity: Layout = (0..width).collect();
    let mut starts = BTreeSet::new();
    placements(&identity, &groups[0], &WEIGHTS, |p, _| {
        starts.insert(p.to_vec());
    });
    for weight in [0, 4] {
        let mut placement = identity.clone();
        let mut next = Vec::with_capacity(width);
        for layer in groups.iter().rev() {
            next.clear();
            placements(&placement, layer, &[weight], |p, _| {
                next.extend_from_slice(p)
            });
            std::mem::swap(&mut placement, &mut next);
        }
        starts.insert(placement);
    }
    let initial = starts
        .into_iter()
        .map(|layout| State {
            layout,
            cost: 0,
            parent: 0,
        })
        .collect();
    let mut history: Vec<Vec<State>> = vec![initial];
    for level in 1..groups.len() {
        let mut alternatives: BTreeMap<Layout, (usize, usize)> = BTreeMap::new();
        for (parent, state) in history.last()?.iter().enumerate() {
            placements(&state.layout, &groups[level], &WEIGHTS, |layout, added| {
                let total = state.cost + added;
                // Preserve the first parent when two paths have equal cost at this placement.
                if let Some(known) = alternatives.get_mut(layout) {
                    if total < known.0 {
                        *known = (total, parent);
                    }
                } else {
                    alternatives.insert(layout.to_vec(), (total, parent));
                }
            });
        }
        let mut ranked: Vec<_> = alternatives
            .into_iter()
            .map(|(layout, (cost, parent))| {
                let mut lookahead = 0;
                if let Some(next) = groups.get(level + 1) {
                    lookahead = usize::MAX;
                    placements(&layout, next, &WEIGHTS, |_, added| {
                        lookahead = lookahead.min(added)
                    });
                }
                (
                    cost + lookahead,
                    State {
                        layout,
                        cost,
                        parent,
                    },
                )
            })
            .collect();
        ranked.sort_unstable_by(|(ea, a), (eb, b)| {
            (ea, a.cost, &a.layout).cmp(&(eb, b.cost, &b.layout))
        });
        history.push(
            ranked
                .into_iter()
                .take(BEAM)
                .map(|(_, state)| state)
                .collect(),
        );
    }

    let best = history.last()?.first()?.cost;
    let mut index = 0;
    let mut path = Vec::with_capacity(history.len());
    for beam in history.iter().rev() {
        let step = &beam[index];
        path.push(step.layout.clone());
        index = step.parent;
    }
    path.reverse();
    Some((best, path))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_rank_zero_from_reference_search_including_its_parents() {
        let layers = vec![
            vec![(0, 5), (1, 4), (2, 3)],
            vec![(0, 2), (1, 3), (4, 5)],
            vec![(0, 4), (2, 5)],
            vec![(1, 5), (0, 3)],
            vec![(3, 4), (0, 1), (2, 5)],
        ];
        let expected = vec![
            vec![0, 5, 2, 3, 4, 1],
            vec![0, 2, 5, 4, 3, 1],
            vec![2, 5, 0, 4, 3, 1],
            vec![2, 5, 1, 0, 3, 4],
            vec![2, 5, 1, 0, 3, 4],
        ];
        assert_eq!(solve(&layers, 6), Some((8, expected)));
        assert_eq!(solve(&[vec![(1, 0)]], 2), Some((0, vec![vec![0, 1]])));
    }

    #[test]
    fn validates_matchings_and_handles_the_high_bit() {
        assert!(solve(&[vec![(0, 1), (2, 1)]], 4).is_none());
        assert!(solve(&[vec![(2, 3)]], 3).is_none());
        assert!(solve(&[vec![(1, 1)]], 2).is_none());
        assert!(solve(&[vec![]], 4).is_none());
        assert!(solve(&[], 4).is_none());
        assert!(solve(&[vec![(0, 128)]], 129).is_none());
        let all: Vec<_> = (0..128).collect();
        let groups = groups(&[(0, 127)], 128).unwrap();
        for endpoint in [0, 4] {
            placements(&all, &groups, &[endpoint], |target, swaps| {
                assert_eq!(swaps, 126);
                assert!(target.windows(2).any(|pair| pair == [0, 127]));
            });
        }
    }
}
