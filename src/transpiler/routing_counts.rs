//! Remaining dependency counts for one routing beam.

use std::rc::Rc;

const PAGE_LEN: usize = 128;

/// A child beam inherits its parent's counts. Large searches share untouched
/// pages so descendants need to copy only the counts they change. A small
/// circuit uses a single flat vector to avoid bookkeeping on short searches.
#[derive(Clone, PartialEq, Eq)]
pub(super) enum DependencyCounts {
    Flat(Vec<usize>),
    Paged(Rc<Vec<Rc<[usize; PAGE_LEN]>>>),
}

impl DependencyCounts {
    pub(super) fn new(counts: &[usize]) -> Self {
        if counts.len() < PAGE_LEN * 4 {
            Self::Flat(counts.to_vec())
        } else {
            let pages = counts
                .chunks(PAGE_LEN)
                .map(|chunk| {
                    let mut page = [0; PAGE_LEN];
                    page[..chunk.len()].copy_from_slice(chunk);
                    Rc::new(page)
                })
                .collect();
            Self::Paged(Rc::new(pages))
        }
    }

    pub(super) fn get(&self, gate: usize) -> usize {
        match self {
            Self::Flat(counts) => counts[gate],
            Self::Paged(pages) => pages[gate / PAGE_LEN][gate % PAGE_LEN],
        }
    }

    pub(super) fn release(&mut self, gate: usize) -> bool {
        let count = match self {
            Self::Flat(counts) => &mut counts[gate],
            Self::Paged(pages) => {
                let page = &mut Rc::make_mut(pages)[gate / PAGE_LEN];
                &mut Rc::make_mut(page)[gate % PAGE_LEN]
            }
        };
        *count -= 1;
        *count == 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cloned_counts_release_independently_across_page_boundaries() {
        for len in [2 * PAGE_LEN + 1, 4 * PAGE_LEN + 1] {
            let mut counts: Vec<_> = (0..len).map(|i| i % 7 + 1).collect();
            counts[PAGE_LEN] = 256;
            let parent = DependencyCounts::new(&counts);
            let mut left = parent.clone();
            let mut right = parent.clone();
            for gate in [0, PAGE_LEN - 1, PAGE_LEN, len - 1] {
                for step in 1..=counts[gate] {
                    assert_eq!(left.release(gate), step == counts[gate]);
                    assert_eq!(left.get(gate), counts[gate] - step);
                    assert_eq!(right.get(gate), counts[gate]);
                    assert_eq!(parent.get(gate), counts[gate]);
                }
                for _ in 0..counts[gate] {
                    right.release(gate);
                }
            }
            assert!(left == right);
            assert!(left != parent);
        }
    }

    #[test]
    fn paged_counts_share_unmodified_pages() {
        let parent = DependencyCounts::new(&vec![2; 4 * PAGE_LEN + 1]);
        let sibling = parent.clone();
        let mut child = parent.clone();
        child.release(PAGE_LEN);
        let (
            DependencyCounts::Paged(original),
            DependencyCounts::Paged(shared),
            DependencyCounts::Paged(updated),
        ) = (parent, sibling, child)
        else {
            panic!("expected paged counts");
        };
        assert!(Rc::ptr_eq(&original, &shared));
        assert!(!Rc::ptr_eq(&original, &updated));
        for (page, (a, b)) in original.iter().zip(updated.iter()).enumerate() {
            assert_eq!(Rc::ptr_eq(a, b), page != 1);
        }
    }
}
