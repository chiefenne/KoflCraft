//! A tree over boxes: which items may hold a point or overlap a box. The
//! items are anything with a box (the cells of a mesh, the triangles of a
//! surface); the caller decides what really holds or crosses.
//!
//! The build is the binned surface-area heuristic of [`crate::bvh`] over
//! the box centres. A query visits every leaf whose box answers, so what
//! it reports does not depend on the shape of the tree.

// coordinates indexed by axis read more clearly than zipped iterators
#![allow(clippy::needless_range_loop)]

use crate::bvh::{Aabb, Node, build_nodes};

/// Hierarchy over the boxes of numbered items.
#[derive(Debug, Clone)]
pub struct BoxTree {
    /// The nodes, root first.
    pub nodes: Vec<Node>,
    /// The items in leaf order.
    pub order: Vec<u32>,
    /// The box of each item, by number.
    pub boxes: Vec<Aabb>,
}

impl BoxTree {
    /// Builds the tree on at most `threads` threads (0: all); it is the
    /// same for any number.
    pub fn build(boxes: Vec<Aabb>, threads: usize) -> Self {
        let centres: Vec<[f64; 3]> = boxes
            .iter()
            .map(|b| std::array::from_fn(|d| 0.5 * (b.lo[d] + b.hi[d])))
            .collect();
        let (nodes, order) = build_nodes(&centres, &boxes, threads);
        BoxTree {
            nodes,
            order,
            boxes,
        }
    }

    /// Number of items.
    pub fn len(&self) -> usize {
        self.boxes.len()
    }

    /// No items.
    pub fn is_empty(&self) -> bool {
        self.boxes.is_empty()
    }

    /// Calls `f` for every item whose box holds `x` (boxes closed), in leaf
    /// order.
    pub fn for_each_candidate(&self, x: [f64; 3], f: impl FnMut(usize)) {
        self.for_each_overlap(&Aabb { lo: x, hi: x }, f);
    }

    /// Calls `f` for every item whose box overlaps `b` (closed boxes,
    /// touching counts), in leaf order.
    pub fn for_each_overlap(&self, b: &Aabb, mut f: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(i) = stack.pop() {
            let nd = &self.nodes[i as usize];
            if !nd.bx.overlaps(b) {
                continue;
            }
            if nd.count > 0 {
                let s = nd.first as usize;
                for &c in &self.order[s..s + nd.count as usize] {
                    if self.boxes[c as usize].overlaps(b) {
                        f(c as usize);
                    }
                }
            } else {
                stack.push(nd.first + 1);
                stack.push(nd.first);
            }
        }
    }
}
