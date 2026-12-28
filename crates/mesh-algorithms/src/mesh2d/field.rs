//! The cross field of the inside of a 2D part: the second way to lay its
//! blocks, beside the blocks along the centre lines (PL-19, ALG-16;
//! research/mesher-2d.md, step 2 part 3b).
//!
//! The inside is what the wall layers leave ([`block_quads::inside`]):
//! one loop round it and one round every body in the flow, each with the
//! corners the blocks along the centre lines get too. The field
//! ([`cross_field::Field::with_holes`]) lies along all of them; its
//! singular points are the inner nodes a block layout along it has where
//! three or five blocks meet.
//!
//! [`block_quads::inside`]: super::block_quads::inside
//! [`cross_field::Field::with_holes`]: crate::block::cross_field::Field::with_holes

use super::P2;
use super::block_quads::Inside;
use crate::block::cross_field::{Field, Hole, Options};

fn area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
}

/// The cross field of the inside of a part: the loop that holds the most
/// area is its outline, every other loop a body in it.
pub fn of(inside: &Inside, o: &Options) -> Result<Field, String> {
    let outer = (0..inside.loops.len())
        .max_by(|&a, &b| {
            area(&inside.loops[a])
                .abs()
                .total_cmp(&area(&inside.loops[b]).abs())
        })
        .ok_or("the part has no inside to lay a field in")?;
    let corners: Vec<Vec<usize>> = inside
        .sharp
        .iter()
        .map(|sharp| (0..sharp.len()).filter(|&i| sharp[i]).collect())
        .collect();
    let holes: Vec<Hole<'_>> = (0..inside.loops.len())
        .filter(|&k| k != outer)
        .map(|k| Hole {
            points: &inside.loops[k],
            corners: &corners[k],
            rounded: &[],
        })
        .collect();
    Field::with_holes(&inside.loops[outer], &corners[outer], &[], &holes, o)
}
