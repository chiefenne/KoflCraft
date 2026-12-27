//! Geometry queries on triangle surfaces, for broken ones too: which side
//! of a plane a point is on (exactly), what is nearest, what a ray meets,
//! what lies inside, how far away the surface is, which triangles cross.
//!
//! The crate is shared by FoehnCraft (the solver, where the code was
//! written and tested first), KoflCraft (the mesher) and MurmelCraft (the
//! viewer), so all three judge a surface the same way. It depends on
//! nothing but the standard library.
//!
//! - [`predicates`]: the signs of the orientation determinants, always
//!   right (Shewchuk 1997);
//! - [`stl`]: STL files, with the solids they name;
//! - [`Bvh`]: the tree over the triangles, with the nearest point and the
//!   segments and rays that meet it ([`ray`]), watertight;
//! - [`BoxTree`]: the tree over the boxes of anything;
//! - [`Surface`]: a triangle surface with its tree, the generalised winding
//!   number ([`winding`]) and the signed distance ([`distance`]);
//! - [`meet`]: whether two triangles meet, exactly.
//!
//! **Orientation.** The corners of a triangle run counter-clockwise seen
//! from outside (the STL convention). The winding number is 1 inside and 0
//! outside, the signed distance negative inside.
//!
//! **Same answer everywhere.** Ties are broken by the smallest number and
//! sums run in a fixed order, so a result does not depend on the machine
//! or on the number of threads.
//!
//! Method notes and sources: `research/surface-queries.md`.
#![forbid(unsafe_code)]

mod boxes;
pub mod bvh;
pub mod distance;
pub mod meet;
pub mod parallel;
pub mod predicates;
pub mod ray;
pub mod stl;
mod surface;
mod vector;
pub mod winding;

pub use boxes::BoxTree;
pub use bvh::{Aabb, Bvh, Closest, SurfaceFaces, Triangle, closest_on_triangle};
pub use distance::Crossing;
pub use ray::{End, Hit, SegmentHit, segment_triangle};
pub use surface::Surface;
pub use winding::{Winding, solid_angle};
