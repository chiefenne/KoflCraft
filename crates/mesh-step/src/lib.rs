//! STEP for meshing, shared unchanged by KoflCraft and MurmelCraft: read a
//! STEP file to bodies, CAD faces and edges ([`step`]), the exact surfaces
//! and curves ([`cad`]), the trimmed faces with closest points, normals and
//! edge curves ([`trimmed`], [`exact`]).
//!
//! No other KoflCraft crate is a dependency; the only one is `step-io`
//! (MIT or Apache-2.0).

pub mod cad;
pub mod check;
pub mod exact;
pub mod planar;
mod predicates;
pub mod step;
pub mod tessellate;
pub mod trimmed;
mod vec3;

pub use vec3::Vec3;
