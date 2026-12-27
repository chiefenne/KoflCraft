//! STEP for meshing, shared unchanged by KoflCraft and MurmelCraft: read a
//! STEP file to bodies, CAD faces and edges ([`step`]), the exact surfaces
//! and curves ([`cad`]), the trimmed faces with closest points, normals and
//! edge curves ([`trimmed`], [`exact`]), the triangles of the faces
//! ([`tessellate`]) at a resolution both programs share ([`resolution`]),
//! the volume and the areas of the exact faces ([`measure`]), and the bodies of an assembly joined where they touch ([`assembly`]).
//!
//! No other KoflCraft crate is a dependency; the only one is `step-io`
//! (MIT or Apache-2.0).

pub mod assembly;
pub mod cad;
pub mod check;
pub mod exact;
mod face;
pub mod measure;
pub mod planar;
mod plane;
mod predicates;
pub mod resolution;
pub mod solids;
pub mod step;
pub mod sweep;
pub mod tessellate;
pub mod trimmed;
mod vec3;

pub use vec3::Vec3;
