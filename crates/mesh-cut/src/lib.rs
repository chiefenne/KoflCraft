//! Cuts a body out of a background mesh and grows wall layers between the
//! cut and the wall.
//!
//! - [`cut`]: a background mesh of any cells is cut at the surface of a
//!   body; small pieces join a neighbour.
//! - [`layers`]: the cut is made at the height of the layer stack over the
//!   wall, and every cut face is the top of a column of layer cells that
//!   grows from there to the wall, so that layers and background share their
//!   faces by construction.
//!
//! The crate is shared by KoflCraft (the mesher) and FoehnCraft (the solver,
//! for its immersed bodies), so that both build their layers the same way.
//! A body is anything that gives its signed distance and its nearest wall
//! point ([`cut::ImplicitBody`], [`layers::WallBody`]): a formula or a
//! triangle surface. Results do not depend on the number of threads.
#![deny(unsafe_code)]

pub mod builder;
pub mod cut;
pub mod geometry;
pub mod layers;
pub mod mesh;
mod quality;
mod untangle;
mod walls;

pub use builder::MeshBuilder;
pub use geometry::Geometry;
pub use mesh::{Boundary, Mesh};
