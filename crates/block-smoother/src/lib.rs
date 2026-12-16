//! Block grids of plane sections and the fold-free variational smoother,
//! shared by KoflCraft's block mesher and FoehnCraft's moving meshes.
//!
//! - [`energy`]: the corner energy of Garanzha et al. 2021 for
//!   quadrilateral and hexahedron corners;
//! - [`lbfgs`]: its minimiser, L-BFGS inside the ε continuation of the
//!   paper (KoflCraft's hexahedral smoother runs the same loop);
//! - [`topology`]: block topologies of a plane section, their
//!   point-matched grids with spacing laws per edge, and the transfinite
//!   interpolation (TFI) at any position of the vertices;
//! - [`plane`]: the variational smoother of a plane grid, with sliding
//!   walls, held lines and a warm start from an earlier grid.
//!
//! The crate has no dependencies: FoehnCraft pins it by a KoflCraft tag for
//! the block grid of a moving relief valve, whose plate moves block
//! vertices, the TFI follows every step and the smoother runs when the lift
//! has moved far enough.
#![forbid(unsafe_code)]

pub mod energy;
pub mod lbfgs;
pub mod plane;
pub mod topology;
pub mod valve;
