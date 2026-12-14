//! The role of a boundary patch, as the hand-off mesh, the surface file and
//! the block topology file name it. It lives here, below the readers and
//! writers, so that the shared block crate (`mesh-blocking`) can name a
//! role without the file access of `mesh-io`; `mesh_io::handoff::PatchRole`
//! is this type.

/// The role of a boundary patch, mapped to a FoehnCraft boundary condition
/// in `docs/foehncraft.md` (FC-04, GEO-06).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "snake_case"))]
pub enum PatchRole {
    Wall,
    Inlet,
    Outlet,
    Symmetry,
    Interface,
    Unspecified,
}

impl PatchRole {
    /// The role a patch name suggests: `inlet`, `outlet`, `wall`,
    /// `symmetry` anywhere in the lower-case name, else unspecified.
    pub fn from_name(name: &str) -> Self {
        let n = name.to_ascii_lowercase();
        if n.contains("inlet") {
            Self::Inlet
        } else if n.contains("outlet") {
            Self::Outlet
        } else if n.contains("wall") {
            Self::Wall
        } else if n.contains("symmetry") {
            Self::Symmetry
        } else if n.contains("interface") {
            Self::Interface
        } else {
            Self::Unspecified
        }
    }

    /// The FoehnCraft boundary-condition type a case would start from.
    pub fn foehncraft_type(self) -> Option<&'static str> {
        match self {
            Self::Wall => Some("wall"),
            Self::Inlet => Some("velocity-inlet"),
            Self::Outlet => Some("static-pressure-outlet"),
            Self::Symmetry => Some("symmetry"),
            Self::Interface | Self::Unspecified => None,
        }
    }

    /// The OpenFOAM patch type of the `boundary` file.
    pub fn openfoam_type(self) -> &'static str {
        match self {
            Self::Wall => "wall",
            Self::Symmetry => "symmetry",
            _ => "patch",
        }
    }
}
