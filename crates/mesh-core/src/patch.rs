//! The role of a boundary patch, the pairing of a periodic one and the kind
//! and material of a cell zone, as the hand-off mesh, the surface file and
//! the block topology file name them. They live here, below the readers and
//! writers, so that the shared block crate (`mesh-blocking`) can name them
//! without the file access of `mesh-io`; `mesh_io::handoff` passes the same
//! types on.

use crate::geometry::Vec3;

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
    /// One side of a periodic pair (BC-04): the patch repeats on its
    /// partner under a translation or a rotation ([`Pairing`]).
    Periodic,
    Unspecified,
}

impl PatchRole {
    /// The role a patch name suggests: `inlet`, `outlet`, `wall`,
    /// `symmetry` anywhere in the lower-case name, else unspecified. A
    /// periodic patch needs its partner and motion, which a name does not
    /// give, so no name suggests that role.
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
            Self::Periodic => Some("periodic"),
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

/// The motion that carries one side of a periodic pair onto the other
/// (BC-04): a translation, or a turn about an axis (right-handed about
/// `axis`, through `point`).
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "serde",
    serde(rename_all = "snake_case", deny_unknown_fields)
)]
pub enum Motion {
    Translation([f64; 3]),
    Rotation {
        point: [f64; 3],
        axis: [f64; 3],
        angle_deg: f64,
    },
}

impl Motion {
    /// Where the motion carries `p`.
    pub fn apply(&self, p: Vec3) -> Vec3 {
        match *self {
            Self::Translation(t) => p + Vec3::new(t[0], t[1], t[2]),
            Self::Rotation {
                point,
                axis,
                angle_deg,
            } => {
                let o = Vec3::new(point[0], point[1], point[2]);
                o + turn(axis, angle_deg, p - o)
            }
        }
    }

    /// Where the motion turns the direction `v` (a translation keeps it).
    pub fn turn(&self, v: Vec3) -> Vec3 {
        match *self {
            Self::Translation(_) => v,
            Self::Rotation {
                axis, angle_deg, ..
            } => turn(axis, angle_deg, v),
        }
    }

    /// The motion back.
    pub fn inverse(&self) -> Self {
        match *self {
            Self::Translation(t) => Self::Translation(t.map(|x| -x)),
            Self::Rotation {
                point,
                axis,
                angle_deg,
            } => Self::Rotation {
                point,
                axis,
                angle_deg: -angle_deg,
            },
        }
    }

    /// The motion in lengths `scale` times as long.
    pub fn scaled(&self, scale: f64) -> Self {
        match *self {
            Self::Translation(t) => Self::Translation(t.map(|x| x * scale)),
            Self::Rotation {
                point,
                axis,
                angle_deg,
            } => Self::Rotation {
                point: point.map(|x| x * scale),
                axis,
                angle_deg,
            },
        }
    }

    /// Whether every number is finite and a rotation has an axis.
    pub fn is_valid(&self) -> bool {
        match *self {
            Self::Translation(t) => t.iter().all(|x| x.is_finite()),
            Self::Rotation {
                point,
                axis,
                angle_deg,
            } => {
                point.iter().chain(&axis).all(|x| x.is_finite())
                    && angle_deg.is_finite()
                    && Vec3::new(axis[0], axis[1], axis[2]).length() > 0.0
            }
        }
    }
}

/// `v` turned by `angle_deg` about `axis` (Rodrigues' formula).
fn turn(axis: [f64; 3], angle_deg: f64, v: Vec3) -> Vec3 {
    let k = Vec3::new(axis[0], axis[1], axis[2]);
    let k = k / k.length();
    let (s, c) = angle_deg.to_radians().sin_cos();
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// The partner of a periodic patch and the motion that carries the patch
/// onto it; the partner carries the inverse motion back (BC-04, FC-13).
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(deny_unknown_fields))]
pub struct Pairing {
    pub partner: String,
    pub motion: Motion,
}

/// The name FoehnCraft gets for a KoflCraft patch or zone name: ASCII
/// letters, digits, `_` and `-` are kept, every other character becomes
/// `_`; an empty name becomes `patch`.
pub fn handoff_name(name: &str) -> String {
    let n: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if n.is_empty() { "patch".to_string() } else { n }
}

/// The kind of a cell zone (MD-07): FoehnCraft's region kinds (its D112).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "snake_case"))]
pub enum ZoneKind {
    Fluid,
    Solid,
    Porous,
}

impl ZoneKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Fluid => "fluid",
            Self::Solid => "solid",
            Self::Porous => "porous",
        }
    }
}

/// The kind and the material tag of a cell zone (MD-07). The tag is a name
/// such as `water`; KoflCraft never sets a material property.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct ZoneTag {
    pub kind: Option<ZoneKind>,
    pub material: Option<String>,
}
