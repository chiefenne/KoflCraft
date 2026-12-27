//! The unit of the lengths of a file that does not say it itself, as an
//! STL (GEO-07). Meshing runs in the numbers of the file; the mesh handed
//! to FoehnCraft is in metres.

/// A unit of length.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Units {
    /// Millimetres, what an STL is in unless it is said (the maintainer's
    /// card of 2026-12-26).
    #[default]
    #[cfg_attr(feature = "serde", serde(rename = "mm"))]
    Millimetres,
    #[cfg_attr(feature = "serde", serde(rename = "cm"))]
    Centimetres,
    #[cfg_attr(feature = "serde", serde(rename = "m"))]
    Metres,
    #[cfg_attr(feature = "serde", serde(rename = "in"))]
    Inches,
}

impl Units {
    pub const ALL: [Self; 4] = [
        Self::Millimetres,
        Self::Centimetres,
        Self::Metres,
        Self::Inches,
    ];

    /// The name files and commands use: `mm`, `cm`, `m` or `in`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Millimetres => "mm",
            Self::Centimetres => "cm",
            Self::Metres => "m",
            Self::Inches => "in",
        }
    }

    /// The unit called `name`.
    pub fn of(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|u| u.name() == name)
    }

    /// The length of one in metres.
    pub fn metres(self) -> f64 {
        match self {
            Self::Millimetres => 1e-3,
            Self::Centimetres => 1e-2,
            Self::Metres => 1.0,
            Self::Inches => 0.0254,
        }
    }
}
