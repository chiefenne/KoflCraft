//! How finely the faces of a STEP model are cut into triangles, set once
//! for every program that opens the file (FS-05, FS-06 of MurmelCraft's
//! requirements): three presets, and own values on top of one. The same
//! file at the same resolution gives the same triangles, number by number,
//! in KoflCraft and in MurmelCraft.
//!
//! Presets are relative to the size of the model ([`model_size`]), own
//! lengths are in metres.

use crate::Vec3;
use crate::plane::{is_closed, poles_of};
use crate::step::StepBrep;
use crate::tessellate::TessOptions;
use crate::trimmed::TrimmedFace;

/// The largest angle a resolution may have (degrees): KoflCraft's mesher
/// reads the curvature of a wall off its start mesh and takes no coarser
/// one.
pub const MAX_ANGLE_DEG: f64 = 15.0;
/// The smallest angle (degrees).
pub const MIN_ANGLE_DEG: f64 = 1.0;
/// The smallest distance from the faces, as a part of the model's size.
pub const MIN_CHORD: f64 = 1e-6;
/// The shortest longest edge, as a part of the model's size.
pub const MIN_EDGE: f64 = 1e-4;

/// A resolution by name.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(rename_all = "snake_case"))]
pub enum Preset {
    /// Within 1/500 of the model's size, 15°, edges up to 1/10 of it.
    Coarse,
    /// Within 1/2000 of the model's size, 15°, edges up to 1/20 of it.
    #[default]
    Normal,
    /// Within 1/10000 of the model's size, 5°, edges up to 1/40 of it.
    Fine,
}

impl Preset {
    pub const ALL: [Self; 3] = [Self::Coarse, Self::Normal, Self::Fine];

    pub fn name(self) -> &'static str {
        match self {
            Self::Coarse => "coarse",
            Self::Normal => "normal",
            Self::Fine => "fine",
        }
    }

    /// The preset called `name`.
    pub fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|p| p.name() == name)
    }

    /// The chord, the angle and the longest edge for a model of size 1.
    fn values(self) -> (f64, f64, f64) {
        match self {
            Self::Coarse => (1.0 / 500.0, 15.0, 1.0 / 10.0),
            Self::Normal => (1.0 / 2000.0, 15.0, 1.0 / 20.0),
            Self::Fine => (1.0 / 10_000.0, 5.0, 1.0 / 40.0),
        }
    }
}

/// How finely a STEP model is cut into triangles: a preset, and the values
/// set instead of the preset's.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(default, deny_unknown_fields))]
pub struct Resolution {
    pub preset: Preset,
    /// The largest distance of a triangle from the exact face (metres).
    #[cfg_attr(feature = "serde", serde(skip_serializing_if = "Option::is_none"))]
    pub chord: Option<f64>,
    /// The largest turn over one triangle or edge piece (degrees, 1 to 15).
    #[cfg_attr(feature = "serde", serde(skip_serializing_if = "Option::is_none"))]
    pub angle_deg: Option<f64>,
    /// The longest triangle edge (metres).
    #[cfg_attr(feature = "serde", serde(skip_serializing_if = "Option::is_none"))]
    pub max_edge: Option<f64>,
}

impl From<Preset> for Resolution {
    fn from(preset: Preset) -> Self {
        Self {
            preset,
            ..Self::default()
        }
    }
}

impl Resolution {
    /// The tessellation of a model of size `size` (metres), or which value
    /// cannot be used and why.
    pub fn options(&self, size: f64) -> Result<TessOptions, String> {
        if !(size.is_finite() && size > 0.0) {
            return Err(format!("the model has no size that can be used ({size} m)"));
        }
        let (chord, angle, edge) = self.preset.values();
        let length = |own: Option<f64>, preset: f64, least: f64, what: &str| match own {
            None => Ok(preset * size),
            Some(x) if !(x.is_finite() && x > 0.0) => {
                Err(format!("the {what} must be a length above 0, not {x}"))
            }
            Some(x) if x < least * size => Err(format!(
                "the {what} of {x} m is less than 1/{:.0} of the model's size ({size:.4} m)",
                1.0 / least
            )),
            Some(x) => Ok(x),
        };
        let angle_deg = match self.angle_deg {
            None => angle,
            Some(a) if (MIN_ANGLE_DEG..=MAX_ANGLE_DEG).contains(&a) => a,
            Some(a) => {
                return Err(format!(
                    "the angle must be from {MIN_ANGLE_DEG} to {MAX_ANGLE_DEG} degrees, not {a}"
                ));
            }
        };
        Ok(TessOptions {
            chord: length(self.chord, chord, MIN_CHORD, "largest distance")?,
            angle_deg,
            max_edge: Some(length(self.max_edge, edge, MIN_EDGE, "longest edge")?),
        })
    }

    /// This resolution where it is not the one every program takes by
    /// itself: what a file that belongs to the triangles writes down.
    pub fn unusual(self) -> Option<Self> {
        (self != Self::default()).then_some(self)
    }

    /// This resolution for a model of size `size`, with the normal values
    /// where its own are coarser: what a mesher needs that reads the
    /// curvature of the model off its triangles.
    pub fn no_coarser_than_normal(self, size: f64) -> Self {
        let normal = Self::default();
        let (Ok(own), Ok(least)) = (self.options(size), normal.options(size)) else {
            return self;
        };
        let edge = |o: &TessOptions| o.max_edge.unwrap_or(f64::INFINITY);
        if own.chord <= least.chord
            && own.angle_deg <= least.angle_deg
            && edge(&own) <= edge(&least)
        {
            return self;
        }
        Self {
            preset: Preset::Normal,
            chord: Some(own.chord).filter(|&x| x < least.chord),
            angle_deg: Some(own.angle_deg).filter(|&x| x < least.angle_deg),
            max_edge: Some(edge(&own)).filter(|&x| x < edge(&least)),
        }
    }

    /// In words, for reports: `normal`, or `fine with angle 3 deg`.
    pub fn words(&self) -> String {
        let own: Vec<String> = [
            (self.chord, "distance", "m"),
            (self.angle_deg, "angle", "deg"),
            (self.max_edge, "edge", "m"),
        ]
        .into_iter()
        .filter_map(|(x, what, unit)| x.map(|x| format!("{what} {x} {unit}")))
        .collect();
        if own.is_empty() {
            self.preset.name().to_string()
        } else {
            format!("{} with {}", self.preset.name(), own.join(", "))
        }
    }
}

struct Box3 {
    lo: Vec3,
    hi: Vec3,
}

impl Box3 {
    fn new() -> Self {
        let i = f64::INFINITY;
        Self {
            lo: Vec3::new(i, i, i),
            hi: Vec3::new(-i, -i, -i),
        }
    }

    fn add(&mut self, p: Vec3) {
        self.lo = Vec3::new(self.lo.x.min(p.x), self.lo.y.min(p.y), self.lo.z.min(p.z));
        self.hi = Vec3::new(self.hi.x.max(p.x), self.hi.y.max(p.y), self.hi.z.max(p.z));
    }

    fn diagonal(&self) -> f64 {
        let d = (self.hi - self.lo).length();
        if d.is_finite() { d } else { 0.0 }
    }
}

/// The size of a model (metres), which the presets are parts of: the
/// diagonal of the box round the ends of its edges. A model whose edge ends
/// do not show its size (a disc has one on each rim, a sphere none) is
/// measured along its edges and over its rounded faces instead.
pub fn model_size(brep: &StepBrep) -> f64 {
    let mut ends = Box3::new();
    for p in brep.edges.iter().flat_map(|e| e.ends) {
        ends.add(p);
    }
    let mut all = Box3 { ..ends };
    for e in &brep.edges {
        let (a, b) = e.curve.domain();
        for k in 0..=16 {
            all.add(e.curve.point(a + (b - a) * f64::from(k) / 16.0));
        }
    }
    for f in &brep.faces {
        let periods = TrimmedFace::periods_of(&f.surface);
        let poles = poles_of(&f.surface);
        if poles.is_empty() && !is_closed(periods, &poles) {
            continue;
        }
        for p in brep.trimmed(f).0.inside_points() {
            all.add(p);
        }
    }
    let (ends, all) = (ends.diagonal(), all.diagonal());
    if ends >= 0.5 * all { ends } else { all }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Keep rule (FS-05, FS-06): a preset is a part of the model's size, an
    // own value replaces the preset's only where it is set, and values no
    // mesher could use are refused by name. Breaks when an own value is
    // scaled by the size, when the angle's limit for KoflCraft's mesher is
    // dropped, or when a chord of 0 reaches the tessellator (it would cut
    // for ever). No other test sets own values.
    #[test]
    fn own_values_replace_the_presets_and_useless_ones_are_refused() {
        let normal_preset = Resolution::default();
        let normal = normal_preset.options(2.0).unwrap();
        assert_eq!(
            (normal.chord, normal.angle_deg, normal.max_edge),
            (1e-3, 15.0, Some(0.1))
        );
        let own = Resolution {
            chord: Some(5e-4),
            ..Preset::Fine.into()
        };
        let o = own.options(2.0).unwrap();
        assert_eq!((o.chord, o.angle_deg, o.max_edge), (5e-4, 5.0, Some(0.05)));
        assert_eq!(own.words(), "fine with distance 0.0005 m");
        // what a mesher takes in place of a coarse one: normal, and what is
        // finer than that
        assert_eq!(
            Resolution::from(Preset::Coarse).no_coarser_than_normal(2.0),
            normal_preset
        );
        assert_eq!(own.no_coarser_than_normal(2.0), own);
        let mixed = Resolution {
            angle_deg: Some(4.0),
            ..Preset::Coarse.into()
        };
        assert_eq!(
            mixed.no_coarser_than_normal(2.0),
            Resolution {
                angle_deg: Some(4.0),
                ..normal_preset
            }
        );
        for (r, word) in [
            (
                Resolution {
                    chord: Some(0.0),
                    ..own
                },
                "distance",
            ),
            (
                Resolution {
                    chord: Some(1e-9),
                    ..own
                },
                "distance",
            ),
            (
                Resolution {
                    chord: Some(f64::NAN),
                    ..own
                },
                "distance",
            ),
            (
                Resolution {
                    max_edge: Some(-1.0),
                    ..own
                },
                "edge",
            ),
            (
                Resolution {
                    angle_deg: Some(30.0),
                    ..own
                },
                "angle",
            ),
            (
                Resolution {
                    angle_deg: Some(0.1),
                    ..own
                },
                "angle",
            ),
        ] {
            let e = r.options(2.0).unwrap_err();
            assert!(e.contains(word), "{e}");
        }
    }
}
