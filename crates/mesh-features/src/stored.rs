//! The JSON stored in MurmelCraft's surface file, defined once for both
//! tools (HEAL-08): `feature_settings`, `small_features` (with the cap of
//! a capped gap) and `heal_log`. The file layer (HDF5) stays with each
//! tool; these are the strings' contents.

use crate::cap::NotCapped;
use crate::detect::DetectOptions;
use crate::heal::{Fill, HealKind, Repair};
use crate::propose::ProposeOptions;
use crate::small::{SizeZone, SmallFeature};
use crate::surface::Point;
use serde::{Deserialize, Serialize};

/// The settings a file was prepared with (`feature_settings`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FeatureSettings {
    pub detect: DetectOptions,
    pub propose: ProposeOptions,
    /// The cell size the proposal compared lines and faces with; none
    /// while the lines are only detected.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    /// The smallest cell size allowed in thin gaps ("allow smaller
    /// cells" in MurmelCraft sets it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_size: Option<f64>,
    /// Zones with a smaller smallest cell size than `min_size`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub min_size_zones: Vec<SizeZone>,
}

/// The cap of a capped gap, as stored with its small feature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StoredCap {
    /// The input triangle whose patch the cap takes (`Cap::wall`).
    pub wall: u32,
    /// The area of the cap and of the gap's walls it removes.
    pub area: f64,
    pub removed_area: f64,
}

/// A small feature as stored (`small_features`): the finder's entry,
/// whether a person set its action, and for a gap to cap the cap or why
/// it cannot be capped.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StoredSmall {
    pub number: usize,
    #[serde(flatten)]
    pub feature: SmallFeature,
    #[serde(default)]
    pub by_hand: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cap: Option<StoredCap>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub not_capped: Option<NotCapped>,
}

/// One repair applied in MurmelCraft's Heal panel (`heal_log`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HealLogEntry {
    /// 1, 2, ... in the order the repairs were applied.
    pub step: u32,
    pub repair: Repair,
    /// The item it repaired: its number and kind in the report it was
    /// taken from (none for a repair of the whole surface).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub item: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<HealKind>,
    /// Where: a point and a box.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub at: Option<Point>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bounds: Option<[Point; 2]>,
    /// Points and triangles before and after.
    pub points: [usize; 2],
    pub triangles: [usize; 2],
    /// True when a person chose it, false when it was the default
    /// (Auto).
    #[serde(default)]
    pub by_hand: bool,
    /// Free words, for example the reason an intersection was filled.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

impl HealLogEntry {
    /// What was done, in words.
    pub fn words(&self) -> String {
        let gone = |n: [usize; 2]| n[0].saturating_sub(n[1]);
        let new = |n: [usize; 2]| n[1].saturating_sub(n[0]);
        let what = match self.repair {
            Repair::Weld { tol } => format!(
                "Joined points closer than {tol:.3e}: {} points and {} triangles fewer",
                gone(self.points),
                gone(self.triangles)
            ),
            Repair::Remove if self.kind == Some(HealKind::ZeroArea) => {
                "Took out triangles without area".to_string()
            }
            Repair::Remove => format!("Removed {} duplicate triangles", gone(self.triangles)),
            Repair::Flip => "Turned triangles that were wound against their neighbours".into(),
            Repair::OrientOutward => "Wound every shell outward".into(),
            Repair::FillHole { fill: Fill::Flat } => format!(
                "Closed holes with flat caps of {} triangles, each an opening patch",
                new(self.triangles)
            ),
            Repair::FillHole { fill: Fill::Smooth } => format!(
                "Filled holes smoothly with {} triangles",
                new(self.triangles)
            ),
            Repair::SplitNonManifold => "Took surfaces apart that shared an edge".into(),
            Repair::RemoveFin => {
                format!("Removed fins of {} triangles", gone(self.triangles))
            }
            Repair::RemovePieces => {
                format!("Removed loose pieces of {} triangles", gone(self.triangles))
            }
            Repair::Flatten => "Made almost flat patches flat".into(),
            Repair::RepairIntersections => format!(
                "Cut the surface along its crossings: {} triangles before, {} after",
                self.triangles[0], self.triangles[1]
            ),
            Repair::MatchEdges => "Matched CAD edges that lie on each other".into(),
            Repair::Keep => "Kept as it is".into(),
            Repair::ByHand => "Left for the CAD model".into(),
        };
        if self.note.is_empty() {
            format!("{what}.")
        } else {
            format!("{what} ({}).", self.note)
        }
    }
}

/// The repairs applied to a surface, in order (`heal_log`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct HealLog {
    /// The digest of the surface before the first repair, as the file
    /// layer computes it (MurmelCraft: BLAKE3 of the source).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    pub entries: Vec<HealLogEntry>,
}

impl HealLog {
    /// Adds an entry with the next step number.
    pub fn push(&mut self, mut entry: HealLogEntry) {
        entry.step = self.entries.len() as u32 + 1;
        self.entries.push(entry);
    }
}
