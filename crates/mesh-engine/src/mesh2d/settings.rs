//! The settings of the 2D mesher as the engine reads them: the settings
//! file holds the keys of every mesher, and those of the 2D one are handed
//! to the crate shared with MurmelCraft (`mesh_blocking::section`), which
//! works out the [`Plan`].

pub use mesh_blocking::section::settings::*;

use super::{Section, invalid};
use crate::EngineError;
use crate::settings::MeshSettings;

/// The keys of the settings that only the 3D meshers know.
fn only_3d(s: &MeshSettings) -> Option<&'static str> {
    let d = MeshSettings::default();
    if s.resolution.is_some() {
        Some("resolution")
    } else if !s.size.sources.is_empty() || !s.size.frames.is_empty() {
        Some("size.sources")
    } else if !s.layers.yield_on.is_empty() {
        Some("layers.yield_on")
    } else if s.layers.openings != d.layers.openings {
        Some("layers.openings")
    } else if s.mesher != d.mesher {
        Some("mesher")
    } else if !s.shells.is_empty() {
        Some("shells")
    } else if s.zones.is_some() {
        Some("zones")
    } else if s.domains.is_some() {
        Some("domains")
    } else if s.advanced != d.advanced {
        Some("advanced")
    } else if s.output.full_part.is_some() {
        Some("output.full_part")
    } else {
        None
    }
}

/// What the settings come to for a section. `level` is the level asked for
/// on the command line; the settings' own is taken without it.
pub fn plan(
    section: &Section,
    s: &MeshSettings,
    level: Option<Level>,
) -> Result<Plan, EngineError> {
    if let Some(key) = only_3d(s) {
        return Err(invalid(format!(
            "{key} is a setting of the 3D meshers, and this part is meshed in 2D; the 2D keys are size.level, size.min, size.max, layers.count, layers.first_height, layers.growth, layers.none_on and the object mesh2d (docs/meshing-guide.md)"
        )));
    }
    let taken = SectionSettings {
        size: Sizes {
            level: s.size.level,
            min: s.size.min,
            max: s.size.max,
        },
        layers: Layers {
            count: s.layers.count,
            first_height: s.layers.first_height,
            growth: s.layers.growth,
            none_on: s.layers.none_on.clone(),
        },
        mesh2d: s.mesh2d.clone(),
    };
    Ok(mesh_blocking::section::settings::plan(
        section, &taken, level,
    )?)
}
