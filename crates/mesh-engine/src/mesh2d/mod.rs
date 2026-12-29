//! The 2D mesher in the engine (requirements section 4h, PL-01 to PL-42).
//!
//! A part with one constant section between two flat parallel faces, or a
//! flat part without thickness, is found in a STEP file or in triangles
//! ([`detect`]), its boundaries get names ([`names`]), and the section is
//! meshed in its plane and extruded ([`build`]). The section with its
//! names is a file of its own, `koflcraft.section`, which the engineer
//! edits through the `section.*` tools and `kofl mesh` reads.

pub mod build;
pub mod detect;
pub mod edit;
pub mod names;
pub mod settings;

use mesh_core::units::Units;

use crate::{EngineError, ErrorCode};

/// The section, its settings and the blocks of its mesh live in the crate
/// shared with MurmelCraft (SW-21).
pub use mesh_blocking::section::{
    Boundary, CurveFile, Plane, RecognisedReport, Region, SECTION_FORMAT, SECTION_FORMAT_VERSION,
    Section, Source, blocks, change, thin,
};

pub(crate) fn invalid(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, message)
}

/// The section of a part that was found, with the names proposed for
/// its boundaries.
pub fn section_of(
    found: &detect::Found,
    units: Units,
    kind: &str,
    sha256: Option<String>,
) -> Section {
    Section {
        format: SECTION_FORMAT.to_owned(),
        format_version: SECTION_FORMAT_VERSION,
        source: Source {
            kind: kind.to_owned(),
            sha256,
            recognised: found.recognised.clone(),
        },
        units,
        plane: found.plane,
        thickness: found.thickness,
        confirmed: false,
        regions: vec![Region {
            name: "fluid".to_owned(),
            kind: "fluid".to_owned(),
            material: None,
            loops: (0..found.loops.len()).collect(),
        }],
        boundaries: names::propose(&found.loops),
        loops: found
            .loops
            .iter()
            .map(|l| l.iter().map(CurveFile::of).collect())
            .collect(),
    }
}

/// What a geometry file is to the 2D mesher.
pub enum Part {
    /// One section of a constant thickness, or a flat part.
    Section(Box<Section>, Box<detect::Found>),
    /// Not one: why.
    No(String),
}

/// The section of a STEP file, an STL or a surface file, with the names
/// proposed. `units` is the unit of the triangles' numbers; a STEP file is
/// read in metres.
pub fn part(data: &[u8], units: Units) -> Result<Part, EngineError> {
    let digest = crate::surface::source_digest(data).ok();
    let (found, units, kind) = if crate::step_input::is_step(data) {
        let brep = mesh_geometry::step::read_step(data).map_err(invalid)?;
        (detect::in_step(&brep), Units::Metres, "step")
    } else if crate::surface::is_surface_file(data) {
        let file = crate::surface::read_surface_file(data)?;
        (
            detect::in_triangles(&file.points, &file.triangles),
            units,
            "surface_file",
        )
    } else {
        let (points, triangles, _) =
            mesh_geometry::import_stl_facets(data, mesh_geometry::StlOptions::default())
                .map_err(invalid)?;
        let points: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
        let triangles: Vec<[usize; 3]> = triangles.iter().map(|t| t.vertices).collect();
        (detect::in_triangles(&points, &triangles), units, "stl")
    };
    Ok(match found {
        Ok(found) => Part::Section(
            Box::new(section_of(&found, units, kind, digest)),
            Box::new(found),
        ),
        Err(detect::NotFlat(why)) => Part::No(why),
    })
}

/// The named solids of an ASCII STL (0 for a binary one or a file that
/// cannot be read): more than one means its faces were named for 3D.
pub fn stl_solids(data: &[u8]) -> usize {
    mesh_geometry::import_stl_facets(data, mesh_geometry::StlOptions::default())
        .map(|(_, _, names)| names.len())
        .unwrap_or(0)
}
