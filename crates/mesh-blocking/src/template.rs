//! The templates (BS-03): complete topologies of standard cases, written
//! from a few parameters, and the report of the layout optimisation that
//! some of them run.

use std::collections::BTreeMap;

use mesh_algorithms::block::{self as algo, multi_element, templates, tri_center};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::error::invalid;
use crate::{BlockError, ErrorCode, Reference, TopologyFile, issues_error};
/// A template and its parameters (BS-03).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "template", rename_all = "snake_case", deny_unknown_fields)]
pub enum TemplateConfig {
    /// A rectangular channel along +x, one block.
    Channel {
        length: f64,
        width: f64,
        height: f64,
        /// Cells along x, y, z.
        cells: [usize; 3],
        /// First cell height at the four walls (two-sided tanh).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_spacing: Option<f64>,
    },
    /// A circular pipe along +x: H-core and four O-grid blocks.
    PipeOgrid {
        radius: f64,
        length: f64,
        /// Radius of the core corners over the pipe radius (default 0.55).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        core_fraction: Option<f64>,
        /// Cells along a core side (a quarter of the circumference).
        core_cells: usize,
        radial_cells: usize,
        axial_cells: usize,
        /// First cell height at the wall (geometric growth inward).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_spacing: Option<f64>,
    },
    /// A circular pipe elbow: inlet leg along +x ending at the origin, a
    /// bend about +z through (0, bend_radius, 0), outlet leg; the pipe
    /// O-grid swept along it, walls projected onto cylinders and the torus.
    Elbow {
        radius: f64,
        /// Radius of the bend's centreline.
        bend_radius: f64,
        /// Bend angle in degrees, at most 180.
        angle: f64,
        #[serde(default)]
        inlet_length: f64,
        #[serde(default)]
        outlet_length: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        core_fraction: Option<f64>,
        core_cells: usize,
        radial_cells: usize,
        /// Cells along the centreline in total, shared out by length.
        axial_cells: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_spacing: Option<f64>,
    },
    /// An airfoil C-grid extruded along +z: leading edge at the origin,
    /// chord along +x, a half circle of radius `farfield` about the
    /// trailing edge and wake blocks behind it.
    AirfoilCgrid {
        /// NACA 4-digit designation, e.g. "0012" or "2412" (closed
        /// trailing edge); exactly one of `naca` and `coordinates`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        naca: Option<String>,
        /// A coordinate file (Selig or Lednicer); a blunt trailing edge is
        /// closed by a linear thickness correction.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        coordinates: Option<String>,
        #[serde(default = "one")]
        chord: f64,
        span: f64,
        farfield: f64,
        wake_length: f64,
        /// Cells along each side of the airfoil.
        surface_cells: usize,
        normal_cells: usize,
        wake_cells: usize,
        #[serde(default = "one_cell")]
        span_cells: usize,
        /// First cell height at the airfoil and the wake cut.
        wall_spacing: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        leading_edge_spacing: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        trailing_edge_spacing: Option<f64>,
    },
    /// A multi-element airfoil in a box, extruded along +z: an optional
    /// slat, the main element (leading edge at the origin, chord along +x)
    /// and an optional flap, one behind the other (H-topology, MB1g).
    MultiElementAirfoil {
        main: SectionInput,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        slat: Option<ElementInput>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flap: Option<ElementInput>,
        /// Chord of the main element.
        #[serde(default = "one")]
        chord: f64,
        span: f64,
        /// Distance of the box sides from the main leading edge, in chords.
        farfield: f64,
        /// Box length behind the last trailing edge, in chords.
        wake_length: f64,
        /// Cells along each side of the main element; slat and flap get
        /// this times the square root of their chord ratio.
        surface_cells: usize,
        normal_cells: usize,
        wake_cells: usize,
        #[serde(default = "one_cell")]
        span_cells: usize,
        /// Cells along each nose and blunt trailing edge (default 8).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        thickness_cells: Option<usize>,
        /// Cells along each gap (default a quarter of the surface cells).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gap_cells: Option<usize>,
        /// Cells in front of the first element (default `normal_cells`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        upstream_cells: Option<usize>,
        /// First cell height at the walls.
        wall_spacing: f64,
        /// Blunt trailing-edge thickness over each element's chord
        /// (default 0.005).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        trailing_edge_thickness: Option<f64>,
    },
    /// A triangle extruded along +z as three hexahedra around its centroid
    /// (tri-center, MB1h); sides `walls`, ends `symmetry_low` and
    /// `symmetry_high`.
    Triangle {
        /// Corners in the x-y plane (default an equilateral triangle with
        /// unit sides).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        corners: Option<[[f64; 2]; 3]>,
        /// Cells per corner: the side from corner i to corner j gets
        /// `cells[i] + cells[j]`.
        cells: [usize; 3],
        span: f64,
        #[serde(default = "one_cell")]
        span_cells: usize,
    },
    /// A tetrahedron as four hexahedra around its centroid (MB1h); all
    /// faces `walls`.
    Tetrahedron {
        /// Corners (default a regular tetrahedron with unit edges).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        corners: Option<[[f64; 3]; 4]>,
        /// Cells per corner: the edge from corner i to corner j gets
        /// `cells[i] + cells[j]`.
        cells: [usize; 4],
    },
}

/// An airfoil section: exactly one of a NACA 4-digit designation and a
/// coordinate file (Selig or Lednicer).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SectionInput {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub naca: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coordinates: Option<String>,
}

/// A slat or flap: its section and where it sits (fractions of the main
/// chord; a positive overlap reaches under or over the main element).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ElementInput {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub naca: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coordinates: Option<String>,
    /// Chord over the main chord.
    pub chord: f64,
    /// Degrees: slat nose down, flap trailing edge down.
    pub deflection: f64,
    pub gap: f64,
    pub overlap: f64,
}

impl TemplateConfig {
    /// The coordinate files the template reads.
    pub fn coordinate_files(&self) -> Vec<&str> {
        match self {
            Self::AirfoilCgrid {
                coordinates: Some(path),
                ..
            } => vec![path.as_str()],
            Self::MultiElementAirfoil {
                main, slat, flap, ..
            } => main
                .coordinates
                .iter()
                .chain(slat.iter().flat_map(|e| e.coordinates.iter()))
                .chain(flap.iter().flat_map(|e| e.coordinates.iter()))
                .map(String::as_str)
                .collect(),
            _ => Vec::new(),
        }
    }
}

/// The section of a NACA designation or of a coordinate file's text.
fn section(
    naca: &Option<String>,
    coordinates: &Option<String>,
    texts: &BTreeMap<String, String>,
) -> Result<templates::Section, String> {
    match (naca, coordinates) {
        (Some(n), None) => templates::Naca4::parse(n).map(|s| s.section()),
        (None, Some(path)) => match texts.get(path) {
            Some(text) => {
                templates::Section::from_coordinates(text).map_err(|e| format!("{path}: {e}"))
            }
            None => Err(format!("the coordinate file {path} was not read")),
        },
        _ => Err("an airfoil needs exactly one of naca and coordinates".into()),
    }
}

fn one() -> f64 {
    1.0
}
fn one_cell() -> usize {
    1
}

/// Write the topology of a template (`block.template`).
pub fn template(config: &TemplateConfig) -> Result<TopologyFile, BlockError> {
    template_with(config, &BTreeMap::new())
}

/// As [`template`], with the texts of the airfoil coordinate files that the
/// config names ([`TemplateConfig::coordinate_files`]), by path.
pub fn template_with(
    config: &TemplateConfig,
    texts: &BTreeMap<String, String>,
) -> Result<TopologyFile, BlockError> {
    let (t, name) = match *config {
        TemplateConfig::MultiElementAirfoil {
            ref main,
            ref slat,
            ref flap,
            chord,
            span,
            farfield,
            wake_length,
            surface_cells,
            normal_cells,
            wake_cells,
            span_cells,
            thickness_cells,
            gap_cells,
            upstream_cells,
            wall_spacing,
            trailing_edge_thickness,
        } => {
            let placement = |e: &ElementInput| -> Result<multi_element::Placement, String> {
                Ok(multi_element::Placement {
                    section: section(&e.naca, &e.coordinates, texts)?,
                    chord: e.chord,
                    deflection: e.deflection,
                    gap: e.gap,
                    overlap: e.overlap,
                })
            };
            (
                (|| {
                    let main = section(&main.naca, &main.coordinates, texts)?;
                    let slat = slat.as_ref().map(placement).transpose()?;
                    let flap = flap.as_ref().map(placement).transpose()?;
                    multi_element::multi_element_airfoil(
                        &main,
                        slat.as_ref(),
                        flap.as_ref(),
                        &multi_element::MultiElement {
                            chord,
                            span,
                            farfield,
                            wake: wake_length,
                            surface_cells,
                            normal_cells,
                            wake_cells,
                            span_cells,
                            thickness_cells: thickness_cells.unwrap_or(8),
                            gap_cells: gap_cells.unwrap_or((surface_cells / 4).max(4)),
                            upstream_cells: upstream_cells.unwrap_or(normal_cells),
                            wall_spacing,
                            trailing_edge_thickness: trailing_edge_thickness
                                .unwrap_or(multi_element::TRAILING_EDGE_THICKNESS),
                        },
                    )
                })(),
                "multi_element_airfoil",
            )
        }
        TemplateConfig::AirfoilCgrid {
            ref naca,
            ref coordinates,
            chord,
            span,
            farfield,
            wake_length,
            surface_cells,
            normal_cells,
            wake_cells,
            span_cells,
            wall_spacing,
            leading_edge_spacing,
            trailing_edge_spacing,
        } => (
            section(naca, coordinates, texts).and_then(|section| {
                templates::airfoil_cgrid(
                    &section,
                    &templates::AirfoilCgrid {
                        chord,
                        span,
                        farfield,
                        wake: wake_length,
                        cells: [surface_cells, normal_cells, wake_cells, span_cells],
                        wall_spacing,
                        le_spacing: leading_edge_spacing,
                        te_spacing: trailing_edge_spacing,
                    },
                )
            }),
            "airfoil_cgrid",
        ),
        TemplateConfig::Triangle {
            corners,
            cells,
            span,
            span_cells,
        } => (
            tri_center::triangle(
                corners.unwrap_or([[0.0, 0.0], [1.0, 0.0], [0.5, 0.75f64.sqrt()]]),
                cells,
                span,
                span_cells,
            ),
            "triangle",
        ),
        TemplateConfig::Tetrahedron { corners, cells } => (
            tri_center::tetrahedron(
                corners.unwrap_or_else(tri_center::regular_tetrahedron),
                cells,
            ),
            "tetrahedron",
        ),
        TemplateConfig::Channel {
            length,
            width,
            height,
            cells,
            wall_spacing,
        } => (
            templates::channel([length, width, height], cells, wall_spacing),
            "channel",
        ),
        TemplateConfig::PipeOgrid {
            radius,
            length,
            core_fraction,
            core_cells,
            radial_cells,
            axial_cells,
            wall_spacing,
        } => (
            templates::pipe_ogrid(
                radius,
                length,
                core_fraction.unwrap_or(0.55),
                [core_cells, radial_cells, axial_cells],
                wall_spacing,
            ),
            "pipe_ogrid",
        ),
        TemplateConfig::Elbow {
            radius,
            bend_radius,
            angle,
            inlet_length,
            outlet_length,
            core_fraction,
            core_cells,
            radial_cells,
            axial_cells,
            wall_spacing,
        } => (
            templates::elbow(
                radius,
                bend_radius,
                angle,
                inlet_length,
                outlet_length,
                core_fraction.unwrap_or(0.55),
                [core_cells, radial_cells, axial_cells],
                wall_spacing,
            ),
            "elbow",
        ),
    };
    let t = t.map_err(invalid)?;
    let parameters = serde_json::to_value(config)
        .map_err(|e| BlockError::new(ErrorCode::SerializationFailed, e))?;
    let mut file = TopologyFile::from_topology(
        &t.topology,
        Some(Reference {
            template: name.into(),
            parameters,
            analytic_volume: t.analytic_volume,
            layout: t.layout.as_ref().map(layout_report),
        }),
    );
    if let Some(unoptimised) = &t.unoptimised {
        // split triangle blocks where that measurably helps (MB1h)
        let raw = TopologyFile::from_topology(unoptimised, file.reference.clone());
        let injection = crate::triangle::inject_triangle_splits(
            &raw,
            Some(&file),
            crate::triangle::MAX_SPLITS,
        )?;
        file = injection.file.clone();
        if let Some(layout) = file.reference.as_mut().and_then(|r| r.layout.as_mut()) {
            note_injection(layout, &injection);
        }
    }
    // a template's topology always passes its own check
    algo::check(&file.topology()?).map_err(issues_error)?;
    Ok(file)
}

/// Add the triangle splits kept and the corners left alone (with why) to
/// a layout report, and the grid's quality after them.
pub(crate) fn note_injection(layout: &mut Value, i: &crate::triangle::Injection) {
    layout["after"] = orthogonality_json(&i.after);
    layout["triangle_splits"] = json!({"kept": i.kept, "skipped": i.skipped});
}

fn orthogonality_json(o: &algo::layout::Orthogonality) -> Value {
    json!({"max_nonorthogonality_deg": o.max_deg, "mean_nonorthogonality_deg": o.mean_deg,
           "cells_over_70_deg": o.cells_over_70, "max_growth": o.max_growth,
           "folded_corners": o.folded_corners})
}

/// The layout report as JSON: the grid's non-orthogonality (2D, in the
/// plane of the extrusion) before and after the optimisation.
pub(crate) fn layout_report(r: &algo::layout::LayoutReport) -> Value {
    json!({"parameters": r.parameters, "sweeps": r.sweeps, "trials": r.trials,
           "before": orthogonality_json(&r.before), "after": orthogonality_json(&r.after)})
}
