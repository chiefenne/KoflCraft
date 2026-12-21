//! A zone's periodic unit cell with its report (PS-42, PS-43, PS-49): solid
//! fraction, porosity, wetted area, area density, hydraulic diameter,
//! and per family the numbers a design is judged by: a sheet's measured
//! mean wall thickness against the wall set, a honeycomb's measured open
//! frontal area and hydraulic diameter against the closed forms.

use serde::Serialize;

use crate::cell::{Grid, Surface, extract, sample};
use crate::file::{Generator, Units, Zone};
use crate::honeycomb::HoneycombNumbers;
use crate::tpms::{Form, Tpms};

pub const REPORT_FORMAT: &str = "koflcraft.porous-cell";
pub const REPORT_VERSION: &str = "1.0";
/// The most grid nodes one unit cell may sample.
pub const MAX_NODES: usize = 1 << 24;
/// Default grid cubes along the shortest period.
pub const DEFAULT_RESOLUTION: usize = 32;

/// What to extract.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellRequest {
    /// Periods along each lattice axis (honeycombs: x and y; z is
    /// `length`).
    pub cells: [usize; 3],
    /// Grid cubes along the shortest period.
    pub resolution: usize,
    /// Honeycomb only: the channel length of the piece; default the
    /// longer of the two periods.
    pub length: Option<f64>,
}

impl Default for CellRequest {
    fn default() -> Self {
        Self {
            cells: [1, 1, 1],
            resolution: DEFAULT_RESOLUTION,
            length: None,
        }
    }
}

/// A sheet's measured wall.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SheetReport {
    pub wall_set: f64,
    /// Area of the mid surface (the zero set) in the box.
    pub mid_surface_area: f64,
    /// Solid volume over mid surface area.
    pub mean_thickness: f64,
    /// (mean_thickness - wall_set) / wall_set.
    pub thickness_deviation: f64,
}

/// A honeycomb's measured numbers beside the closed forms.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct HoneycombReport {
    pub shape: String,
    pub pitch: [f64; 2],
    pub wall: f64,
    pub fillet: f64,
    pub cpsi: f64,
    pub open_frontal_area: f64,
    pub open_frontal_area_closed_form: f64,
    pub hydraulic_diameter: f64,
    pub hydraulic_diameter_closed_form: f64,
    pub geometric_surface_area: f64,
    pub geometric_surface_area_closed_form: f64,
}

/// The report of `porous.cell`.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CellReport {
    pub format: &'static str,
    pub format_version: &'static str,
    pub zone: String,
    pub family: &'static str,
    /// TPMS type or honeycomb shape.
    pub kind: String,
    /// sheet, network, surface, or channels.
    pub form: &'static str,
    pub units: &'static str,
    pub box_min: [f64; 3],
    pub box_max: [f64; 3],
    pub cells: [usize; 3],
    pub grid_cubes: [usize; 3],
    pub triangles: usize,
    pub wall_triangles: usize,
    /// Whether the solid is a closed, consistently oriented surface
    /// (open_edges = 0). A surface-only form is an open shell.
    pub closed: bool,
    pub open_edges: usize,
    pub box_volume: f64,
    pub solid_volume: f64,
    pub solid_fraction: f64,
    pub porosity: f64,
    pub wetted_area: f64,
    /// Wetted area per box volume (1 / file unit).
    pub area_density: f64,
    /// 4 × fluid volume / wetted area.
    pub hydraulic_diameter: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sheet: Option<SheetReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub honeycomb: Option<HoneycombReport>,
}

/// A unit cell and its report.
#[derive(Clone, Debug, PartialEq)]
pub struct UnitCell {
    pub surface: Surface,
    pub report: CellReport,
}

/// Why a unit cell was not made.
#[derive(Clone, Debug, PartialEq)]
pub enum CellError {
    /// The grid would sample more than [`MAX_NODES`] nodes.
    TooLarge { nodes: usize },
    /// A request value is out of range.
    Request(String),
}

impl std::fmt::Display for CellError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TooLarge { nodes } => write!(
                f,
                "the grid would sample {nodes} nodes, more than {MAX_NODES}; \
                 lower the resolution or the number of cells"
            ),
            Self::Request(m) => f.write_str(m),
        }
    }
}

/// The box and grid of a request, without sampling anything (also the
/// effect estimate of the tool).
pub fn plan(generator: &Generator, request: &CellRequest) -> Result<Grid, CellError> {
    if request.cells.iter().any(|&c| c == 0 || c > 64) {
        return Err(CellError::Request(
            "cells must be 1 to 64 along each axis".into(),
        ));
    }
    if !(4..=512).contains(&request.resolution) {
        return Err(CellError::Request("resolution must be 4 to 512".into()));
    }
    let period = generator.period();
    let shortest = period
        .iter()
        .flatten()
        .fold(f64::INFINITY, |a, &b| a.min(b));
    let h = shortest / request.resolution as f64;
    let mut hi = [0.0; 3];
    let mut cubes = [0usize; 3];
    for a in 0..3 {
        match period[a] {
            Some(p) => {
                hi[a] = p * request.cells[a] as f64;
                cubes[a] = ((hi[a] / h).round() as usize).max(2);
            }
            None => {
                let longest = period.iter().flatten().fold(0.0_f64, |a, &b| a.max(b));
                let len = request.length.unwrap_or(longest);
                if !(len.is_finite() && len > 0.0) {
                    return Err(CellError::Request("length must be positive".into()));
                }
                hi[a] = len;
                // The field does not change along the channels, so two
                // layers of cubes give the exact walls.
                cubes[a] = 2;
            }
        }
    }
    if request.length.is_some() && period.iter().all(Option::is_some) {
        return Err(CellError::Request(
            "length is only for honeycombs (the channel length of the piece)".into(),
        ));
    }
    let grid = Grid {
        lo: [0.0; 3],
        hi,
        cubes,
    };
    let nodes = (cubes[0] + 1)
        .saturating_mul(cubes[1] + 1)
        .saturating_mul(cubes[2] + 1);
    if nodes > MAX_NODES {
        return Err(CellError::TooLarge { nodes });
    }
    Ok(grid)
}

/// Extract a zone's unit cell in its lattice frame and measure it.
pub fn unit_cell(zone: &Zone, units: Units, request: &CellRequest) -> Result<UnitCell, CellError> {
    let generator = &zone.generator;
    let grid = plan(generator, request)?;
    let surface_only = matches!(
        generator,
        Generator::Tpms(Tpms {
            form: Form::Surface,
            ..
        })
    );
    let values = sample(&grid, &|p| generator.solid(p));
    let surface = extract(&grid, &values, !surface_only);
    let box_volume = (0..3).map(|a| grid.hi[a] - grid.lo[a]).product::<f64>();
    let wetted = surface.wall_area();
    let open_edges = surface.open_edges();
    let solid = if surface_only { 0.0 } else { surface.volume() };
    let fluid = box_volume - solid;
    let mut report = CellReport {
        format: REPORT_FORMAT,
        format_version: REPORT_VERSION,
        zone: zone.name.clone(),
        family: generator.family(),
        kind: String::new(),
        form: "channels",
        units: units.name(),
        box_min: grid.lo,
        box_max: grid.hi,
        cells: request.cells,
        grid_cubes: grid.cubes,
        triangles: surface.triangles.len(),
        wall_triangles: surface.wall_triangles,
        closed: open_edges == 0 && !surface_only,
        open_edges,
        box_volume,
        solid_volume: solid,
        solid_fraction: solid / box_volume,
        porosity: fluid / box_volume,
        wetted_area: wetted,
        area_density: wetted / box_volume,
        hydraulic_diameter: if wetted > 0.0 {
            4.0 * fluid / wetted
        } else {
            0.0
        },
        sheet: None,
        honeycomb: None,
    };
    match generator {
        Generator::Tpms(t) => {
            report.kind = t.kind.name().to_string();
            report.form = t.form.name();
            if let Form::Sheet { wall } = t.form {
                let mid = Tpms {
                    form: Form::Surface,
                    ..t.clone()
                };
                let mid_values = sample(&grid, &|p| mid.solid(p));
                let area = extract(&grid, &mid_values, false).wall_area();
                let mean = if area > 0.0 { solid / area } else { 0.0 };
                report.sheet = Some(SheetReport {
                    wall_set: wall,
                    mid_surface_area: area,
                    mean_thickness: mean,
                    thickness_deviation: (mean - wall) / wall,
                });
            }
        }
        Generator::Honeycomb(h) => {
            report.kind = h.shape.name().to_string();
            let n: HoneycombNumbers = h.numbers(units.mm());
            report.honeycomb = Some(HoneycombReport {
                shape: h.shape.name().to_string(),
                pitch: h.pitch,
                wall: h.wall,
                fillet: h.fillet,
                cpsi: n.cpsi,
                open_frontal_area: report.porosity,
                open_frontal_area_closed_form: n.open_frontal_area,
                hydraulic_diameter: report.hydraulic_diameter,
                hydraulic_diameter_closed_form: n.hydraulic_diameter,
                geometric_surface_area: report.area_density,
                geometric_surface_area_closed_form: n.geometric_surface_area,
            });
        }
    }
    Ok(UnitCell { surface, report })
}

impl CellReport {
    /// The report as TOML text.
    pub fn to_toml(&self) -> String {
        toml::to_string(self).unwrap_or_else(|e| format!("# report could not be written: {e}\n"))
    }
}
