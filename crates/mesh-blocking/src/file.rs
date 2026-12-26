//! The topology file `koflcraft.block-topology` (BS-02): its entries as
//! serde types, and the way between the file and the in-memory topology.

use mesh_algorithms::block::{self as algo, BlockGrid};
use mesh_core::block::{
    BlockSpec, BlockTopology, CadSelection, Curve, Distribution, EdgeEnd, EdgeSpec, Exact,
    JunctionSpec, MeshSurface, PatchSpec, Surface, SurfaceSpec,
};
use mesh_core::geometry::Vec3;
use mesh_core::patch::{Pairing, PatchRole, ZoneKind, ZoneTag, handoff_name};
use mesh_core::units::Units;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::error::invalid;
use crate::recipe::{self, Tie, Way};
use crate::{BlockError, ErrorCode};

pub const TOPOLOGY_FORMAT: &str = "koflcraft.block-topology";
/// The version of a file with none of the entries below: the first one.
pub const TOPOLOGY_PLAIN_VERSION: &str = "1.0";
/// The version of a topology with periodic pairs (BS-26): a reader of
/// version 1.0 would take the pair's patches for plain boundaries.
pub const TOPOLOGY_PAIR_VERSION: &str = "1.1";
/// The version of a topology that says what its zones are (MD-07); it may
/// have periodic pairs too.
pub const TOPOLOGY_ZONE_VERSION: &str = "1.2";
/// The version that adds the recipes of the blocking editor
/// ([`crate::recipe`], BS-42); it may have periodic pairs and zones too. A file is written at the lowest version that holds it
/// ([`TopologyFile::settle_version`]). Builds of the editor before the
/// recipes and the pairs came together wrote recipes as 1.1; those files
/// are read as they are and written as 1.3.
pub const TOPOLOGY_RECIPE_VERSION: &str = "1.3";
/// The newest version read and written: 1.4 adds the unit of the lengths
/// (`units`); it may have all the others too.
pub const TOPOLOGY_FORMAT_VERSION: &str = "1.4";
/// Every version this crate reads.
pub const TOPOLOGY_FORMAT_VERSIONS: [&str; 5] = [
    TOPOLOGY_PLAIN_VERSION,
    TOPOLOGY_PAIR_VERSION,
    TOPOLOGY_ZONE_VERSION,
    TOPOLOGY_RECIPE_VERSION,
    TOPOLOGY_FORMAT_VERSION,
];

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum CurveFile {
    Line,
    Arc {
        through: [f64; 3],
    },
    /// Natural cubic spline through these points between the two vertices.
    Spline {
        through: Vec<[f64; 3]>,
    },
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "law", rename_all = "snake_case", deny_unknown_fields)]
pub enum DistributionFile {
    Uniform,
    /// Exactly one of `first` (at the edge's first vertex) and `last`.
    Geometric {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        first: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        last: Option<f64>,
    },
    Tanh {
        first: f64,
        last: f64,
    },
    /// Cells growing from each end that has a first cell, by that end's
    /// ratio, up to the largest cell, even between (BS-06). An end without
    /// a cell is free; a ratio needs its cell.
    Growth {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        first: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        first_ratio: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        last: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        last_ratio: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        largest: Option<f64>,
    },
    /// The node positions as fractions 0 … 1 of the edge length, one per
    /// node: the edge has one cell fewer than the table has entries.
    Tabulated {
        fractions: Vec<f64>,
    },
}

/// The law of a file edge, checked: a geometric law needs exactly one
/// end, a growth law a ratio for each end cell and no ratio without one.
pub fn core_distribution(d: &DistributionFile) -> Result<Distribution, String> {
    Ok(match d {
        DistributionFile::Uniform => Distribution::Uniform,
        &DistributionFile::Geometric {
            first: Some(spacing),
            last: None,
        } => Distribution::Geometric {
            spacing,
            at: EdgeEnd::Start,
        },
        &DistributionFile::Geometric {
            first: None,
            last: Some(spacing),
        } => Distribution::Geometric {
            spacing,
            at: EdgeEnd::End,
        },
        DistributionFile::Geometric { .. } => {
            return Err("a geometric law needs exactly one of first and last".into());
        }
        &DistributionFile::Tanh { first, last } => Distribution::Tanh { first, last },
        &DistributionFile::Growth {
            first,
            first_ratio,
            last,
            last_ratio,
            largest,
        } => {
            let ratio = |cell: Option<f64>, ratio: Option<f64>, end: &str| match (cell, ratio) {
                (Some(_), Some(r)) => Ok(r),
                (None, None) => Ok(1.0),
                (Some(_), None) => Err(format!("a growth law with a {end} cell needs {end}_ratio")),
                (None, Some(_)) => Err(format!(
                    "a growth law has {end}_ratio but no {end} cell (leave both out for a free end)"
                )),
            };
            Distribution::Growth {
                first,
                first_ratio: ratio(first, first_ratio, "first")?,
                last,
                last_ratio: ratio(last, last_ratio, "last")?,
                largest,
            }
        }
        DistributionFile::Tabulated { fractions } => Distribution::Tabulated {
            fractions: fractions.as_slice().into(),
        },
    })
}

/// The law of a file's edge, or the edge and what is wrong with its law.
fn edge_law(e: &EdgeFile) -> Result<Distribution, BlockError> {
    core_distribution(&e.distribution)
        .map_err(|why| invalid(format!("edge {:?}: {why}", e.vertices)))
}

/// The law of an edge as the topology file writes it.
pub fn distribution_file(d: Distribution) -> DistributionFile {
    match d {
        Distribution::Uniform => DistributionFile::Uniform,
        Distribution::Geometric { spacing, at } => DistributionFile::Geometric {
            first: (at == EdgeEnd::Start).then_some(spacing),
            last: (at == EdgeEnd::End).then_some(spacing),
        },
        Distribution::Tanh { first, last } => DistributionFile::Tanh { first, last },
        Distribution::Growth {
            first,
            first_ratio,
            last,
            last_ratio,
            largest,
        } => DistributionFile::Growth {
            first,
            first_ratio: first.map(|_| first_ratio),
            last,
            last_ratio: last.map(|_| last_ratio),
            largest,
        },
        Distribution::Tabulated { fractions } => DistributionFile::Tabulated {
            fractions: fractions.to_vec(),
        },
    }
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct EdgeFile {
    pub vertices: [usize; 2],
    #[serde(default = "line")]
    pub curve: CurveFile,
    #[serde(default = "uniform")]
    pub distribution: DistributionFile,
    /// How the edge finds its way on the geometry (1.3); its path is
    /// `curve`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<Way>,
    /// Points the way passes through, in order from `vertices[0]` (1.3).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub must_pass: Vec<[f64; 3]>,
}

impl EdgeFile {
    /// A straight edge with a uniform law and no recipe.
    pub fn line(vertices: [usize; 2]) -> Self {
        Self {
            vertices,
            curve: CurveFile::Line,
            distribution: DistributionFile::Uniform,
            way: None,
            must_pass: Vec::new(),
        }
    }

    /// Whether the entry says more than a straight, uniform edge.
    pub fn is_plain(&self) -> bool {
        self.curve == CurveFile::Line
            && self.distribution == DistributionFile::Uniform
            && self.way.is_none()
            && self.must_pass.is_empty()
    }
}

fn line() -> CurveFile {
    CurveFile::Line
}
fn uniform() -> DistributionFile {
    DistributionFile::Uniform
}
fn fluid() -> String {
    "fluid".into()
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct BlockFile {
    pub vertices: [usize; 8],
    pub cells: [usize; 3],
    #[serde(default = "fluid")]
    pub domain: String,
    /// The block's own name, for lists, messages and the tree (1.3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PatchFile {
    pub name: String,
    /// The role; from the name when absent (BC-04).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<PatchRole>,
    pub faces: Vec<[usize; 4]>,
    /// The partner and the motion that carries this patch onto it, for
    /// the role periodic (BC-04, BS-26): the partner names this patch back
    /// with the motion back, and the two sides repeat block for block.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub periodic: Option<Pairing>,
}

/// A surface in the file: analytic, the facets of STL patches, or the
/// exact faces of a STEP model.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SurfaceShape {
    /// The facets of an STL or surface file (B2, BS-07): those of the
    /// named `patches` (STL solids, the surface file's patches, or the
    /// patches of `patch_map`), or all. `file` and `patch_map` are read
    /// relative to the topology file's folder.
    Stl {
        file: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        patch_map: Option<String>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        patches: Vec<String>,
    },
    /// The exact faces of a STEP file (B2, STP-07): those of the named
    /// `bodies` (all bodies when empty) and of them the faces numbered
    /// `faces` in the file's reading order (all when empty; `step.inspect`
    /// lists them). `file` is read relative to the topology file's folder.
    Step {
        file: String,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        bodies: Vec<String>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        faces: Vec<usize>,
    },
    Cylinder {
        point: [f64; 3],
        axis: [f64; 3],
        radius: f64,
    },
    Torus {
        centre: [f64; 3],
        axis: [f64; 3],
        major: f64,
        minor: f64,
    },
}

impl SurfaceShape {
    /// The files the surface reads (relative to the topology's folder).
    pub fn files(&self) -> Vec<&String> {
        match self {
            Self::Stl {
                file, patch_map, ..
            } => std::iter::once(file).chain(patch_map).collect(),
            Self::Step { file, .. } => vec![file],
            _ => Vec::new(),
        }
    }

    /// An STL or a STEP surface (one of the topology's `meshes`).
    pub fn is_mesh(&self) -> bool {
        matches!(self, Self::Stl { .. } | Self::Step { .. })
    }
}

/// A surface and the boundary block faces projected onto it (BS-07).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SurfaceFile {
    pub name: String,
    pub shape: SurfaceShape,
    pub faces: Vec<[usize; 4]>,
    /// The engineer's keep-or-relax choices for the edges of an STL or
    /// STEP surface (virtual topology); every other edge has its automatic
    /// class, which `block.check` lists with its reason.
    #[serde(default, skip_serializing_if = "EdgeChoices::is_empty")]
    pub edges: EdgeChoices,
}

/// Edges of a surface the engineer keeps exact or lets the grid cross:
/// STEP edge numbers, or STL crease numbers as `block.check` lists them.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct EdgeChoices {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub keep: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub relax: Vec<usize>,
}

impl EdgeChoices {
    pub fn is_empty(&self) -> bool {
        self.keep.is_empty() && self.relax.is_empty()
    }
}

/// Where a topology came from and what its shape's analytic volume is.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub template: String,
    pub parameters: Value,
    pub analytic_volume: f64,
    /// What the layout optimisation of the template changed (MB1g).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layout: Option<Value>,
}

/// The state of a proposed topology (BS-22, BS-30): `kofl mesh` grids it
/// only once the engineer has confirmed it (`kofl mesh ... --confirm`,
/// `block.confirm`). A topology without this state is an ordinary one.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ProposalState {
    pub confirmed: bool,
    /// Whether every region of the part is blocked; the report lists the
    /// regions that are not.
    pub complete: bool,
    /// The picture and the report written with the proposal, beside it.
    pub picture: String,
    pub report: String,
}

/// The file `koflcraft.block-topology` (BS-02).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TopologyFile {
    pub format: String,
    pub format_version: String,
    /// The unit of the lengths of the file (1.4); metres when absent. The
    /// mesh of the blocks is written in metres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<Units>,
    pub vertices: Vec<[f64; 3]>,
    /// The tie of each tied corner, by vertex index (1.3); a corner
    /// without one is free.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub ties: std::collections::BTreeMap<usize, Tie>,
    #[serde(default)]
    pub edges: Vec<EdgeFile>,
    pub blocks: Vec<BlockFile>,
    pub patches: Vec<PatchFile>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surfaces: Vec<SurfaceFile>,
    /// T-junctions (BS-21): block edges that pass through vertices.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub junctions: Vec<JunctionFile>,
    /// Non-conformal interfaces (BS-16): pairs of patches on one block face
    /// whose grids need not match; KoflCraft joins them into polyhedra.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub interfaces: Vec<InterfaceFile>,
    /// Blocks whose grid nodes keep their azimuth about an axis (a valve
    /// and its seat): the variational grid holds each node on its meridian
    /// plane; the report gives the azimuthal deviation.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub revolutions: Vec<RevolutionFile>,
    /// What the domains of the blocks are: their kind and their material
    /// (MD-07). A domain without an entry is a zone nothing is said about.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub zones: Vec<ZoneFile>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<Reference>,
    /// Set on a topology that `block.propose` wrote: whether the engineer
    /// has confirmed it (BS-30).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proposal: Option<ProposalState>,
    /// The facets read for the STL surfaces (name, vertices, triangles),
    /// by `mesh_engine::block::load_meshes`; not part of the file.
    #[serde(skip)]
    pub meshes: Vec<(String, Vec<Vec3>, Vec<[usize; 3]>)>,
    /// The exact faces read for the STEP surfaces (name, geometry), by
    /// `mesh_engine::block::load_meshes`; their `meshes` entries hold sample
    /// points. Not part of the file.
    #[serde(skip)]
    pub exact: Vec<(String, Exact)>,
}

/// What a domain of the blocks is: a fluid, a solid or porous, and the name
/// of its material. The material is a tag FoehnCraft gives properties to;
/// KoflCraft sets none.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ZoneFile {
    /// The `domain` of the blocks it speaks about.
    pub name: String,
    pub kind: ZoneKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
}

/// Blocks of the file whose grid is rotationally symmetric about an axis
/// (through `point` along `axis`): their nodes stay on meridian planes.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RevolutionFile {
    pub name: String,
    pub point: [f64; 3],
    pub axis: [f64; 3],
    pub blocks: Vec<usize>,
}

/// A non-conformal interface in the file: `coarse` names the patch that is
/// one whole block face, `fine` the patch of the faces on its other side.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct InterfaceFile {
    pub coarse: String,
    pub fine: String,
}

/// A T-junction in the file: the block edge `edge` passes through the
/// vertices `through`, in order from `edge[0]`.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct JunctionFile {
    pub edge: [usize; 2],
    pub through: Vec<usize>,
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn a3(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

impl TopologyFile {
    /// The revolutions name existing blocks, each once, about an axis of
    /// non-zero length, under names of their own.
    fn check_revolutions(&self) -> Result<(), BlockError> {
        let mut names = std::collections::HashSet::new();
        for r in &self.revolutions {
            if r.name.is_empty() || !names.insert(r.name.as_str()) {
                return Err(invalid(format!(
                    "revolution {:?}: every revolution needs a name of its own",
                    r.name
                )));
            }
            if !r.point.iter().chain(&r.axis).all(|x| x.is_finite()) || v3(r.axis).length() <= 0.0 {
                return Err(invalid(format!(
                    "revolution {:?}: the point and the axis must be finite, the axis not zero",
                    r.name
                )));
            }
            let mut seen = std::collections::HashSet::new();
            for &b in &r.blocks {
                if b >= self.blocks.len() || !seen.insert(b) {
                    return Err(invalid(format!(
                        "revolution {:?}: block {b} is not a block of the topology or is named twice",
                        r.name
                    )));
                }
            }
        }
        Ok(())
    }

    /// Every zone names a domain of the blocks, each once, and has a
    /// material name if any that is not empty.
    fn check_zones(&self) -> Result<(), BlockError> {
        let mut seen = std::collections::HashSet::new();
        for z in &self.zones {
            if !self.blocks.iter().any(|b| b.domain == z.name) {
                return Err(invalid(format!(
                    "zone {:?}: no block has this domain",
                    z.name
                )));
            }
            if !seen.insert(z.name.as_str()) {
                return Err(invalid(format!("zone {:?} is named twice", z.name)));
            }
            if z.name != handoff_name(&z.name) {
                return Err(invalid(format!(
                    "zone {:?}: a zone name has only letters, digits, _ and -, as the solver mesh names it",
                    z.name
                )));
            }
            let tag = |m: &String| {
                !m.trim().is_empty()
                    && !m.contains(|c: char| c == ';' || c == '=' || c.is_control())
            };
            if z.material.as_ref().is_some_and(|m| !tag(m)) {
                return Err(invalid(format!(
                    "zone {:?}: a material is a name without ; and =, or left out",
                    z.name
                )));
            }
        }
        Ok(())
    }

    /// The solid domains.
    pub fn solids(&self) -> Vec<String> {
        self.zones
            .iter()
            .filter(|z| z.kind == ZoneKind::Solid)
            .map(|z| z.name.clone())
            .collect()
    }

    /// The kind and material of each zone of `names`; empty when the file
    /// says nothing about its zones.
    pub fn zone_tags(&self, names: &[String]) -> Vec<ZoneTag> {
        if self.zones.is_empty() {
            return Vec::new();
        }
        names
            .iter()
            .map(|n| match self.zones.iter().find(|z| z.name == *n) {
                Some(z) => ZoneTag {
                    kind: Some(z.kind),
                    material: z.material.clone(),
                },
                None => ZoneTag::default(),
            })
            .collect()
    }

    /// The grid nodes of every revolution's blocks, as the smoother's
    /// meridian holds.
    pub fn revolutions(&self, grid: &BlockGrid) -> Vec<algo::attach::Revolution> {
        self.revolutions
            .iter()
            .map(|r| algo::attach::Revolution {
                point: v3(r.point),
                axis: v3(r.axis),
                nodes: revolution_nodes(grid, &r.blocks),
            })
            .collect()
    }

    /// The lowest version that holds the file: 1.4 with a unit, else 1.3
    /// with a recipe, else 1.2 with a zone, else 1.1 with a periodic pair,
    /// else 1.0, so a file stays readable by every build that knows its
    /// entries.
    pub fn needed_version(&self) -> &'static str {
        if self.units.is_some() {
            TOPOLOGY_FORMAT_VERSION
        } else if recipe::has_recipes(self) {
            TOPOLOGY_RECIPE_VERSION
        } else if !self.zones.is_empty() {
            TOPOLOGY_ZONE_VERSION
        } else if self.patches.iter().any(|p| p.periodic.is_some()) {
            TOPOLOGY_PAIR_VERSION
        } else {
            TOPOLOGY_PLAIN_VERSION
        }
    }

    /// Set `format_version` to [`Self::needed_version`].
    pub fn settle_version(&mut self) {
        self.format_version = self.needed_version().into();
    }

    /// The file as it is written: at the version it needs, pretty JSON
    /// with a final newline.
    pub fn to_text(&self) -> Result<String, BlockError> {
        let mut settled = self.clone();
        settled.settle_version();
        serde_json::to_string_pretty(&settled)
            .map(|t| t + "\n")
            .map_err(|e| BlockError::new(ErrorCode::SerializationFailed, e))
    }

    /// The entries the file must have whole before anything reads it: the
    /// format and its version, the revolutions, the zones, the recipes and
    /// the edge laws ([`TopologyFile::topology`] checks the same first).
    /// Reads no wall, and leaves the periodic pairs to the whole check:
    /// their two sides differ while one of them is dragged.
    pub(crate) fn check_entries(&self) -> Result<(), BlockError> {
        self.check_format()?;
        self.check_revolutions()?;
        self.check_zones()?;
        recipe::check(self)?;
        for e in &self.edges {
            edge_law(e)?;
        }
        Ok(())
    }

    fn check_format(&self) -> Result<(), BlockError> {
        if self.format != TOPOLOGY_FORMAT {
            return Err(invalid(format!("the file is not a {TOPOLOGY_FORMAT}")));
        }
        if !TOPOLOGY_FORMAT_VERSIONS.contains(&self.format_version.as_str()) {
            return Err(BlockError::new(
                ErrorCode::UnsupportedSchema,
                format!(
                    "{TOPOLOGY_FORMAT} version {} is not supported (this build reads {})",
                    self.format_version,
                    TOPOLOGY_FORMAT_VERSIONS.join(" and ")
                ),
            ));
        }
        let has = |entries: &str, version: &str| {
            BlockError::new(
                ErrorCode::UnsupportedSchema,
                format!(
                    "a {TOPOLOGY_FORMAT} with {entries} has the version {version}, not {}",
                    self.format_version
                ),
            )
        };
        let says = self.format_version.as_str();
        if self.patches.iter().any(|p| p.periodic.is_some()) && says == TOPOLOGY_PLAIN_VERSION {
            return Err(has("periodic pairs", TOPOLOGY_PAIR_VERSION));
        }
        if !self.zones.is_empty()
            && (says == TOPOLOGY_PLAIN_VERSION || says == TOPOLOGY_PAIR_VERSION)
        {
            return Err(has("zones", TOPOLOGY_ZONE_VERSION));
        }
        // 1.1 is what the first builds of the editor wrote
        if recipe::has_recipes(self)
            && (says == TOPOLOGY_PLAIN_VERSION || says == TOPOLOGY_ZONE_VERSION)
        {
            return Err(has(
                "ties, edge ways, must-pass points or block names",
                TOPOLOGY_RECIPE_VERSION,
            ));
        }
        if self.units.is_some() && says != TOPOLOGY_FORMAT_VERSION {
            return Err(has("units", TOPOLOGY_FORMAT_VERSION));
        }
        Ok(())
    }

    /// The in-memory topology; format, version, edge laws, the zones, the
    /// periodic pairs and the recipes are checked.
    pub fn topology(&self) -> Result<BlockTopology, BlockError> {
        self.check_entries()?;
        crate::periodic::pairs(self)?;
        let edges = self
            .edges
            .iter()
            .map(|e| {
                let distribution = edge_law(e)?;
                Ok(EdgeSpec {
                    vertices: e.vertices,
                    curve: match &e.curve {
                        CurveFile::Line => Curve::Line,
                        CurveFile::Arc { through } => Curve::Arc {
                            through: v3(*through),
                        },
                        CurveFile::Spline { through } => Curve::Spline {
                            through: through.iter().copied().map(v3).collect(),
                        },
                    },
                    distribution,
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(BlockTopology {
            vertices: self.vertices.iter().copied().map(v3).collect(),
            edges,
            blocks: self
                .blocks
                .iter()
                .map(|b| BlockSpec {
                    vertices: b.vertices,
                    cells: b.cells,
                    domain: b.domain.clone(),
                })
                .collect(),
            patches: self
                .patches
                .iter()
                .map(|p| PatchSpec {
                    name: p.name.clone(),
                    faces: p.faces.clone(),
                })
                .collect(),
            surfaces: self
                .surfaces
                .iter()
                .map(|s| SurfaceSpec {
                    name: s.name.clone(),
                    surface: match s.shape {
                        SurfaceShape::Stl { .. } | SurfaceShape::Step { .. } => Surface::Mesh {
                            index: self.mesh_index(&s.name),
                        },
                        SurfaceShape::Cylinder {
                            point,
                            axis,
                            radius,
                        } => Surface::Cylinder {
                            point: v3(point),
                            axis: v3(axis),
                            radius,
                        },
                        SurfaceShape::Torus {
                            centre,
                            axis,
                            major,
                            minor,
                        } => Surface::Torus {
                            centre: v3(centre),
                            axis: v3(axis),
                            major,
                            minor,
                        },
                    },
                    faces: s.faces.clone(),
                })
                .collect(),
            junctions: self
                .junctions
                .iter()
                .map(|j| JunctionSpec {
                    edge: j.edge,
                    through: j.through.clone(),
                })
                .collect(),
            meshes: self
                .surfaces
                .iter()
                .filter_map(|s| match &s.shape {
                    SurfaceShape::Stl {
                        file,
                        patch_map,
                        patches,
                    } => {
                        let read = self.meshes.iter().find(|m| m.0 == s.name);
                        Some(MeshSurface {
                            file: file.clone(),
                            patch_map: patch_map.clone(),
                            patches: patches.clone(),
                            vertices: read.map(|m| m.1.clone()).unwrap_or_default(),
                            triangles: read.map(|m| m.2.clone()).unwrap_or_default(),
                            cad: None,
                            exact: None,
                            keep: s.edges.keep.clone(),
                            relax: s.edges.relax.clone(),
                        })
                    }
                    SurfaceShape::Step {
                        file,
                        bodies,
                        faces,
                    } => {
                        let read = self.meshes.iter().find(|m| m.0 == s.name);
                        Some(MeshSurface {
                            file: file.clone(),
                            vertices: read.map(|m| m.1.clone()).unwrap_or_default(),
                            cad: Some(CadSelection {
                                bodies: bodies.clone(),
                                faces: faces.clone(),
                            }),
                            exact: self
                                .exact
                                .iter()
                                .find(|m| m.0 == s.name)
                                .map(|m| m.1.clone()),
                            keep: s.edges.keep.clone(),
                            relax: s.edges.relax.clone(),
                            ..MeshSurface::default()
                        })
                    }
                    _ => None,
                })
                .collect(),
        })
    }

    /// The index of STL or STEP surface `name` among the file's STL and
    /// STEP surfaces.
    fn mesh_index(&self, name: &str) -> usize {
        self.surfaces
            .iter()
            .filter(|s| s.shape.is_mesh())
            .position(|s| s.name == name)
            .unwrap_or(usize::MAX)
    }

    /// The file of an in-memory topology, with where it came from.
    pub fn from_topology(t: &BlockTopology, reference: Option<Reference>) -> Self {
        Self {
            revolutions: Vec::new(),
            zones: Vec::new(),
            proposal: None,
            units: None,
            format: TOPOLOGY_FORMAT.into(),
            format_version: TOPOLOGY_PLAIN_VERSION.into(),
            vertices: t.vertices.iter().copied().map(a3).collect(),
            ties: Default::default(),
            edges: t
                .edges
                .iter()
                .map(|e| EdgeFile {
                    vertices: e.vertices,
                    curve: match &e.curve {
                        Curve::Line => CurveFile::Line,
                        Curve::Arc { through } => CurveFile::Arc {
                            through: a3(*through),
                        },
                        Curve::Spline { through } => CurveFile::Spline {
                            through: through.iter().copied().map(a3).collect(),
                        },
                    },
                    distribution: distribution_file(e.distribution.clone()),
                    way: None,
                    must_pass: Vec::new(),
                })
                .collect(),
            blocks: t
                .blocks
                .iter()
                .map(|b| BlockFile {
                    vertices: b.vertices,
                    cells: b.cells,
                    domain: b.domain.clone(),
                    name: None,
                })
                .collect(),
            patches: t
                .patches
                .iter()
                .map(|p| PatchFile {
                    name: p.name.clone(),
                    role: Some(PatchRole::from_name(&p.name)),
                    periodic: None,
                    faces: p.faces.clone(),
                })
                .collect(),
            surfaces: t
                .surfaces
                .iter()
                .map(|s| SurfaceFile {
                    name: s.name.clone(),
                    shape: match s.surface {
                        Surface::Cylinder {
                            point,
                            axis,
                            radius,
                        } => SurfaceShape::Cylinder {
                            point: a3(point),
                            axis: a3(axis),
                            radius,
                        },
                        Surface::Torus {
                            centre,
                            axis,
                            major,
                            minor,
                        } => SurfaceShape::Torus {
                            centre: a3(centre),
                            axis: a3(axis),
                            major,
                            minor,
                        },
                        Surface::Mesh { index } => {
                            let m = t.meshes.get(index).cloned().unwrap_or_default();
                            match m.cad {
                                Some(sel) => SurfaceShape::Step {
                                    file: m.file,
                                    bodies: sel.bodies,
                                    faces: sel.faces,
                                },
                                None => SurfaceShape::Stl {
                                    file: m.file,
                                    patch_map: m.patch_map,
                                    patches: m.patches,
                                },
                            }
                        }
                    },
                    faces: s.faces.clone(),
                    edges: match s.surface {
                        Surface::Mesh { index } => t
                            .meshes
                            .get(index)
                            .map(|m| EdgeChoices {
                                keep: m.keep.clone(),
                                relax: m.relax.clone(),
                            })
                            .unwrap_or_default(),
                        _ => EdgeChoices::default(),
                    },
                })
                .collect(),
            junctions: t
                .junctions
                .iter()
                .map(|j| JunctionFile {
                    edge: j.edge,
                    through: j.through.clone(),
                })
                .collect(),
            interfaces: Vec::new(),
            reference,
            meshes: t
                .surfaces
                .iter()
                .filter_map(|s| match s.surface {
                    Surface::Mesh { index } => t
                        .meshes
                        .get(index)
                        .map(|m| (s.name.clone(), m.vertices.clone(), m.triangles.clone())),
                    _ => None,
                })
                .collect(),
            exact: t
                .surfaces
                .iter()
                .filter_map(|s| match s.surface {
                    Surface::Mesh { index } => t
                        .meshes
                        .get(index)
                        .and_then(|m| m.exact.clone())
                        .map(|e| (s.name.clone(), e)),
                    _ => None,
                })
                .collect(),
        }
    }
}

/// The grid nodes of `blocks`, each once, in order.
pub fn revolution_nodes(grid: &BlockGrid, blocks: &[usize]) -> Vec<usize> {
    let mut nodes = Vec::new();
    for &b in blocks {
        let Some(r) = grid.blocks.get(b) else {
            continue;
        };
        let [ni, nj, nk] = r.cells;
        for k in 0..=nk {
            for j in 0..=nj {
                for i in 0..=ni {
                    nodes.push(grid.block_corner(b, i, j, k));
                }
            }
        }
    }
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{TemplateConfig, cell_count, template};

    /// Invariant: the growth and tabulated laws read from the file into
    /// the engine's laws and write back the same, and a ratio without its
    /// cell (or a cell without its ratio) is refused with the reason.
    /// Breaking change: a free end read as a ratio, or a table dropped on
    /// the way back. No other test reads these keys.
    #[test]
    fn growth_and_tabulated_laws_round_trip() {
        let growth: DistributionFile = serde_json::from_str(
            r#"{"law": "growth", "first": 0.32, "first_ratio": 1.5, "largest": 5}"#,
        )
        .unwrap();
        let law = core_distribution(&growth).unwrap();
        assert_eq!(
            law,
            Distribution::Growth {
                first: Some(0.32),
                first_ratio: 1.5,
                last: None,
                last_ratio: 1.0,
                largest: Some(5.0),
            }
        );
        assert_eq!(distribution_file(law), growth);
        let table: DistributionFile =
            serde_json::from_str(r#"{"law": "tabulated", "fractions": [0, 0.2, 1]}"#).unwrap();
        assert_eq!(distribution_file(core_distribution(&table).unwrap()), table);
        for bad in [
            r#"{"law": "growth", "first_ratio": 1.2}"#,
            r#"{"law": "growth", "last": 0.1}"#,
        ] {
            let d: DistributionFile = serde_json::from_str(bad).unwrap();
            let why = core_distribution(&d).unwrap_err();
            assert!(why.contains("ratio"), "{why}");
        }
    }

    /// Invariant: a file is written at the lowest version that holds its
    /// entries, whichever come together, and a version that does not have
    /// an entry is refused with the one that has. Breaks if the recipes of
    /// the editor and the periodic pairs or zones share a version again, or
    /// an entry is written under a version older builds read without it.
    /// The recipe, pair and zone tests each see one kind of entry alone.
    #[test]
    fn every_entry_has_its_version() {
        let plain = template(&TemplateConfig::Channel {
            length: 2.0,
            width: 1.0,
            height: 1.0,
            cells: [2, 2, 2],
            wall_spacing: None,
        })
        .unwrap();
        let ends: Vec<usize> = (0..plain.patches.len())
            .filter(|&i| ["inlet", "outlet"].contains(&plain.patches[i].name.as_str()))
            .collect();
        let pair = |f: &mut TopologyFile| {
            let names = [0, 1].map(|k| f.patches[ends[k]].name.clone());
            let x = |i: usize| f.vertices[f.patches[ends[i]].faces[0][0]][0];
            let d = x(1) - x(0);
            for (k, step) in [(0, d), (1, -d)] {
                f.patches[ends[k]].role = Some(PatchRole::Periodic);
                f.patches[ends[k]].periodic = Some(Pairing {
                    partner: names[1 - k].clone(),
                    motion: mesh_core::patch::Motion::Translation([step, 0.0, 0.0]),
                });
            }
        };
        let zone = |f: &mut TopologyFile| {
            f.zones = vec![ZoneFile {
                name: "fluid".into(),
                kind: ZoneKind::Fluid,
                material: Some("water".into()),
            }];
        };
        let name = |f: &mut TopologyFile| f.blocks[0].name = Some("duct".into());
        for (bits, needs, reads) in [
            (0, "1.0", "1.0 1.1 1.2 1.3 1.4"),
            (1, "1.1", "1.1 1.2 1.3 1.4"),
            (2, "1.2", "1.2 1.3 1.4"),
            (3, "1.2", "1.2 1.3 1.4"),
            (4, "1.3", "1.1 1.3 1.4"),
            (5, "1.3", "1.1 1.3 1.4"),
            (6, "1.3", "1.3 1.4"),
            (7, "1.3", "1.3 1.4"),
            (8, "1.4", "1.4"),
            (15, "1.4", "1.4"),
        ] {
            let mut f = plain.clone();
            if bits & 1 != 0 {
                pair(&mut f);
            }
            if bits & 2 != 0 {
                zone(&mut f);
            }
            if bits & 4 != 0 {
                name(&mut f);
            }
            if bits & 8 != 0 {
                f.units = Some(Units::Millimetres);
            }
            assert_eq!(f.needed_version(), needs, "{bits}");
            let back: TopologyFile = serde_json::from_str(&f.to_text().unwrap()).unwrap();
            assert_eq!(back.format_version, needs, "{bits}");
            assert!(crate::check(&back).is_ok(), "{bits}");
            for v in TOPOLOGY_FORMAT_VERSIONS {
                f.format_version = v.into();
                match f.topology() {
                    Ok(_) => assert!(reads.contains(v), "{bits} read as {v}"),
                    Err(e) => {
                        assert!(!reads.contains(v), "{bits} as {v}: {e}");
                        assert_eq!(e.code, ErrorCode::UnsupportedSchema, "{e}");
                    }
                }
            }
        }
    }

    /// Invariant: a template's file reads back to the same topology, and
    /// a geometric law with both ends set is refused.
    #[test]
    fn topology_file_round_trips() {
        let config = TemplateConfig::PipeOgrid {
            radius: 1.0,
            length: 2.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 3,
            axial_cells: 2,
            wall_spacing: Some(0.02),
        };
        let file = template(&config).unwrap();
        let text = serde_json::to_string(&file).unwrap();
        let back: TopologyFile = serde_json::from_str(&text).unwrap();
        assert_eq!(back, file);
        assert_eq!(cell_count(&back).unwrap(), 2 * (16 + 4 * 12));
        let mut bad = back.clone();
        bad.edges[1].distribution = DistributionFile::Geometric {
            first: Some(0.1),
            last: Some(0.1),
        };
        assert!(bad.topology().is_err());
    }
}
