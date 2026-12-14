//! The topology file `koflcraft.block-topology` (BS-02): its entries as
//! serde types, and the way between the file and the in-memory topology.

use mesh_algorithms::block::{self as algo, BlockGrid};
use mesh_core::block::{
    BlockSpec, BlockTopology, CadSelection, Curve, Distribution, EdgeEnd, EdgeSpec, Exact,
    JunctionSpec, MeshSurface, PatchSpec, Surface, SurfaceSpec,
};
use mesh_core::geometry::Vec3;
use mesh_core::patch::PatchRole;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::error::invalid;
use crate::recipe::{self, Tie, Way};
use crate::{BlockError, ErrorCode};
pub const TOPOLOGY_FORMAT: &str = "koflcraft.block-topology";
/// The newest version read and written: 1.1 adds the recipes of the
/// blocking editor ([`crate::recipe`]). A file without them is written as
/// 1.0 ([`TopologyFile::settle_version`]).
pub const TOPOLOGY_FORMAT_VERSION: &str = "1.1";
/// Every version this crate reads.
pub const TOPOLOGY_FORMAT_VERSIONS: [&str; 2] = ["1.0", "1.1"];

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
}

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct EdgeFile {
    pub vertices: [usize; 2],
    #[serde(default = "line")]
    pub curve: CurveFile,
    #[serde(default = "uniform")]
    pub distribution: DistributionFile,
    /// How the edge finds its way on the geometry (1.1); its path is
    /// `curve`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<Way>,
    /// Points the way passes through, in order from `vertices[0]` (1.1).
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
    /// The block's own name, for lists, messages and the tree (1.1).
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
    pub vertices: Vec<[f64; 3]>,
    /// The tie of each tied corner, by vertex index (1.1); a corner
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

    /// The lowest version that holds the file: 1.1 with a recipe, else
    /// 1.0, so a file without recipes stays readable by older builds.
    pub fn needed_version(&self) -> &'static str {
        recipe::needed_version(self)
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
    /// format and its version, the revolutions, the recipes of 1.1 and the
    /// edge laws ([`TopologyFile::topology`] checks the same first). Reads
    /// no wall.
    pub(crate) fn check_entries(&self) -> Result<(), BlockError> {
        self.check_format()?;
        self.check_revolutions()?;
        recipe::check(self)?;
        if let Some(e) = self.edges.iter().find(|e| {
            matches!(
                e.distribution,
                DistributionFile::Geometric { first, last } if first.is_some() == last.is_some()
            )
        }) {
            return Err(invalid(format!(
                "edge {:?}: a geometric law needs exactly one of first and last",
                e.vertices
            )));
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
        Ok(())
    }

    /// The in-memory topology; format, version, edge laws and the recipes
    /// of 1.1 are checked.
    pub fn topology(&self) -> Result<BlockTopology, BlockError> {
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
        self.check_revolutions()?;
        recipe::check(self)?;
        let edges = self
            .edges
            .iter()
            .map(|e| {
                let distribution = match e.distribution {
                    DistributionFile::Uniform => Distribution::Uniform,
                    DistributionFile::Geometric {
                        first: Some(s),
                        last: None,
                    } => Distribution::Geometric {
                        spacing: s,
                        at: EdgeEnd::Start,
                    },
                    DistributionFile::Geometric {
                        first: None,
                        last: Some(s),
                    } => Distribution::Geometric {
                        spacing: s,
                        at: EdgeEnd::End,
                    },
                    DistributionFile::Geometric { .. } => {
                        return Err(invalid(format!(
                            "edge {:?}: a geometric law needs exactly one of first and last",
                            e.vertices
                        )));
                    }
                    DistributionFile::Tanh { first, last } => Distribution::Tanh { first, last },
                };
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
            proposal: None,
            format: TOPOLOGY_FORMAT.into(),
            format_version: "1.0".into(),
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
                    distribution: match e.distribution {
                        Distribution::Uniform => DistributionFile::Uniform,
                        Distribution::Geometric { spacing, at } => DistributionFile::Geometric {
                            first: (at == EdgeEnd::Start).then_some(spacing),
                            last: (at == EdgeEnd::End).then_some(spacing),
                        },
                        Distribution::Tanh { first, last } => {
                            DistributionFile::Tanh { first, last }
                        }
                    },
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
