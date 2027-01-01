//! One settings file for every mesh (`koflcraft.mesh-settings`), read by
//! `mesh.build` in place of a partition. Every key is optional: a missing
//! key is chosen from the geometry, as [`duct::setup`] chooses it, so `{}`
//! is a complete file. [`resolve`] turns the settings into the partition the
//! duct mesher builds from and writes every choice back out: the resolved
//! settings, stored next to the mesh, build the same mesh again.
//!
//! The names are the same for every mesher (maintainer, 2026-11-30: one
//! meshing command, controlled by settings): `size`, `layers` (`count`,
//! `first_height`, `growth`), `mesher`, `shells`, `output`, and the expert
//! keys of the scaffold under `advanced`.

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::duct::{
    self, CoreKind, Grading, HexCoreConfig, Partition, PatchMap, SetupOptions, ShellConfig,
    ThicknessBuild, WallJoinKind,
};
use std::collections::BTreeMap;

use crate::block::VolumeAlgorithm;
use crate::fill::{FillOptions, RegionMesher};
use crate::handoff::HandoffFormat;
use crate::sizing::{FrameConfig, SourceConfig};
use crate::{EngineError, ErrorCode};
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_geometry::resolution::Resolution;

pub const SETTINGS_FORMAT: &str = "koflcraft.mesh-settings";
/// 3 (2026-12-31): the layers at the openings start at the polyhedra.
/// 2 (2026-12-26): `units`, millimetres for an STL that does not say them.
/// A file of version 1 without `units` keeps the numbers of the STL.
pub const SETTINGS_VERSION: u32 = 3;
/// The version written for a 2D part. Version 3 changed the layers at the
/// openings of a 3D mesh only, and a MurmelCraft that reads up to 2 opens
/// the blocks with these settings.
pub const SETTINGS_VERSION_2D: u32 = 2;

/// The settings of a mesh build.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct MeshSettings {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub format: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub format_version: Option<u32>,
    /// The unit of the numbers of an STL or a surface file, and with it of
    /// every length in these settings (GEO-07); millimetres when absent.
    /// The mesh is written in metres. A STEP file is in metres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<Units>,
    /// How finely the faces of a STEP file are cut into the start mesh the
    /// patches are named on (FS-06); the normal resolution when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
    #[serde(default, skip_serializing_if = "is_default")]
    pub size: SizeSettings,
    #[serde(default, skip_serializing_if = "is_default")]
    pub layers: LayerSettings,
    #[serde(default)]
    pub mesher: MesherSettings,
    /// Zero-thickness baffles, plates and fins (SHL-01).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shells: Vec<ShellConfig>,
    /// Rotor and stator cell zones (MD-01, MD-05): the rotor a volume of
    /// revolution, the interface built into the mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zones: Option<crate::zones::ZonesConfig>,
    /// Several regions in one mesh (MD-01, MD-06): fluids, solids and
    /// porous bodies as cell zones with shared contact faces.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domains: Option<crate::domains::DomainsConfig>,
    #[serde(default)]
    pub output: OutputSettings,
    #[serde(default, skip_serializing_if = "is_default")]
    pub advanced: AdvancedSettings,
    /// `2d` or `3d` (PL-01); absent, `kofl mesh` finds out itself whether
    /// the part is one section of a constant thickness.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dimension: Option<crate::mesh2d::settings::Dimension>,
    /// The keys of the 2D mesher (requirements section 4h).
    #[serde(default, skip_serializing_if = "is_default")]
    pub mesh2d: crate::mesh2d::settings::Mesh2dSettings,
}

fn is_default<T: Default + PartialEq>(value: &T) -> bool {
    *value == T::default()
}

/// How fine the mesh is (shared with the 2D blocks of MurmelCraft).
pub use mesh_blocking::section::settings::Level;

#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SizeSettings {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<Level>,
    /// Smallest cell size (model units).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    /// Largest cell size (model units).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    /// Datum objects and coordinate regions with their own size (GRD-02,
    /// GRD-03), as `grading.add` takes them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sources: Vec<SourceConfig>,
    /// Named frames the sources use.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub frames: Vec<FrameConfig>,
}

#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LayerSettings {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<usize>,
    /// Height of the first cell at the wall (model units).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// The first layers that keep their height where a stack is squeezed
    /// in a narrow gap or a corner; the layers outside them take the loss.
    /// Absent or 0: every layer takes its share.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub keep_first: Option<usize>,
    /// Planar patches that grow no layers: the layers of the walls around
    /// run straight into them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub none_on: Vec<String>,
    /// Planar patches whose layers yield to the walls that cross them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub yield_on: Vec<String>,
    /// Layers along the flow at the openings that take no wall layers (a
    /// model with a symmetry plane or several inlets or outlets).
    #[serde(default, skip_serializing_if = "is_default")]
    pub openings: OpeningLayerSettings,
}

/// The layers along the flow at the inlets and outlets. The first one lies
/// at the polyhedra and they grow towards the opening (`format_version` 3;
/// before, the first one lay at the opening and they grew into the part).
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OpeningLayerSettings {
    /// Layers per opening (default 3; 0 turns them off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<usize>,
    /// Height of the first layer: a length, or `"cell"` (default), the
    /// average length of the polyhedra at the opening.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<FirstHeight>,
    /// Height ratio of each layer to the one before (default 1.2; 1 before
    /// `format_version` 3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// Values of their own for single openings, by patch name; a key left
    /// out is the one for all openings.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub patches: BTreeMap<String, OneOpeningSettings>,
}

/// The layers of one opening, where they differ from the others.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OneOpeningSettings {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<FirstHeight>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
}

/// A first layer height: a length or `"cell"`.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(untagged, expecting = "expected a length or \"cell\"")]
pub enum FirstHeight {
    Length(f64),
    Cell(CellWord),
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
pub enum CellWord {
    #[serde(rename = "cell")]
    Cell,
}

impl FirstHeight {
    /// The length, where it is one.
    fn length(self) -> Option<f64> {
        match self {
            Self::Length(v) => Some(v),
            Self::Cell(_) => None,
        }
    }
}

impl OpeningLayerSettings {
    /// Whether layers are asked for by name, for all openings or for one.
    fn asks(&self) -> bool {
        let one = |count: Option<usize>, more: bool| count.map_or(more, |c| c > 0);
        one(
            self.count,
            self.first_height.is_some() || self.growth.is_some(),
        ) || self
            .patches
            .values()
            .any(|p| one(p.count, p.first_height.is_some() || p.growth.is_some()))
    }

    /// The layers of the build, first at the polyhedra: what is asked for
    /// and `count` layers of the cell size where nothing is.
    fn layers(&self, count: usize) -> duct::OpeningLayers {
        let mut all = duct::OpeningLayers::default_on();
        all.from_core = true;
        all.asked = duct::Asked {
            layers: self.count.is_some(),
            thickness: self.first_height.is_some(),
            growth: self.growth.is_some(),
        };
        all.layers = self.count.unwrap_or(if all.asked.is_nothing() {
            count
        } else {
            duct::DEFAULT_OPENING_LAYERS
        });
        all.thickness = self.first_height.and_then(FirstHeight::length);
        all.growth = self.growth.unwrap_or(OPENING_GROWTH);
        all.patches = self
            .patches
            .iter()
            .map(|(name, p)| {
                let height = p.first_height.or(self.first_height);
                let one = duct::OnePatchLayers {
                    layers: p
                        .count
                        .or(self.count)
                        .unwrap_or(duct::DEFAULT_OPENING_LAYERS),
                    thickness: height.and_then(FirstHeight::length),
                    growth: p.growth.or(self.growth).unwrap_or(OPENING_GROWTH),
                    asked: duct::Asked {
                        layers: p.count.or(self.count).is_some(),
                        thickness: height.is_some(),
                        growth: p.growth.or(self.growth).is_some(),
                    },
                };
                (name.clone(), one)
            })
            .collect();
        all
    }

    /// The problems of the values by themselves.
    fn check(&self, version: u32, problems: &mut Problems) {
        let mut one = |key: &str, count: Option<usize>, h: Option<FirstHeight>, g: Option<f64>| {
            problems.positive(
                &format!("{key}.first_height"),
                h.and_then(FirstHeight::length),
            );
            problems.positive(&format!("{key}.growth"), g);
            if let Some(n) = count.filter(|&n| n > duct::MAX_OPENING_LAYERS) {
                problems.add(format!(
                    "{key}.count ({n}) must be at most {}",
                    duct::MAX_OPENING_LAYERS
                ));
            }
        };
        one(
            "layers.openings",
            self.count,
            self.first_height,
            self.growth,
        );
        for (name, p) in &self.patches {
            one(
                &format!("layers.openings.patches.{name}"),
                p.count,
                p.first_height,
                p.growth,
            );
        }
        if version < OPENINGS_FROM_CORE {
            let new = if self.patches.is_empty() {
                matches!(self.first_height, Some(FirstHeight::Cell(_)))
                    .then_some("layers.openings.first_height \"cell\"")
            } else {
                Some("layers.openings.patches")
            };
            if let Some(new) = new {
                problems.add(format!(
                    "{new} needs \"format_version\": 3, and the file has {version}; with 3 the layers at the openings start at the polyhedra and grow towards the opening"
                ));
            }
        }
    }
}

/// Growth of the layers at the openings (from `format_version` 3).
const OPENING_GROWTH: f64 = 1.2;

/// The settings version from which the layers at the openings start at the
/// polyhedra.
const OPENINGS_FROM_CORE: u32 = 3;

/// The version whose meaning the settings have: the newest one where they
/// do not say.
fn version(s: &MeshSettings) -> u32 {
    s.format_version.unwrap_or(SETTINGS_VERSION)
}

/// The mesher of the whole domain.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum MesherKind {
    /// Polyhedral core with wall layers everywhere (the default).
    #[default]
    Polyhedral,
    /// Hexahedra where a sweep fits (swept O-grids and H-grids along the
    /// flow potential), polyhedra in the rest, joined conformally at the
    /// cuts; the whole domain polyhedral when no sweep fits or the join
    /// fails (maintainer, 2026-11-30).
    Auto,
    /// The block grid of a block topology (the geometry is the topology).
    Block,
}

#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct MesherSettings {
    /// `polyhedral` when absent for a surface, `block` for a block
    /// topology.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub default: Option<MesherKind>,
    /// The polyhedral core: `median_dual` (default), `hex_core`,
    /// `hex_cut` (cubes cut at the top of the wall layers) or `voronoi`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core: Option<CoreKind>,
    /// The swept sections of `auto`.
    #[serde(default, skip_serializing_if = "SweepSettings::is_empty")]
    pub sweep: SweepSettings,
    /// `auto`: the mesher of a region of the plan, by its number: a pipe
    /// region `sweep` or `polyhedral`, every other region `polyhedral`.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub regions: BTreeMap<usize, RegionMesher>,
    /// `block`: the volume algorithm of the grid (default: the variational
    /// smoother).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub block: Option<VolumeAlgorithm>,
    /// `block` on a surface (the proposed blocking, `--plan`): the section
    /// layout of a region of the proposal, by its number (one of the
    /// region's `alternatives` in `proposal.json`).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub layouts: BTreeMap<usize, String>,
    /// `block` on a surface (the proposed blocking, `--plan`): the axis of
    /// a part of revolution, named by hand. A part with one symmetry plane
    /// is blocked round this line in that plane as a half model, a part
    /// without symmetry faces and without openings round this line through
    /// a whole turn, whatever share of its walls turns about it (found from
    /// the walls without).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<AxisSettings>,
}

/// A line: `mesher.axis`.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct AxisSettings {
    /// A point of the line.
    pub point: [f64; 3],
    /// Its direction: any length, either way.
    pub direction: [f64; 3],
}

/// The swept sections of `mesher.default: auto`.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SweepSettings {
    /// Cells around a section, a multiple of 4 (default by level: 16, 24,
    /// 32).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells_around: Option<usize>,
    /// Share of the section radius in the core block (default 0.5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core_fraction: Option<f64>,
    /// Axial cell length (default: the wall spacing around the section).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axial_size: Option<f64>,
}

impl SweepSettings {
    fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// What the bundle holds: always the solver mesh, `report.json`,
/// `mesh-evidence.json` and `settings.json`; the viewer files only when
/// asked for (maintainer, 2026-11-30).
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct OutputSettings {
    /// The FoehnCraft file: `vtkhdf` (default) or `vtu`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handoff: Option<HandoffFormat>,
    /// ParaView files: `volume.vtu`, one VTU per patch group, `mesh.vtm`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paraview: Option<bool>,
    /// The Gmsh mesh `mesh.msh` (MSH 4.1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gmsh: Option<bool>,
    /// A block topology whose cut faces are a periodic pair turned by
    /// 360°/n: write the whole part, n turned copies of the sector welded
    /// at the cut faces, in place of the sector (BS-26).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub full_part: Option<bool>,
}

impl OutputSettings {
    pub fn extra_files(&self, units: Units) -> duct::ExtraFiles {
        duct::ExtraFiles {
            paraview: self.paraview.unwrap_or(false),
            gmsh: self.gmsh.unwrap_or(false),
            units,
        }
    }
}

/// Expert keys of the scaffold and the core; every one is chosen from the
/// geometry when absent.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct AdvancedSettings {
    /// Largest distance of a wall facet from the input surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
    /// Growth of the spacing per unit distance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rate: Option<f64>,
    /// Wall spacing at the rims of the openings.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rim_size: Option<f64>,
    /// Edges sharper than this (degrees) are kept as feature lines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_angle: Option<f64>,
    /// The wall follows only the feature lines proposed to keep (FE-03)
    /// instead of every edge sharper than `feature_angle`; gaps get at
    /// least 3 cells across or stop the build (FE-06). Off when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_lines: Option<bool>,
    /// Wall remesh iterations.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub iterations: Option<usize>,
    /// Wall spacing from the thickness of gaps and thin walls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<ThicknessBuild>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_relative_geometry_error: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_wall_deviation: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lloyd_iterations: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_join: Option<WallJoinKind>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hex_core: Option<HexCoreConfig>,
    /// Two cells whose shared face is more non-orthogonal than this
    /// (degrees) become one cell, where that makes the faces around them
    /// better. Off when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub merge_cells_above: Option<f64>,
    /// `true` grows the wall layers along the wall normals and the mitres
    /// of sharp edges only. Otherwise the layers beside a concave edge
    /// turn towards its mitre, so that they do not run into it. Off when
    /// absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plain_layer_growth: Option<bool>,
    /// With a STEP file the corners of the cells' wall faces lie on its
    /// faces and edge curves; `true` leaves them on the flat triangles of
    /// the surface mesh. Off when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flat_wall_faces: Option<bool>,
    /// Of a STEP assembly: the chord tolerance of single zones and
    /// patches, by name, each below `tolerance`. The faces of a zone (or
    /// of a patch of the outer boundary) are meshed that fine, the others
    /// stay as they are. A build writes here what it tightened itself.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance_of: Option<BTreeMap<String, f64>>,
}

/// The partition a build runs on, the settings with every choice written
/// out, and what the sizes were taken from.
pub struct Resolved {
    pub partition: Partition,
    pub settings: MeshSettings,
    pub handoff: HandoffFormat,
    pub extra: duct::ExtraFiles,
    /// The sweep fill of `mesher.default: auto`; its polyhedra take the
    /// sizes of `partition` (`volume_scaffold.build`).
    pub fill: Option<FillOptions>,
    /// `auto`: the regions the engineer gave a mesher (`mesher.regions`).
    pub regions: BTreeMap<usize, RegionMesher>,
    /// The unit of the surface and of every length of the settings, and
    /// where it is from.
    pub units: Units,
    pub units_from: &'static str,
    /// `{length, from}`: the length every derived size is a fraction of.
    pub size_basis: Value,
    /// Defaults that gave way to a setting, in a sentence each.
    pub notes: Vec<String>,
}

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidArguments, message.into())
}

fn positive(name: &str, v: Option<f64>) -> Result<(), EngineError> {
    match v {
        Some(x) if !(x.is_finite() && x > 0.0) => Err(invalid(format!("{name} must be positive"))),
        _ => Ok(()),
    }
}

/// Everything wrong with the settings, told at once instead of one problem
/// a run.
#[derive(Default)]
struct Problems(Vec<String>);

impl Problems {
    fn add(&mut self, problem: impl Into<String>) {
        self.0.push(problem.into());
    }

    fn positive(&mut self, name: &str, v: Option<f64>) {
        if let Some(x) = v.filter(|x| !(x.is_finite() && *x > 0.0)) {
            self.add(format!("{name} must be positive, not {x}"));
        }
    }

    fn done(&self) -> Result<(), EngineError> {
        match self.0.as_slice() {
            [] => Ok(()),
            [one] => Err(invalid(one)),
            all => Err(invalid(format!(
                "{} settings do not fit:\n- {}",
                all.len(),
                all.join("\n- ")
            ))),
        }
    }
}

/// The setting that the layers at the openings cannot be built with yet.
fn opening_layers_stop(s: &MeshSettings) -> Option<&'static str> {
    match s.mesher.core.unwrap_or_default() {
        CoreKind::MedianDual => {}
        CoreKind::HexCore => return Some("mesher.core hex_core"),
        CoreKind::HexCut => return Some("mesher.core hex_cut"),
        CoreKind::Voronoi => return Some("mesher.core voronoi"),
    }
    if !s.layers.yield_on.is_empty() {
        Some("layers.yield_on")
    } else if !s.shells.is_empty() {
        Some("shells")
    } else if s.zones.is_some() {
        Some("zones")
    } else {
        None
    }
}

/// The names of the patches of a map with a role that `of` accepts (none
/// of a port file).
fn names_with_role(map: &PatchMap, of: impl Fn(&crate::patches::PatchRole) -> bool) -> Vec<&str> {
    match map {
        PatchMap::Ports(_) => Vec::new(),
        PatchMap::Map(m) => m
            .patches
            .iter()
            .filter(|p| of(&p.role))
            .map(|p| p.name.as_str())
            .collect(),
    }
}

/// Whether a map has an opening (inlet or outlet) to size from.
fn has_opening(map: &PatchMap) -> bool {
    match map {
        PatchMap::Ports(_) => true,
        PatchMap::Map(m) => m.patches.iter().any(|p| {
            matches!(
                p.role,
                crate::patches::PatchRole::Inlet | crate::patches::PatchRole::Outlet
            )
        }),
    }
}

/// The partition of `settings` for the STL `data` and its patch map, and
/// the settings with every choice written out.
pub fn resolve(
    data: &[u8],
    patch_map: &PatchMap,
    settings: &MeshSettings,
) -> Result<Resolved, EngineError> {
    check_format(settings)?;
    if settings.mesher.default == Some(MesherKind::Block) || settings.mesher.block.is_some() {
        return Err(invalid(
            "mesher.default block grids a block topology, not a surface. For a surface it first proposes the blocking: run kofl mesh PART PLAN_DIR --mesher block --plan, look at PLAN_DIR/blocks.svg, then confirm and grid it with kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm (block.template writes the topology of a standard case)",
        ));
    }
    if settings.output.full_part.is_some() {
        return Err(invalid(
            "output.full_part turns copies of a blocked sector whose cut faces are a periodic pair: it goes with the block topology (kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm --settings FILE), not with a surface",
        ));
    }
    if !settings.mesher.layouts.is_empty() {
        return Err(invalid(
            "mesher.layouts chooses the section layouts of a proposed blocking (mesher.default block with --plan); the polyhedral and auto meshers have none",
        ));
    }
    if settings.mesher.axis.is_some() {
        return Err(invalid(
            "mesher.axis names the axis of a half model or a whole part of revolution for a proposed blocking (mesher.default block with --plan); the polyhedral and auto meshers block nothing round an axis",
        ));
    }
    resolve_surface(data, patch_map, settings)
}

impl MeshSettings {
    /// Add a datum or region source to `size.sources`, and the frame it
    /// names to `size.frames` when that is new (GRD-08, `grading.add`):
    /// the name must be free and the sources must make a size field. Their
    /// sizes against the geometry's own are checked when meshing.
    pub fn add_source(
        &mut self,
        source: SourceConfig,
        frame: Option<FrameConfig>,
    ) -> Result<(), EngineError> {
        let mut grading = self.grading();
        grading.add(source, frame)?;
        check_sources(&grading)?;
        (self.size.frames, self.size.sources) = (grading.frames, grading.sources);
        Ok(())
    }

    /// Remove the size source `name`; frames no source uses any more go
    /// too (`grading.remove`).
    pub fn remove_source(&mut self, name: &str) -> Result<(), EngineError> {
        let mut grading = self.grading();
        grading.remove(name)?;
        (self.size.frames, self.size.sources) = (grading.frames, grading.sources);
        Ok(())
    }

    fn grading(&self) -> Grading {
        Grading {
            frames: self.size.frames.clone(),
            sources: self.size.sources.clone(),
        }
    }

    /// Add the zero-thickness shell `shell` (SHL-01, `shell.add`), checked
    /// as [`duct::check_shell`] checks it.
    pub fn add_shell(&mut self, shell: ShellConfig) -> Result<(), EngineError> {
        duct::check_shell(&self.shells, &shell)?;
        self.shells.push(shell);
        Ok(())
    }

    /// Remove the shell `name` (`shell.remove`).
    pub fn remove_shell(&mut self, name: &str) -> Result<(), EngineError> {
        let before = self.shells.len();
        self.shells.retain(|s| s.name != name);
        if self.shells.len() == before {
            let known: Vec<&str> = self.shells.iter().map(|s| s.name.as_str()).collect();
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                if known.is_empty() {
                    format!("no shell {name}; the settings have no shells")
                } else {
                    format!("no shell {name}; the settings have {}", known.join(", "))
                },
            ));
        }
        Ok(())
    }
}

/// The sources make a size field: datum and region sources with positive
/// sizes, known frames and valid shapes. The field's limits here are the
/// sources' own sizes; a build checks them against its `size.min` and
/// `size.max`.
fn check_sources(grading: &Grading) -> Result<(), EngineError> {
    let mut sizes = Vec::new();
    for source in &grading.sources {
        let size = source.size();
        if !(size.is_finite() && size > 0.0) {
            return Err(EngineError::new(
                ErrorCode::InvalidSizeField,
                format!("size source {}: size must be positive", source.name()),
            ));
        }
        sizes.push(size);
    }
    let min_size = sizes.iter().copied().fold(f64::INFINITY, f64::min);
    let max_size = sizes.iter().copied().fold(0.0, f64::max);
    let (min_size, max_size) = if sizes.is_empty() {
        (1.0, 1.0)
    } else {
        (min_size, max_size)
    };
    crate::sizing::SizeFieldConfig {
        min_size,
        max_size,
        gradation: 1.4,
        frames: grading.frames.clone(),
        sources: grading.sources.clone(),
    }
    .field()
    .map(|_| ())
}

fn check_format(settings: &MeshSettings) -> Result<(), EngineError> {
    if let Some(f) = &settings.format
        && f != SETTINGS_FORMAT
    {
        return Err(invalid(format!(
            "settings format {f}: expected {SETTINGS_FORMAT}"
        )));
    }
    if let Some(v) = settings.format_version
        && !(1..=SETTINGS_VERSION).contains(&v)
    {
        return Err(EngineError::new(
            ErrorCode::UnsupportedSchema,
            format!("settings format_version {v}: this build reads 1 to {SETTINGS_VERSION}"),
        ));
    }
    Ok(())
}

/// The unit of a surface and where it is from: what the settings say, else
/// what the file says, else metres for settings of version 1 (their meshes
/// had the numbers of the STL), else millimetres.
pub fn units_of(
    data: &[u8],
    settings: &MeshSettings,
) -> Result<(Units, &'static str), EngineError> {
    let own = crate::surface::units_in(data)?;
    if let Some(u) = settings.units {
        if crate::step_input::is_step(data) && u != Units::Metres {
            return Err(invalid(format!(
                "units {}: a STEP file says its unit itself and is read in metres, and so are the lengths of the settings; leave units out",
                u.name()
            )));
        }
        return Ok((u, "the settings"));
    }
    Ok(match own {
        Some(u) => (u, "the file"),
        None if settings.format_version == Some(1) => (
            Units::Metres,
            "settings of version 1, which keep the numbers of the STL",
        ),
        None => (Units::default(), "the default for an STL"),
    })
}

fn resolve_surface(
    data: &[u8],
    patch_map: &PatchMap,
    settings: &MeshSettings,
) -> Result<Resolved, EngineError> {
    let s = settings;
    let mut problems = Problems::default();
    problems.positive("size.min", s.size.min);
    problems.positive("size.max", s.size.max);
    problems.positive("layers.first_height", s.layers.first_height);
    problems.positive("layers.growth", s.layers.growth);
    s.layers.openings.check(version(s), &mut problems);
    let a = &s.advanced;
    problems.positive("advanced.tolerance", a.tolerance);
    problems.positive("advanced.rate", a.rate);
    problems.positive("advanced.rim_size", a.rim_size);
    problems.positive("advanced.feature_angle", a.feature_angle);
    problems.positive(
        "advanced.max_relative_geometry_error",
        a.max_relative_geometry_error,
    );
    problems.positive("advanced.max_wall_deviation", a.max_wall_deviation);
    if s.layers.count == Some(0) {
        problems.add(
            "layers.count must be at least 1; list a patch in layers.none_on to grow no layers there",
        );
    }
    if let (Some(min), Some(max)) = (s.size.min, s.size.max)
        && min >= max
    {
        problems.add(format!("size.min ({min}) must be below size.max ({max})"));
    }
    if let Some(v) = a.merge_cells_above
        && !(v.is_finite() && v > 0.0 && v < 90.0)
    {
        problems.add(format!(
            "advanced.merge_cells_above ({v}) must lie between 0 and 90 degrees"
        ));
    }
    for (name, &v) in a.tolerance_of.iter().flatten() {
        problems.positive(&format!("advanced.tolerance_of.{name}"), Some(v));
    }
    for name in &s.layers.yield_on {
        if names_with_role(patch_map, |r| *r == crate::patches::PatchRole::Symmetry)
            .contains(&name.as_str())
        {
            problems.add(format!(
                "layers.yield_on names {name}, a symmetry plane: it takes no wall layers, so none can yield; take it out of the list"
            ));
        } else if s.layers.none_on.contains(name) {
            problems.add(format!(
                "{name} is in both layers.none_on and layers.yield_on; keep it in one"
            ));
        }
    }
    let from_core = version(s) >= OPENINGS_FROM_CORE;
    if from_core && s.layers.openings.asks() && matches!(patch_map, PatchMap::Ports(_)) {
        problems.add(
            "layers.openings needs a patch map with a role for each patch; this one is of the older form with a list of ports (kofl call patch.propose writes a new one)",
        );
    } else if from_core && !s.layers.openings.patches.is_empty() {
        let openings = names_with_role(patch_map, |r| {
            use crate::patches::PatchRole::{Inlet, Outlet};
            matches!(r, Inlet | Outlet)
        });
        for name in s.layers.openings.patches.keys() {
            if !openings.contains(&name.as_str()) {
                problems.add(format!(
                    "layers.openings.patches names {name}, and the part has no such opening; its inlets and outlets are {}",
                    if openings.is_empty() { "none".to_string() } else { openings.join(", ") }
                ));
            }
        }
    }
    if from_core && s.layers.openings.asks() && s.mesher.default == Some(MesherKind::Auto) {
        problems.add(
            "layers.openings does not work with mesher.default auto yet; leave layers.openings out, or take mesher.default polyhedral",
        );
    }
    problems.done()?;
    let level = s.size.level.unwrap_or_default();
    let (mut partition, length) = duct::setup(
        data,
        patch_map,
        SetupOptions {
            size_factor: level.factor(),
            layers: s.layers.count,
            first_thickness: s.layers.first_height,
            growth: s.layers.growth,
            // layers at an opening that are asked for need the wall layers
            // to run into it
            openings_without_layers: (from_core && s.layers.openings.asks()).then_some(true),
            opening_layers: s.layers.openings.count,
            opening_thickness: s.layers.openings.first_height.and_then(FirstHeight::length),
            opening_growth: s.layers.openings.growth,
        },
    )?;
    let scaffold = partition
        .volume_scaffold
        .as_mut()
        .ok_or_else(|| invalid("setup wrote no scaffold"))?;
    let build = &mut scaffold.build;
    if let Some(v) = s.size.min {
        build.min_size = v;
    }
    if let Some(v) = s.size.max {
        build.max_size = v;
    }
    if build.min_size >= build.max_size {
        return Err(invalid(format!(
            "size.min ({}) must be below size.max ({})",
            build.min_size, build.max_size
        )));
    }
    if let Some(v) = a.tolerance {
        build.tolerance = v;
    }
    if let Some(v) = a.rate {
        build.rate = v;
    }
    if let Some(v) = a.rim_size {
        build.rim_size = Some(v);
    }
    if let Some(v) = a.feature_angle {
        build.feature_angle = v;
    }
    if let Some(v) = a.feature_lines {
        build.feature_lines = v;
    }
    if let Some(v) = a.iterations {
        build.iterations = v;
    }
    if let Some(v) = a.thickness {
        build.thickness = Some(v);
    }
    if !s.size.sources.is_empty() {
        let mut names: Vec<&str> = s.size.sources.iter().map(|g| g.name()).collect();
        names.sort_unstable();
        if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) {
            return Err(EngineError::new(
                ErrorCode::InvalidSizeField,
                format!("two size sources are named {}", w[0]),
            ));
        }
        let grading = Grading {
            frames: s.size.frames.clone(),
            sources: s.size.sources.clone(),
        };
        grading.field(build)?;
        build.grading = Some(grading);
    } else if !s.size.frames.is_empty() {
        return Err(invalid(
            "size.frames without size.sources: no source uses them",
        ));
    }
    if let Some(v) = a.max_relative_geometry_error {
        scaffold.max_relative_geometry_error = v;
    }
    if let Some(v) = a.max_wall_deviation {
        scaffold.max_wall_deviation = Some(v);
    }
    let scaffold_core = s.mesher.core.unwrap_or_default();
    scaffold.core = scaffold_core;
    scaffold.lloyd_iterations = a.lloyd_iterations;
    scaffold.wall_join = a.wall_join.unwrap_or_default();
    scaffold.hex_core = a.hex_core;
    scaffold.merge_cells_above = a.merge_cells_above;
    scaffold.plain_layer_growth = a.plain_layer_growth.unwrap_or(false);
    scaffold.keep_first_layers = s.layers.keep_first.unwrap_or(0);
    scaffold.flat_wall_faces = a.flat_wall_faces.unwrap_or(false);
    for (name, &v) in a.tolerance_of.iter().flatten() {
        if v > build.tolerance {
            return Err(invalid(format!(
                "advanced.tolerance_of.{name} ({v}) is above the tolerance of the whole surface ({}): a zone or patch can only be meshed finer than the rest",
                build.tolerance
            )));
        }
    }
    scaffold.tolerance_of = a.tolerance_of.clone().unwrap_or_default();
    // the openings setup lists without layers (a symmetry plane or several
    // inlets or outlets) stay; layers.none_on adds patches
    for name in &s.layers.none_on {
        if !partition.no_layers.contains(name) {
            partition.no_layers.push(name.clone());
        }
    }
    partition.layers_yield = s.layers.yield_on.clone();
    if let Some(keep) = s.layers.keep_first
        && keep >= partition.layers
    {
        return Err(invalid(format!(
            "layers.keep_first ({keep}) must be below layers.count ({}): the layers outside the kept ones take the loss where a stack is squeezed, so at least one must be left",
            partition.layers
        )));
    }
    let mut notes = Vec::new();
    for name in &s.layers.yield_on {
        if partition.no_layers.contains(name) {
            problems.add(format!(
                "layers.yield_on names the opening {name}: the openings of this part take no wall layers, so none can yield; take it out of the list"
            ));
        }
    }
    if scaffold_core == CoreKind::Voronoi {
        let mut plain = names_with_role(patch_map, |r| *r == crate::patches::PatchRole::Symmetry);
        plain.extend(partition.no_layers.iter().map(String::as_str));
        if !plain.is_empty() {
            problems.add(format!(
                "mesher.core voronoi needs wall layers on every patch, and here some take none ({}); use median_dual or hex_core",
                plain.join(", ")
            ));
        }
    }
    // the layers at the openings are a default: what is asked for by name
    // goes first. Asked for themselves, they are built or refused.
    let o = &s.layers.openings;
    if from_core {
        partition.opening_layers = partition.opening_layers.map(|b| o.layers(b.layers));
    }
    if partition
        .opening_layers
        .as_ref()
        .is_some_and(duct::OpeningLayers::any)
        && let Some(other) = opening_layers_stop(s)
    {
        if *o == OpeningLayerSettings::default() {
            partition.opening_layers = None;
            notes.push(format!(
                "the openings get no layers along the flow: {other} does not work with them yet"
            ));
        } else {
            problems.add(format!(
                "layers.openings does not work with {other} yet; leave layers.openings out (or set its count to 0), or take {other} out"
            ));
        }
    }
    problems.done()?;
    for shell in &s.shells {
        partition.add_shell(shell.clone())?;
    }
    if let Some(z) = &s.zones {
        z.regions()?;
        partition.zones = Some(z.clone());
    }
    // MD-06: the bodies of a STEP assembly are the regions of the mesh,
    // with the kinds and materials of the file or of `domains.regions`
    let assembly = if crate::step_input::is_assembly(data)? {
        crate::step_input::read(data, patch_map.resolution())?
            .and_then(|x| x.joined.map(|j| j.domains(s.domains.as_ref())))
            .transpose()?
    } else {
        None
    };
    if let Some(d) = s.domains.as_ref().filter(|_| assembly.is_none()) {
        if s.zones.is_some() || !s.shells.is_empty() {
            return Err(invalid(
                "domains with zones or shells in one build are not supported yet",
            ));
        }
        d.surfaces()?;
        // opening layers are not built with several regions yet: off
        // unless asked for, and then refused
        if s.layers.openings.asks() {
            return Err(invalid(
                "layers.openings with domains in one build is not supported yet; leave layers.openings.count out",
            ));
        }
        partition.opening_layers = None;
        partition.domains = Some(d.clone());
    }
    // every region is written out with its kind and material, so the
    // settings of a run are the list to edit (MD-26)
    if let Some(d) = assembly {
        let no = |what: &str| {
            Err(invalid(format!(
                "{what} with a STEP file of several bodies in one build is not supported yet"
            )))
        };
        partition.domains = Some(d);
        if s.zones.is_some() || !s.shells.is_empty() {
            return no("zones or shells");
        }
        if s.layers.openings.asks() {
            return no("layers.openings");
        }
        if !s.layers.yield_on.is_empty() {
            return no("layers.yield_on");
        }
        if s.mesher.default == Some(MesherKind::Auto) {
            return no("mesher.default auto");
        }
        partition.opening_layers = None;
    }
    if !from_core
        && partition
            .opening_layers
            .as_ref()
            .is_some_and(duct::OpeningLayers::any)
    {
        notes.push(format!(
            "the settings have format_version {}, so the layers at the openings are built as before: the first one at the opening, growing into the part. With format_version 3 the first one lies at the polyhedra and they grow towards the opening",
            version(s)
        ));
    }
    let fill = sweep_fill(&partition, level, s)?;
    let handoff = s.output.handoff.unwrap_or_default();
    let (units, units_from) = units_of(data, s)?;
    let extra = s.output.extra_files(units);
    let mut written = written_out(&partition, level, s, fill.as_ref(), handoff, extra)?;
    written.units = Some(units);
    let from = if has_opening(patch_map) {
        "the equivalent radius of the smallest opening, sqrt(A / pi)"
    } else {
        "the domain, 3 V / A (no opening)"
    };
    Ok(Resolved {
        partition,
        settings: written,
        handoff,
        extra,
        fill,
        regions: s.mesher.regions.clone(),
        units,
        units_from,
        size_basis: json!({"length": length, "from": from, "level": level, "factor": level.factor()}),
        notes,
    })
}

/// The grid of a block topology and the settings it was built with.
pub struct BlockResolved {
    pub algorithm: VolumeAlgorithm,
    /// The algorithm is the default, not set by `mesher.block`: when the
    /// default grid cannot be built, the build takes TFI and says why.
    pub defaulted: bool,
    pub handoff: HandoffFormat,
    pub extra: duct::ExtraFiles,
    /// `output.full_part`.
    pub full_part: bool,
    /// The unit of the lengths of the topology.
    pub units: Units,
    pub settings: MeshSettings,
}

/// The default grid of a block topology (maintainer card, 2026-12-05,
/// replacing the elliptic default of 2026-11-30): the fold-free variational
/// smoother, with the wall terms where the topology has a wall patch.
pub fn default_block_algorithm() -> VolumeAlgorithm {
    VolumeAlgorithm::Variational {
        wall_orthogonality: None,
        wall_sliding: None,
        volume_weight: None,
        wall_weight: None,
        max_iterations: None,
    }
}

/// The settings of a block topology: the topology holds the blocks, the
/// cell counts and spacings, so the keys of the surface meshers (`size`,
/// `layers`, `shells`, `advanced`, `mesher.core`, `sweep`, `regions`) are
/// refused, naming the tool that sets the counts.
///
/// `units` is the unit the topology says; `units` of the settings goes
/// before it, and metres are taken where neither says one.
pub fn resolve_block(
    settings: &MeshSettings,
    units: Option<Units>,
) -> Result<BlockResolved, EngineError> {
    check_format(settings)?;
    let s = settings;
    let not_here = |key: &str| {
        Err(invalid(format!(
            "{key} does not apply to a block topology: its cell counts and spacings are set in the topology (kofl call block.set_count, block.set_distribution)"
        )))
    };
    if s.size != SizeSettings::default() {
        return not_here("size");
    }
    if s.layers != LayerSettings::default() {
        return not_here("layers");
    }
    if !s.shells.is_empty() {
        return not_here("shells");
    }
    if s.zones.is_some() {
        return not_here("zones");
    }
    if s.domains.is_some() {
        return not_here("domains");
    }
    if s.advanced != AdvancedSettings::default() {
        return not_here("advanced");
    }
    if s.mesher.core.is_some() {
        return not_here("mesher.core");
    }
    if !s.mesher.sweep.is_empty() {
        return not_here("mesher.sweep");
    }
    if !s.mesher.regions.is_empty() {
        return not_here("mesher.regions");
    }
    if !s.mesher.layouts.is_empty() {
        return Err(invalid(
            "mesher.layouts does not apply to a block topology: the layouts are chosen when the blocking is proposed (kofl mesh PART DIR --mesher block --plan --settings FILE); the topology already has its blocks",
        ));
    }
    if s.mesher.axis.is_some() {
        return Err(invalid(
            "mesher.axis does not apply to a block topology: the axis of a half model or a whole part of revolution is named when the blocking is proposed (kofl mesh PART DIR --mesher block --plan --settings FILE); the topology already has its blocks",
        ));
    }
    if let Some(m) = s.mesher.default
        && m != MesherKind::Block
    {
        return Err(invalid(format!(
            "mesher.default {}: a block topology is meshed by the block mesher (mesher.default block)",
            serde_json::to_value(m)
                .unwrap_or_default()
                .as_str()
                .unwrap_or("")
        )));
    }
    let defaulted = s.mesher.block.is_none();
    let algorithm = s
        .mesher
        .block
        .clone()
        .unwrap_or_else(default_block_algorithm);
    let handoff = s.output.handoff.unwrap_or_default();
    let units = s.units.or(units).unwrap_or(Units::Metres);
    let extra = s.output.extra_files(units);
    let written = MeshSettings {
        format: Some(SETTINGS_FORMAT.into()),
        format_version: Some(SETTINGS_VERSION),
        units: Some(units),
        mesher: MesherSettings {
            default: Some(MesherKind::Block),
            block: Some(algorithm.clone()),
            ..MesherSettings::default()
        },
        output: OutputSettings {
            handoff: Some(handoff),
            paraview: Some(extra.paraview),
            gmsh: Some(extra.gmsh),
            full_part: s.output.full_part,
        },
        ..MeshSettings::default()
    };
    Ok(BlockResolved {
        algorithm,
        defaulted,
        handoff,
        extra,
        full_part: s.output.full_part == Some(true),
        units,
        settings: written,
    })
}

/// The settings of a proposed blocking (`mesher.default: block` on a
/// surface, with `--plan`): the proposal's options, the layout chosen per
/// region and the settings with every choice written out (the caller
/// fills in `mesher.layouts` with the layouts the proposal kept).
pub struct ProposalResolved {
    pub options: crate::block_propose::ProposeOptions,
    pub layouts: BTreeMap<usize, String>,
    /// The unit of the surface, which the topology says.
    pub units: Units,
    pub settings: MeshSettings,
}

/// The settings of a proposed blocking. The keys that shape it are
/// `size.level` (cells around a section: 16, 24, 32),
/// `mesher.sweep.cells_around` and `core_fraction`, `layers.first_height`
/// and `growth` (the wall spacing of the block edges; uniform edges
/// without), `mesher.layouts` and `mesher.axis` (the axis of a half model or a
/// whole part of revolution, named by hand). Every other key belongs to a mesh, which a proposal
/// does not write, and is refused by name.
///
/// `units` is the unit of the surface ([`units_of`]): the topology says it.
pub fn resolve_proposal(
    settings: &MeshSettings,
    units: Units,
) -> Result<ProposalResolved, EngineError> {
    check_format(settings)?;
    let s = settings;
    let not_here = |key: &str, instead: &str| {
        Err(invalid(format!(
            "{key} does not apply to a proposed blocking (mesher.default block on a surface): {instead}"
        )))
    };
    let counts = "the proposal takes its cell size from size.level or mesher.sweep.cells_around; counts and spacings of single edges are set on it afterwards (kofl call block.set_count, block.set_distribution)";
    if s.size.min.is_some() {
        return not_here("size.min", counts);
    }
    if s.size.max.is_some() {
        return not_here("size.max", counts);
    }
    if !s.size.sources.is_empty() || !s.size.frames.is_empty() {
        return not_here("size.sources", counts);
    }
    let wall = "the wall spacing of the blocks is layers.first_height with layers.growth";
    if s.layers.count.is_some() {
        return not_here("layers.count", wall);
    }
    if !s.layers.none_on.is_empty() || !s.layers.yield_on.is_empty() {
        return not_here("layers.none_on and layers.yield_on", wall);
    }
    if s.layers.openings != OpeningLayerSettings::default() {
        return not_here("layers.openings", wall);
    }
    if !s.shells.is_empty() {
        return not_here(
            "shells",
            "blocks around zero-thickness shells are not proposed yet",
        );
    }
    if s.zones.is_some() {
        return not_here("zones", "rotor and stator zones are not proposed yet");
    }
    if s.domains.is_some() {
        return not_here(
            "domains",
            "blocks for several regions come from a block topology with zones",
        );
    }
    if s.advanced != AdvancedSettings::default() {
        return not_here("advanced", "it holds keys of the polyhedral mesher");
    }
    if s.mesher.core.is_some() {
        return not_here("mesher.core", "it is the core of the polyhedral mesher");
    }
    if s.mesher.sweep.axial_size.is_some() {
        return not_here(
            "mesher.sweep.axial_size",
            "the cells along a pipe take the size of the cells around it; change a count with kofl call block.set_count",
        );
    }
    if !s.mesher.regions.is_empty() {
        return not_here(
            "mesher.regions",
            "it chooses the mesher of the regions of auto; the layout of a region of the proposal is mesher.layouts",
        );
    }
    let grid = "it belongs to the grid: pass it when gridding the confirmed proposal (kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm)";
    if s.mesher.block.is_some() {
        return not_here("mesher.block", grid);
    }
    if s.output != OutputSettings::default() {
        return not_here("output", grid);
    }
    if let Some(m) = s.mesher.default
        && m != MesherKind::Block
    {
        return Err(invalid(
            "a proposed blocking is mesher.default block (or --mesher block)",
        ));
    }
    let d = crate::block_propose::ProposeOptions::default();
    let cells_around = s
        .mesher
        .sweep
        .cells_around
        .unwrap_or(s.size.level.unwrap_or_default().cells_around());
    if cells_around < 8 || !cells_around.is_multiple_of(4) {
        return Err(invalid(
            "mesher.sweep.cells_around must be a multiple of 4 and at least 8",
        ));
    }
    let core_fraction = s.mesher.sweep.core_fraction.unwrap_or(d.core_fraction);
    if !(core_fraction > 0.2 && core_fraction < 0.8) {
        return Err(invalid(
            "mesher.sweep.core_fraction must be above 0.2 and below 0.8",
        ));
    }
    positive("layers.first_height", s.layers.first_height)?;
    if s.layers.growth.is_some() && s.layers.first_height.is_none() {
        return Err(invalid(
            "layers.growth is the growth from the wall cell layers.first_height, which is not set (without it the block edges are uniform)",
        ));
    }
    let max_growth = s.layers.growth.unwrap_or(d.max_growth);
    if !(max_growth > 1.0 && max_growth <= 2.0) {
        return Err(invalid("layers.growth must be above 1 and at most 2"));
    }
    for (region, name) in &s.mesher.layouts {
        if name.is_empty() {
            return Err(invalid(format!(
                "mesher.layouts: region {region} has an empty layout name"
            )));
        }
    }
    let axis = match s.mesher.axis {
        Some(a) => {
            let [point, direction] = [a.point, a.direction].map(|[x, y, z]| Vec3::new(x, y, z));
            let length = direction.length();
            if !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite())
                || !(length.is_finite() && length > 0.0)
            {
                return Err(invalid(
                    "mesher.axis is a point and a direction of three numbers each, the direction not all zeros: {\"point\": [x, y, z], \"direction\": [x, y, z]}",
                ));
            }
            Some(crate::block_propose::HandAxis { point, direction })
        }
        None => None,
    };
    let written = MeshSettings {
        format: Some(SETTINGS_FORMAT.into()),
        format_version: Some(SETTINGS_VERSION),
        units: Some(units),
        size: SizeSettings {
            level: s.size.level,
            ..SizeSettings::default()
        },
        layers: LayerSettings {
            first_height: s.layers.first_height,
            growth: s.layers.first_height.map(|_| max_growth),
            ..LayerSettings::default()
        },
        mesher: MesherSettings {
            default: Some(MesherKind::Block),
            sweep: SweepSettings {
                cells_around: Some(cells_around),
                core_fraction: Some(core_fraction),
                axial_size: None,
            },
            layouts: s.mesher.layouts.clone(),
            axis: s.mesher.axis,
            ..MesherSettings::default()
        },
        ..MeshSettings::default()
    };
    Ok(ProposalResolved {
        options: crate::block_propose::ProposeOptions {
            cells_around,
            first_height: s.layers.first_height,
            max_growth,
            core_fraction,
            axis,
            ..d
        },
        layouts: s.mesher.layouts.clone(),
        units,
        settings: written,
    })
}

/// The sweep fill of `auto`: the layer stack of the partition (one stack
/// for the whole mesh, maintainer 2026-11-30), the cells around by level.
/// What the fill and its join cannot do yet is refused with the key.
fn sweep_fill(
    p: &Partition,
    level: Level,
    s: &MeshSettings,
) -> Result<Option<FillOptions>, EngineError> {
    let w = &s.mesher.sweep;
    if s.mesher.default != Some(MesherKind::Auto) {
        if !w.is_empty() {
            return Err(invalid(
                "mesher.sweep sets the swept sections of mesher.default auto",
            ));
        }
        if !s.mesher.regions.is_empty() {
            return Err(invalid(
                "mesher.regions sets the regions of mesher.default auto",
            ));
        }
        return Ok(None);
    }
    let refuse = |key: &str| {
        Err(invalid(format!(
            "{key} with mesher.default auto: the sweep fill does not take it yet; use mesher.default polyhedral"
        )))
    };
    if !s.shells.is_empty() {
        return refuse("shells");
    }
    if s.zones.is_some() {
        return refuse("zones");
    }
    if s.domains.is_some() {
        return refuse("domains");
    }
    if !s.layers.none_on.is_empty() {
        return refuse("layers.none_on");
    }
    if !s.layers.yield_on.is_empty() {
        return refuse("layers.yield_on");
    }
    if s.mesher.core.is_some_and(|c| c != CoreKind::MedianDual) {
        return refuse("mesher.core other than median_dual");
    }
    let a = &s.advanced;
    if a.lloyd_iterations.is_some()
        || a.hex_core.is_some()
        || a.wall_join.is_some_and(|w| w != WallJoinKind::default())
    {
        return refuse("advanced.lloyd_iterations, wall_join or hex_core");
    }
    let cells_around = w.cells_around.unwrap_or(level.cells_around());
    if cells_around < 8 || !cells_around.is_multiple_of(4) {
        return Err(invalid(
            "mesher.sweep.cells_around must be a multiple of 4 and at least 8",
        ));
    }
    if let Some(c) = w.core_fraction
        && !(c > 0.0 && c < 1.0)
    {
        return Err(invalid(
            "mesher.sweep.core_fraction must lie between 0 and 1",
        ));
    }
    positive("mesher.sweep.axial_size", w.axial_size)?;
    let d = FillOptions::default();
    Ok(Some(FillOptions {
        cells_around,
        layers: p.layers,
        growth: p.growth,
        first_height: Some(p.first_thickness),
        core_fraction: w.core_fraction.unwrap_or(d.core_fraction),
        axial_size: w.axial_size,
        ..d
    }))
}

/// The settings with every choice of `partition` written out.
fn written_out(
    p: &Partition,
    level: Level,
    s: &MeshSettings,
    fill: Option<&FillOptions>,
    handoff: HandoffFormat,
    extra: duct::ExtraFiles,
) -> Result<MeshSettings, EngineError> {
    let scaffold = p
        .volume_scaffold
        .as_ref()
        .ok_or_else(|| invalid("no scaffold"))?;
    let b = &scaffold.build;
    let (frames, sources) = b
        .grading
        .as_ref()
        .map(|g| (g.frames.clone(), g.sources.clone()))
        .unwrap_or_default();
    let old = version(s) < OPENINGS_FROM_CORE;
    Ok(MeshSettings {
        format: Some(SETTINGS_FORMAT.into()),
        format_version: Some(if old { 2 } else { SETTINGS_VERSION }),
        units: s.units,
        resolution: s.resolution,
        size: SizeSettings {
            level: Some(level),
            min: Some(b.min_size),
            max: Some(b.max_size),
            sources,
            frames,
        },
        layers: LayerSettings {
            count: Some(p.layers),
            first_height: Some(p.first_thickness),
            growth: Some(p.growth),
            keep_first: (scaffold.keep_first_layers > 0).then_some(scaffold.keep_first_layers),
            none_on: p.no_layers.clone(),
            yield_on: p.layers_yield.clone(),
            // version 3 keeps what was asked for: a default stays free to
            // give way when another value is changed
            openings: if old {
                p.opening_layers
                    .as_ref()
                    .map(|o| OpeningLayerSettings {
                        count: Some(o.layers),
                        first_height: o.thickness.map(FirstHeight::Length),
                        growth: Some(o.growth),
                        patches: BTreeMap::new(),
                    })
                    .unwrap_or_default()
            } else {
                s.layers.openings.clone()
            },
        },
        mesher: MesherSettings {
            default: Some(s.mesher.default.unwrap_or_default()),
            core: Some(scaffold.core),
            sweep: fill
                .map(|f| SweepSettings {
                    cells_around: Some(f.cells_around),
                    core_fraction: Some(f.core_fraction),
                    axial_size: f.axial_size,
                })
                .unwrap_or_default(),
            regions: s.mesher.regions.clone(),
            block: None,
            layouts: BTreeMap::new(),
            axis: None,
        },
        shells: p.shells.clone(),
        zones: p.zones.clone(),
        domains: p.domains.clone(),
        output: OutputSettings {
            handoff: Some(handoff),
            paraview: Some(extra.paraview),
            gmsh: Some(extra.gmsh),
            full_part: None,
        },
        advanced: AdvancedSettings {
            tolerance: Some(b.tolerance),
            rate: Some(b.rate),
            rim_size: b.rim_size,
            feature_angle: Some(b.feature_angle),
            feature_lines: b.feature_lines.then_some(true),
            iterations: Some(b.iterations),
            thickness: b.thickness,
            max_relative_geometry_error: Some(scaffold.max_relative_geometry_error),
            max_wall_deviation: scaffold.max_wall_deviation,
            lloyd_iterations: scaffold.lloyd_iterations,
            wall_join: Some(scaffold.wall_join),
            hex_core: scaffold.hex_core,
            merge_cells_above: scaffold.merge_cells_above,
            plain_layer_growth: scaffold.plain_layer_growth.then_some(true),
            flat_wall_faces: scaffold.flat_wall_faces.then_some(true),
            tolerance_of: (!scaffold.tolerance_of.is_empty())
                .then(|| scaffold.tolerance_of.clone()),
        },
        dimension: s.dimension,
        mesh2d: s.mesh2d.clone(),
    })
}

/// The digest a patch map names for its STL or surface file
/// (`source_sha256`, see [`crate::surface`]).
pub fn source_digest(data: &[u8]) -> Result<String, EngineError> {
    crate::surface::source_digest(data)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings(v: serde_json::Value) -> MeshSettings {
        serde_json::from_value(v).unwrap()
    }

    // Invariant (BS-30): the settings of a proposed blocking are the few
    // keys that shape it (level or cells around, core fraction, wall
    // spacing, the layout per region), written out so that a rerun with
    // them proposes the same blocks; a key of a mesh is refused by name
    // instead of being dropped silently, and the mesh settings refuse
    // `mesher.layouts`. A resolver that ignored `mesher.layouts`, or took
    // `size.max` without effect, breaks it; the CLI test passes one
    // settings file only.
    #[test]
    fn proposal_settings_are_resolved_and_foreign_keys_refused() {
        let r = resolve_proposal(&MeshSettings::default(), Units::Metres).unwrap();
        assert_eq!(r.options.cells_around, 16);
        assert_eq!(r.options.first_height, None);
        assert!(r.layouts.is_empty());
        let w = serde_json::to_value(&r.settings).unwrap();
        assert_eq!(w["mesher"]["default"], "block");
        assert_eq!(w["mesher"]["sweep"]["cells_around"], 16);
        assert_eq!(w["mesher"]["sweep"]["core_fraction"], 0.5);
        assert!(w.get("layers").is_none(), "{w}");

        let r = resolve_proposal(
            &settings(serde_json::json!({
                "size": {"level": "fine"},
                "layers": {"first_height": 0.01, "growth": 1.2},
                "mesher": {"sweep": {"core_fraction": 0.6}, "layouts": {"0": "ogrid"}},
            })),
            Units::Metres,
        )
        .unwrap();
        assert_eq!(r.options.cells_around, 32);
        assert_eq!(r.options.first_height, Some(0.01));
        assert_eq!(r.options.max_growth, 1.2);
        assert_eq!(r.options.core_fraction, 0.6);
        assert_eq!(r.layouts.get(&0).map(String::as_str), Some("ogrid"));
        // what it wrote resolves to the same
        let again = resolve_proposal(&r.settings, Units::Metres).unwrap();
        assert_eq!(again.options, r.options);
        assert_eq!(again.layouts, r.layouts);
        // cells around wins over the level
        let r = resolve_proposal(
            &settings(serde_json::json!({
                "size": {"level": "fine"}, "mesher": {"sweep": {"cells_around": 20}},
            })),
            Units::Metres,
        )
        .unwrap();
        assert_eq!(r.options.cells_around, 20);

        for (bad, names) in [
            (serde_json::json!({"size": {"max": 0.1}}), "size.max"),
            (serde_json::json!({"layers": {"count": 5}}), "layers.count"),
            (
                serde_json::json!({"layers": {"growth": 1.2}}),
                "layers.growth",
            ),
            (serde_json::json!({"advanced": {"rate": 0.3}}), "advanced"),
            (
                serde_json::json!({"mesher": {"regions": {"0": "sweep"}}}),
                "mesher.regions",
            ),
            (
                serde_json::json!({"mesher": {"block": {"kind": "tfi"}}}),
                "mesher.block",
            ),
            (serde_json::json!({"output": {"gmsh": true}}), "output"),
            (
                serde_json::json!({"mesher": {"sweep": {"cells_around": 18}}}),
                "cells_around",
            ),
            (serde_json::json!({"mesher": {"default": "auto"}}), "block"),
        ] {
            let e = resolve_proposal(&settings(bad.clone()), Units::Metres).err();
            assert!(
                e.as_ref().is_some_and(|e| e.message.contains(names)),
                "{bad}: {e:?}"
            );
        }
        // the layouts belong to a proposal only
        let layouts = settings(serde_json::json!({"mesher": {"layouts": {"0": "ogrid"}}}));
        let e = resolve_block(&layouts, None).err().unwrap();
        assert!(e.message.contains("mesher.layouts"), "{e:?}");
    }

    // Invariant (BS-24, BS-30): `mesher.axis`, the axis of a half model
    // or a whole part named by hand, reaches the proposal as a line and is written out
    // with the settings, so that a rerun with them blocks round the same
    // axis; an axis without a direction, or a number that is none, is
    // refused with the form the key takes; a block topology and the
    // surface meshers refuse the key by name (they block nothing round an
    // axis). A resolver that dropped the key would block round the axis
    // the walls give, or refuse the part, silently; one that wrote it
    // only when asked would lose it in `settings.json` of the plan. The
    // engine tests pass the line in the options, not in the settings.
    #[test]
    fn the_axis_of_a_half_model_is_a_setting_of_the_proposal_alone() {
        let r = resolve_proposal(
            &settings(serde_json::json!({
                "mesher": {"axis": {"point": [1.0, 0.0, 2.0], "direction": [0.0, 0.0, -2.0]}},
            })),
            Units::Metres,
        )
        .unwrap();
        let axis = r.options.axis.expect("the axis");
        assert_eq!(axis.point, Vec3::new(1.0, 0.0, 2.0));
        assert_eq!(axis.direction, Vec3::new(0.0, 0.0, -2.0));
        let w = serde_json::to_value(&r.settings).unwrap();
        assert_eq!(
            w["mesher"]["axis"],
            serde_json::json!({"point": [1.0, 0.0, 2.0], "direction": [0.0, 0.0, -2.0]})
        );
        let again = resolve_proposal(&r.settings, Units::Metres).unwrap();
        assert_eq!(again.options, r.options);
        // none without the key
        assert_eq!(
            resolve_proposal(&MeshSettings::default(), Units::Metres)
                .unwrap()
                .options
                .axis,
            None
        );
        let e = resolve_proposal(
            &settings(serde_json::json!({
                "mesher": {"axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 0.0]}},
            })),
            Units::Metres,
        )
        .err()
        .unwrap();
        assert!(
            e.message.contains("mesher.axis is a point and a direction"),
            "{e:?}"
        );
        // three numbers each, nothing else
        for bad in [
            serde_json::json!({"mesher": {"axis": {"point": [0.0, 0.0], "direction": [0.0, 0.0, 1.0]}}}),
            serde_json::json!({"mesher": {"axis": {"point": [0.0, 0.0, 0.0]}}}),
            serde_json::json!({"mesher": {"axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0], "angle": 180}}}),
        ] {
            assert!(
                serde_json::from_value::<MeshSettings>(bad.clone()).is_err(),
                "{bad}"
            );
        }
        let axis = settings(serde_json::json!({
            "mesher": {"axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, 1.0]}},
        }));
        let e = resolve_block(&axis, None).err().unwrap();
        assert!(
            e.message
                .contains("mesher.axis does not apply to a block topology"),
            "{e:?}"
        );
        let map = PatchMap::Map(crate::patches::PatchMap {
            format: String::new(),
            format_version: String::new(),
            source_sha256: String::new(),
            facet_count: 0,
            patches: Vec::new(),
            facet_patch: Vec::new(),
            resolution: None,
        });
        let e = resolve(b"", &map, &axis).err().unwrap();
        assert!(
            e.message
                .contains("mesher.axis names the axis of a half model"),
            "{e:?}"
        );
    }
}
