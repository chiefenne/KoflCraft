//! Feature lines of a surface, prepared for meshing (FE-01 to FE-09):
//! detect the lines, propose keep or relax, set marks by hand, list the
//! small features. Everything is stored in the surface file (format 1.1,
//! `mesh_io::surface_file`), which MurmelCraft shows and edits and
//! `kofl mesh` follows. The methods are those of the shared crate
//! `mesh-features`; this module is the file around them.
//!
//! One rule keeps the file and the mesh in step: a file with marked lines
//! is meshed with exactly these marks. The proposal is made here, once,
//! with one cell size the engineer gives; later steps (`set`) run it
//! again with the stored settings, and marks by hand always win.

use mesh_features::{
    Action, CellSize, Class, DetectOptions, Detection, Kind, Proposal, Reason, SmallFeature,
    SmallOptions, Surface,
};
use mesh_io::handoff::Patch;
use mesh_io::surface_file::{FeatureLines, SurfaceFile};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::patches::PatchMap;
use crate::{EngineError, ErrorCode};

pub use mesh_features::{Action as SmallAction, End as LineEnd};
pub use mesh_io::surface_file::SurfaceFile as PreparedSurface;

/// The bytes of `file` as a surface file (1.1 with feature lines).
pub fn to_bytes(file: &SurfaceFile) -> Result<Vec<u8>, EngineError> {
    let mut bytes = Vec::new();
    mesh_io::surface_file::write(file, env!("CARGO_PKG_VERSION"), &mut bytes)
        .map_err(|e| invalid(e.to_string()))?;
    Ok(bytes)
}

/// Cells across a thin gap (FE-06).
pub const GAP_CELLS: f64 = 3.0;

fn invalid(m: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, m.into())
}

/// The settings a file was prepared with (`feature_settings`) and a
/// small feature as stored (`small_features`): the shared crate's types
/// (HEAL-08), so MurmelCraft and KoflCraft read the same JSON.
pub use mesh_features::{FeatureSettings as Settings, StoredCap, StoredSmall};

/// The surface file of an STL or a surface file in `data`. An STL takes
/// its patches from `patches` (one patch `surface` without); a surface
/// file keeps its own unless `patches` is given.
pub fn open(data: &[u8], patches: Option<&PatchMap>) -> Result<SurfaceFile, EngineError> {
    let mut file = if crate::surface::is_surface_file(data) {
        crate::surface::read_surface_file(data)?
    } else {
        let (surface, digest) =
            crate::surface::import_closed_at(data, patches.and_then(|m| m.resolution), None)?;
        SurfaceFile {
            format_version: "1.0".into(),
            writer_version: None,
            stl_sha256: Some(digest),
            stl_name: None,
            stl_format: None,
            units: crate::step_input::is_step(data).then_some(mesh_core::units::Units::Metres),
            points: surface.vertices().iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: surface
                .facets()
                .iter()
                .map(|f| f.triangle.vertices)
                .collect(),
            facet_patch: vec![0; surface.facets().len()],
            patches: vec![Patch {
                name: "surface".into(),
                source_name: None,
                role: mesh_io::handoff::PatchRole::Unspecified,
            }],
            patch_colors: None,
            features: None,
            heal_log: None,
        }
    };
    if let Some(map) = patches {
        if map.facet_count != file.triangles.len()
            || map.source_sha256 != crate::surface::file_digest(&file)
        {
            return Err(invalid(
                "the patch map belongs to another surface (its digest or facet count differs)",
            ));
        }
        file.facet_patch = map.facet_patch.clone();
        file.patches = map
            .patches
            .iter()
            .map(|p| Patch {
                name: p.name.clone(),
                source_name: p.source_name.clone(),
                role: p.role,
            })
            .collect();
        file.patch_colors = None;
    }
    Ok(file)
}

fn surface_of(file: &SurfaceFile) -> Result<Surface, EngineError> {
    let triangles = file
        .triangles
        .iter()
        .map(|t| {
            let mut out = [0u32; 3];
            for (o, &v) in out.iter_mut().zip(t) {
                *o = u32::try_from(v).map_err(|_| invalid("the surface has too many points"))?;
            }
            Ok(out)
        })
        .collect::<Result<Vec<_>, EngineError>>()?;
    Surface::new(file.points.clone(), triangles)
        .map_err(|e| invalid(format!("the surface cannot carry feature lines: {e}")))
}

/// The settings stored in `file`, or the defaults.
pub fn settings_of(file: &SurfaceFile) -> Result<Settings, EngineError> {
    match file.features.as_ref().map(|f| f.settings.as_str()) {
        None | Some("") => Ok(Settings::default()),
        Some(text) => serde_json::from_str(text).map_err(|e| {
            invalid(format!(
                "the feature settings in the surface file cannot be read ({e}); run edge.detect again"
            ))
        }),
    }
}

/// The small features stored in `file`.
pub fn small_of(file: &SurfaceFile) -> Result<Vec<StoredSmall>, EngineError> {
    match file.features.as_ref().map(|f| f.small_features.as_str()) {
        None | Some("") => Ok(Vec::new()),
        Some(text) => serde_json::from_str(text).map_err(|e| {
            invalid(format!(
                "the small features in the surface file cannot be read ({e}); run edge.propose again"
            ))
        }),
    }
}

fn class_of(code: i8) -> Class {
    match code {
        1 => Class::Keep,
        2 => Class::Relax,
        _ => Class::Unmarked,
    }
}

/// The marks by hand of `file`, per edge of `surface` (FE-08).
fn by_hand(file: &SurfaceFile, surface: &Surface) -> Vec<Class> {
    let Some(f) = &file.features else {
        return vec![Class::Unmarked; surface.edges.len()];
    };
    let lines: Vec<(Vec<u32>, Class)> = f
        .lines
        .iter()
        .zip(&f.class)
        .zip(&f.origin)
        .filter(|(_, o)| **o == 1)
        .map(|((points, class), _)| (points.iter().map(|&p| p as u32).collect(), class_of(*class)))
        .collect();
    let marks: Vec<(&[u32], Class)> = lines.iter().map(|(p, c)| (p.as_slice(), *c)).collect();
    mesh_features::hand_marks(surface, &marks)
}

fn patch_ids(file: &SurfaceFile) -> Vec<i32> {
    file.facet_patch.iter().map(|&p| p as i32).collect()
}

fn settings_text(settings: &Settings) -> Result<String, EngineError> {
    serde_json::to_string(settings).map_err(|e| invalid(e.to_string()))
}

/// Detect the feature lines of `file` and store them unmarked; marks set
/// by hand stay on their edges (FE-01, FE-08). Classes of an earlier
/// proposal are dropped: run [`propose`] again.
pub fn detect(file: &mut SurfaceFile, options: DetectOptions) -> Result<Detection, EngineError> {
    let surface = surface_of(file)?;
    let hand = by_hand(file, &surface);
    let detection = mesh_features::detect(&surface, &options, Some(&patch_ids(file)));
    let mut stored = FeatureLines::default();
    for line in &detection.lines {
        // a line under one hand mark keeps it
        let mark =
            line.edges.first().map(|&e| hand[e as usize]).filter(|&m| {
                m != Class::Unmarked && line.edges.iter().all(|&e| hand[e as usize] == m)
            });
        stored
            .lines
            .push(line.points.iter().map(|&p| p as usize).collect());
        match mark {
            Some(Class::Keep) => {
                stored.class.push(1);
                stored.origin.push(1);
                stored.reason.push(Reason::KeptByHand.code());
            }
            Some(_) => {
                stored.class.push(2);
                stored.origin.push(1);
                stored.reason.push(Reason::RelaxedByHand.code());
            }
            None => {
                stored.class.push(0);
                stored.origin.push(0);
                stored.reason.push(0);
            }
        }
    }
    let mut settings = settings_of(file)?;
    settings.detect = options;
    stored.settings = settings_text(&settings)?;
    file.features = Some(stored);
    Ok(detection)
}

/// What [`propose`] found.
pub struct Prepared {
    pub proposal: Proposal,
    pub small: Vec<StoredSmall>,
}

/// Propose keep or relax for every line and list the small features, with
/// the stored settings (FE-04 to FE-06); `cell_size` and `min_size`
/// replace the stored ones. Marks and small-feature actions set by hand
/// stay.
pub fn propose(
    file: &mut SurfaceFile,
    cell_size: Option<f64>,
    min_size: Option<f64>,
) -> Result<Prepared, EngineError> {
    let mut settings = settings_of(file)?;
    let cell = cell_size.or(settings.cell_size).ok_or_else(|| {
        invalid("the proposal needs the cell size the mesh will have: give cell_size")
    })?;
    if !(cell.is_finite() && cell > 0.0) {
        return Err(invalid("cell_size must be a positive number"));
    }
    let min = min_size.or(settings.min_size).unwrap_or(cell / 6.0);
    if !(min.is_finite() && min > 0.0 && min <= cell) {
        return Err(invalid(
            "min_size must be positive and not larger than cell_size",
        ));
    }
    settings.cell_size = Some(cell);
    settings.min_size = Some(min);
    // FE-06: a narrow ring the smallest cell can resolve keeps its lines
    settings.propose.resolve_rings = Some(min);
    let surface = surface_of(file)?;
    let hand = by_hand(file, &surface);
    let before = small_of(file)?;
    let detection = mesh_features::detect(&surface, &settings.detect, Some(&patch_ids(file)));
    let size = CellSize::Uniform(cell);
    let proposal =
        mesh_features::propose(&surface, &detection, size, Some(&hand), &settings.propose);
    let found = mesh_features::small_features(
        &surface,
        &proposal,
        size,
        &SmallOptions {
            gap_cells: GAP_CELLS,
            min_size: min,
            min_size_zones: settings.min_size_zones.clone(),
            ..Default::default()
        },
    );
    // an action set by hand stays on the feature of the same kind at the
    // same place
    let small: Vec<StoredSmall> = found
        .into_iter()
        .enumerate()
        .map(|(number, feature)| {
            let old = before.iter().find(|o| {
                o.by_hand
                    && o.feature.kind == feature.kind
                    && distance(o.feature.location, feature.location)
                        <= feature.size.max(feature.cell)
            });
            match old {
                Some(o) => StoredSmall {
                    number,
                    feature: SmallFeature {
                        action: o.feature.action,
                        ..feature
                    },
                    by_hand: true,
                    // a cap belongs to the old place: the cap step finds it again
                    cap: None,
                    not_capped: None,
                },
                None => StoredSmall {
                    number,
                    feature,
                    by_hand: false,
                    cap: None,
                    not_capped: None,
                },
            }
        })
        .collect();
    let mut stored = FeatureLines::default();
    for (line, mark) in proposal.lines.iter().zip(&proposal.marks) {
        stored
            .lines
            .push(line.points.iter().map(|&p| p as usize).collect());
        stored.class.push(mark.class as i8);
        stored.origin.push(i8::from(matches!(
            mark.reason,
            Reason::KeptByHand | Reason::RelaxedByHand
        )));
        stored.reason.push(mark.reason.code());
    }
    stored.settings = settings_text(&settings)?;
    stored.small_features = serde_json::to_string(&small).map_err(|e| invalid(e.to_string()))?;
    file.features = Some(stored);
    Ok(Prepared { proposal, small })
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Which lines a mark by hand goes to.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Selection {
    /// Line numbers, as `edge.list` shows them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub lines: Vec<usize>,
    /// All lines that lie wholly in this box (`min`, `max`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inside: Option<[[f64; 3]; 2]>,
    /// All lines with this reason code (as `edge.list` shows it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<i16>,
}

/// The class a mark by hand sets: `auto` hands the line back to the
/// proposal.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SetClass {
    Keep,
    Relax,
    Auto,
}

/// Mark the selected lines by hand and, when the file has a proposal, run
/// it again so the lines that depend on them follow (FE-08). Returns the
/// numbers of the lines marked, as they were before the call.
pub fn set(
    file: &mut SurfaceFile,
    selection: &Selection,
    class: SetClass,
) -> Result<Vec<usize>, EngineError> {
    let Some(stored) = file.features.as_mut().filter(|f| !f.lines.is_empty()) else {
        return Err(invalid(
            "the surface file has no feature lines yet: run edge.detect or edge.propose first",
        ));
    };
    if let Some(&n) = selection.lines.iter().find(|&&n| n >= stored.lines.len()) {
        return Err(invalid(format!(
            "there is no line {n}; the file has lines 0 to {}",
            stored.lines.len() - 1
        )));
    }
    let points = &file.points;
    let mut chosen: Vec<usize> = selection.lines.clone();
    for (n, line) in stored.lines.iter().enumerate() {
        let in_box = selection.inside.is_some_and(|[lo, hi]| {
            line.iter()
                .all(|&p| (0..3).all(|k| points[p][k] >= lo[k] && points[p][k] <= hi[k]))
        });
        let with_reason = selection.reason.is_some_and(|r| stored.reason[n] == r);
        let wanted = match (selection.inside.is_some(), selection.reason.is_some()) {
            (true, true) => in_box && with_reason,
            (true, false) => in_box,
            (false, true) => with_reason,
            (false, false) => false,
        };
        if wanted {
            chosen.push(n);
        }
    }
    chosen.sort_unstable();
    chosen.dedup();
    if chosen.is_empty() {
        return Err(invalid("the selection holds no line"));
    }
    for &n in &chosen {
        // open borders and borders between patches are always kept (FE-03)
        let fixed = [Reason::Border.code(), Reason::PatchBorder.code()].contains(&stored.reason[n]);
        if fixed && class != SetClass::Keep {
            return Err(invalid(format!(
                "line {n} is a border of the surface or between two patches and is always kept; merge the patches to give it up"
            )));
        }
        match class {
            SetClass::Keep => {
                stored.class[n] = 1;
                stored.origin[n] = 1;
                stored.reason[n] = Reason::KeptByHand.code();
            }
            SetClass::Relax => {
                stored.class[n] = 2;
                stored.origin[n] = 1;
                stored.reason[n] = Reason::RelaxedByHand.code();
            }
            SetClass::Auto => {
                stored.class[n] = 0;
                stored.origin[n] = 0;
                stored.reason[n] = 0;
            }
        }
    }
    if settings_of(file)?.cell_size.is_some() {
        propose(file, None, None)?;
    }
    Ok(chosen)
}

/// Set the action of small features by hand: `relax` lets the mesh go
/// over a feature (a thin gap then no longer stops the run), `auto` hands
/// it back to the rule (FE-06).
pub fn set_small(
    file: &mut SurfaceFile,
    numbers: &[usize],
    relax: bool,
) -> Result<(), EngineError> {
    let mut small = small_of(file)?;
    if small.is_empty() {
        return Err(invalid(
            "the surface file lists no small features: run edge.propose first",
        ));
    }
    for &n in numbers {
        let Some(entry) = small.get_mut(n) else {
            return Err(invalid(format!(
                "there is no small feature {n}; the file has 0 to {}",
                small.len() - 1
            )));
        };
        entry.by_hand = relax;
        if relax {
            entry.feature.action = Action::Relax;
        }
    }
    if let Some(f) = file.features.as_mut() {
        f.small_features = serde_json::to_string(&small).map_err(|e| invalid(e.to_string()))?;
    }
    // `auto` takes the rule's action again
    if !relax {
        propose(file, None, None)?;
    }
    Ok(())
}

/// Resolve thin gaps or walls `numbers` with a cell size a person chose
/// (HEAL-09): the run does not stop at them and `kofl mesh` gives the
/// walls of each that cell size. Stays through a new proposal; `auto`
/// ([`set_small`] with `relax` false) hands it back to the rule.
pub fn set_small_size(
    file: &mut SurfaceFile,
    numbers: &[usize],
    cell_size: f64,
) -> Result<(), EngineError> {
    if !(cell_size.is_finite() && cell_size > 0.0) {
        return Err(invalid("cell_size must be a positive number"));
    }
    let mut small = small_of(file)?;
    if small.is_empty() {
        return Err(invalid(
            "the surface file lists no small features: run edge.propose first",
        ));
    }
    for &n in numbers {
        let count = small.len();
        let Some(entry) = small.get_mut(n) else {
            return Err(invalid(format!(
                "there is no small feature {n}; the file has 0 to {}",
                count - 1
            )));
        };
        if !matches!(entry.feature.kind, Kind::ThinGap | Kind::ThinWall) {
            return Err(invalid(format!(
                "small feature {n} is not a thin gap or wall: only those take a cell size"
            )));
        }
        entry.by_hand = true;
        entry.feature.action = Action::Resolve { size: cell_size };
    }
    if let Some(f) = file.features.as_mut() {
        f.small_features = serde_json::to_string(&small).map_err(|e| invalid(e.to_string()))?;
    }
    Ok(())
}

fn class_name(code: i8) -> &'static str {
    match code {
        1 => "keep",
        2 => "relax",
        _ => "unmarked",
    }
}

fn reason_text(code: i16) -> &'static str {
    [
        Reason::Border,
        Reason::PatchBorder,
        Reason::Sharp,
        Reason::KeptByHand,
        Reason::Stub,
        Reason::Shallow,
        Reason::Short,
        Reason::FacetOfCurvedFace,
        Reason::NarrowFace,
        Reason::EndsInTheOpen,
        Reason::RelaxedByHand,
    ]
    .into_iter()
    .find(|r| r.code() == code)
    .map_or("not proposed yet", Reason::text)
}

pub fn kind_name(kind: Kind) -> &'static str {
    match kind {
        Kind::ShortLine => "short line",
        Kind::LooseSharpLine => "sharp line with a loose end",
        Kind::NarrowFace => "narrow face",
        Kind::ThinGap => "thin gap",
        Kind::ThinWall => "thin wall",
    }
}

fn action_value(action: Action) -> Value {
    match action {
        Action::Relax => json!("relax"),
        Action::Resolve { size } => json!({"resolve": size}),
        Action::Stop => json!("stop"),
        Action::Cap => json!("cap"),
    }
}

/// The lines and small features of `file` as a listing (`edge.list`,
/// `feature.small`): every line with its class, who set it, the reason,
/// its length, the mean turn of the surface across it and its middle.
pub fn listing(file: &SurfaceFile) -> Result<Value, EngineError> {
    let surface = surface_of(file)?;
    let empty = FeatureLines::default();
    let stored = file.features.as_ref().unwrap_or(&empty);
    let mut count = [0usize; 3];
    let mut length = [0f64; 3];
    let mut by_hand = 0;
    let mut lines = Vec::with_capacity(stored.lines.len());
    for (n, points) in stored.lines.iter().enumerate() {
        let mut total = 0.0;
        let mut turn = 0.0;
        for pair in points.windows(2) {
            if let Some(e) = surface.edge_between(pair[0] as u32, pair[1] as u32) {
                let edge = &surface.edges[e];
                total += edge.length;
                turn += edge.length * edge.turn.to_degrees();
            }
        }
        let class = stored.class[n].clamp(0, 2) as usize;
        count[class] += 1;
        length[class] += total;
        by_hand += usize::from(stored.origin[n] == 1);
        lines.push(json!({
            "line": n,
            "class": class_name(stored.class[n]),
            "set": if stored.origin[n] == 1 { "by hand" } else { "automatic" },
            "reason": reason_text(stored.reason[n]),
            "reason_code": stored.reason[n],
            "length": total,
            "mean_turn_deg": if total > 0.0 { turn / total } else { 0.0 },
            "closed": points.first() == points.last(),
            "points": points.len(),
            "middle": file.points[points[points.len() / 2]],
        }));
    }
    let small = small_of(file)?;
    let stops = small
        .iter()
        .filter(|s| s.feature.action == Action::Stop)
        .count();
    let small: Vec<Value> = small
        .iter()
        .map(|s| {
            json!({
                "number": s.number,
                "kind": kind_name(s.feature.kind),
                "size": s.feature.size,
                "cell": s.feature.cell,
                "location": s.feature.location,
                "action": action_value(s.feature.action),
                "set": if s.by_hand { "by hand" } else { "automatic" },
            })
        })
        .collect();
    let settings = settings_of(file)?;
    Ok(json!({
        "summary": {
            "lines": stored.lines.len(),
            "keep": {"lines": count[1], "length": length[1]},
            "relax": {"lines": count[2], "length": length[2]},
            "unmarked": {"lines": count[0], "length": length[0]},
            "set_by_hand": by_hand,
            "small_features": small.len(),
            "stop_the_mesh": stops,
        },
        "settings": settings,
        "lines": lines,
        "small_features": small,
    }))
}

/// What `kofl mesh` takes from a prepared surface file: the kept lines as
/// pairs of points in space, and where a person let the mesh go over a
/// small feature. `None` when the file has no marked lines.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StoredMarks {
    pub kept: Vec<[[f64; 3]; 2]>,
    pub relaxed_small: Vec<[f64; 3]>,
    /// The kept lines of the narrow rings to resolve, with the ring's
    /// width (FE-06).
    pub rings: Vec<([[f64; 3]; 2], f64)>,
    /// The dead-end gaps to cap: place and width (FE-06, card "Cap the
    /// dead-end gaps").
    pub caps: Vec<([f64; 3], f64)>,
    pub lines: usize,
    pub kept_lines: usize,
    /// The smallest cell size the file was prepared with
    /// (`feature_settings.min_size`, HEAL-09) and its zones.
    pub min_size: Option<f64>,
    pub min_size_zones: Vec<mesh_features::SizeZone>,
    /// Thin gaps and walls a person set to resolve with a cell size:
    /// the box of the feature's walls (its place when the file names no
    /// walls), the cell size, its place and its thickness (HEAL-09).
    pub resolved: Vec<HandResolved>,
    /// Every marked line of the file by its number, kept or relaxed, for
    /// the run report (FE-10).
    pub marked: Vec<MarkedLine>,
    /// The file's small features with their numbers, for the run report.
    pub small: Vec<StoredSmall>,
}

/// A line of the file marked keep or relax, with its points.
#[derive(Clone, Debug, PartialEq)]
pub struct MarkedLine {
    pub number: usize,
    pub keep: bool,
    pub points: Vec<[f64; 3]>,
}

/// A thin gap or wall a person set to resolve with their own cell size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HandResolved {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub cell_size: f64,
    pub location: [f64; 3],
    pub size: f64,
}

pub fn stored_marks(data: &[u8]) -> Result<Option<StoredMarks>, EngineError> {
    if !crate::surface::is_surface_file(data) {
        return Ok(None);
    }
    let file = crate::surface::read_surface_file(data)?;
    let Some(f) = file.features.as_ref() else {
        return Ok(None);
    };
    if f.class.iter().all(|&c| c == 0) {
        return Ok(None);
    }
    let mut marks = StoredMarks {
        lines: f.lines.len(),
        ..Default::default()
    };
    for (number, (line, &class)) in f.lines.iter().zip(&f.class).enumerate() {
        if class == 1 || class == 2 {
            marks.marked.push(MarkedLine {
                number,
                keep: class == 1,
                points: line.iter().map(|&p| file.points[p]).collect(),
            });
        }
        if class == 1 {
            marks.kept_lines += 1;
            marks.kept.extend(
                line.windows(2)
                    .map(|w| [file.points[w[0]], file.points[w[1]]]),
            );
        }
    }
    let settings = settings_of(&file)?;
    marks.min_size = settings.min_size;
    marks.min_size_zones = settings.min_size_zones;
    let small = small_of(&file)?;
    for s in &small {
        let Action::Resolve { size } = s.feature.action else {
            continue;
        };
        if !s.by_hand || !matches!(s.feature.kind, Kind::ThinGap | Kind::ThinWall) {
            continue;
        }
        if !(size.is_finite() && size > 0.0) {
            return Err(invalid(format!(
                "small feature {}: the cell size set by hand must be a positive number",
                s.number
            )));
        }
        let (mut lo, mut hi) = (s.feature.location, s.feature.location);
        for &t in &s.feature.triangles {
            let Some(tri) = file.triangles.get(t as usize) else {
                return Err(invalid(format!(
                    "small feature {}: triangle {t} is not in the file",
                    s.number
                )));
            };
            for &v in tri {
                let p = file.points[v];
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        marks.resolved.push(HandResolved {
            lo,
            hi,
            cell_size: size,
            location: s.feature.location,
            size: s.feature.size,
        });
    }
    for s in &small {
        let Action::Resolve { size } = s.feature.action else {
            continue;
        };
        if s.feature.kind != Kind::NarrowFace {
            continue;
        }
        for &l in &s.feature.lines {
            let (Some(line), Some(1)) = (f.lines.get(l as usize), f.class.get(l as usize)) else {
                continue;
            };
            marks.rings.extend(
                line.windows(2)
                    .map(|w| ([file.points[w[0]], file.points[w[1]]], size)),
            );
        }
    }
    marks.caps = small
        .iter()
        .filter(|s| s.feature.kind == Kind::ThinGap && s.feature.action == Action::Cap)
        .map(|s| (s.feature.location, s.feature.size))
        .collect();
    marks.relaxed_small = small
        .iter()
        .filter(|s| s.by_hand && s.feature.action == Action::Relax)
        .map(|s| s.feature.location)
        .collect();
    marks.small = small;
    Ok(Some(marks))
}

/// Caps the dead-end gaps `caps` (place and width, from the file) in the
/// surface the mesher works on: the gap is closed flat at its mouth, the
/// wall around it split where the cap meets it (FE-06). `patches` holds
/// the mesher's patch of every facet; a cap facet takes the patch of the
/// wall it closes. Returns the new surface and patches and one report entry
/// per cap; a gap that cannot be capped again stops the run by name.
pub fn cap_gaps(
    surface: &mesh_geometry::ClosedSurface,
    patches: &[usize],
    caps: &[([f64; 3], f64)],
) -> Result<(mesh_geometry::ClosedSurface, Vec<usize>, Vec<Value>), EngineError> {
    use mesh_core::geometry::Vec3;
    use mesh_geometry::SurfaceTriangle;
    let points: Vec<[f64; 3]> = surface.vertices().iter().map(|p| [p.x, p.y, p.z]).collect();
    let corners: Vec<[u32; 3]> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices.map(|v| v as u32))
        .collect();
    let input = Surface::new(points, corners).map_err(|e| invalid(e.to_string()))?;
    let capping = mesh_features::cap_gaps(&input, caps, &mesh_features::CapOptions::default())
        .map_err(|e| invalid(e.to_string()))?;
    let mut report = Vec::new();
    // the wall each cap closes: the facet of the input it removes first
    let mut wall_of = Vec::with_capacity(caps.len());
    for (k, (cap, &(place, width))) in capping.caps.iter().zip(caps).enumerate() {
        let cap = cap.as_ref().map_err(|why| {
            invalid(format!(
                "the dead-end gap {} of width {width:.4} at ({:.3}, {:.3}, {:.3}) cannot be capped again ({why:?}); let it go with feature.small (relax) or prepare the file again",
                k + 1,
                place[0],
                place[1],
                place[2]
            ))
        })?;
        // the crate names it (`Cap::wall`), so a preview agrees
        if cap.wall == mesh_features::NONE {
            return Err(invalid("an empty cap"));
        }
        wall_of.push(cap.wall as usize);
        report.push(json!({
            "location": place,
            "width": width,
            "removed_area": cap.removed_area,
            "cap_area": cap.added_area,
        }));
    }
    let capped = mesh_features::apply_caps(&capping);
    let from = |i: usize| {
        let o = capped.origin[i];
        if o == mesh_features::NONE {
            wall_of[capped.cap_of[i] as usize]
        } else {
            o as usize
        }
    };
    let facets = surface.facets();
    let triangles: Vec<SurfaceTriangle> = capped
        .triangles
        .iter()
        .enumerate()
        .map(|(i, t)| SurfaceTriangle {
            vertices: t.map(|v| v as usize),
            patch: facets[from(i)].triangle.patch,
        })
        .collect();
    let new_patches: Vec<usize> = (0..triangles.len()).map(|i| patches[from(i)]).collect();
    let vertices: Vec<Vec3> = capped
        .points
        .iter()
        .map(|p| Vec3::new(p[0], p[1], p[2]))
        .collect();
    let closed = mesh_geometry::ClosedSurface::with_hollows(
        vertices,
        triangles,
        surface.patch_names().to_vec(),
    )
    .map_err(|e| invalid(format!("the capped surface is not closed: {e}")))?;
    Ok((closed, new_patches, report))
}
