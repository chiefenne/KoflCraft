//! What format 1.1 of `koflcraft.block-topology` adds (BS-37): the tie
//! of each corner, the way and the must-pass points of each edge, and
//! the name of a block. They are the recipes of the blocking editor
//! (MurmelCraft BE-31, BE-32, BE-33, BE-36): how each corner and edge was
//! put on the geometry, so a corner keeps its tie while it is dragged and
//! a changed geometry can be snapped again. Every entry is optional; a
//! file without them is written as 1.0, byte for byte as before.
//!
//! The grid does not read them: `kofl mesh` grids a 1.1 file as the same
//! file without its recipes. The routed path of an edge is its `curve`,
//! as in 1.0.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::error::invalid;
use crate::file::{SurfaceShape, TopologyFile};
use crate::{BlockError, ErrorCode};

/// What a corner is tied to on the geometry (BE-31). A corner without a
/// tie is free: it stays where it was put. `surface` names an STL or
/// STEP surface of the file.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "on", rename_all = "snake_case", deny_unknown_fields)]
pub enum Tie {
    /// A point of the surface that the corner does not leave.
    Fixed { surface: String, at: FixedPoint },
    /// A line of the surface, numbered as `block.check` lists them under
    /// `surface_edges` (STL crease numbers, STEP edge numbers): the corner
    /// slides along it.
    Line { surface: String, line: usize },
    /// The surface itself: the corner slides on it.
    Wall { surface: String },
}

/// The kind of point a fixed corner sits on.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum FixedPoint {
    /// Where kept lines end or meet.
    LineCorner,
    /// A corner of the STL's triangles.
    TriangleCorner,
}

/// How an edge finds its way on the geometry (BE-32, card 8): the recipe
/// kept with the edge. The path it found is the edge's `curve`.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Way {
    /// The default rule decides: along a kept line where both ends lie on
    /// it, else the shortest path on the wall, else straight; straight
    /// also where the path on the wall would cross a sharp line.
    Rule,
    /// Along line `line` of `surface` (numbered as for [`Tie::Line`]).
    /// On a closed line `forward` false takes the other way round: from
    /// the edge's first vertex against the line's own direction.
    Line {
        surface: String,
        line: usize,
        #[serde(default = "yes", skip_serializing_if = "is_yes")]
        forward: bool,
    },
    /// The shortest path on the surface (through the must-pass points).
    Shortest { surface: String },
    /// The cut of the surface with the plane through the edge's two ends
    /// that has this normal.
    PlaneCut { surface: String, normal: [f64; 3] },
    /// The straight edge, each point moved to the nearest point of the
    /// surface.
    Nearest { surface: String },
    /// Straight in space (through the must-pass points).
    Straight,
    /// Free in space, bent as the four edges `of` bend on average,
    /// measured over their chords: the inner edge of an O-grid, which
    /// neither copies the wall edge it came from nor stays straight in a
    /// bend.
    MeanBend { of: [[usize; 2]; 4] },
}

fn yes() -> bool {
    true
}

fn is_yes(b: &bool) -> bool {
    *b
}

impl Tie {
    /// The surface the tie names.
    pub fn surface(&self) -> &str {
        match self {
            Self::Fixed { surface, .. } | Self::Line { surface, .. } | Self::Wall { surface } => {
                surface
            }
        }
    }

    /// The word of the tie's kind, as in the file.
    pub fn word(&self) -> &'static str {
        match self {
            Self::Fixed { .. } => "fixed",
            Self::Line { .. } => "line",
            Self::Wall { .. } => "wall",
        }
    }
}

impl Way {
    /// The surface the way runs on, if it names one.
    pub fn surface(&self) -> Option<&str> {
        match self {
            Self::Line { surface, .. }
            | Self::Shortest { surface }
            | Self::PlaneCut { surface, .. }
            | Self::Nearest { surface } => Some(surface),
            Self::Rule | Self::Straight | Self::MeanBend { .. } => None,
        }
    }

    /// Whether must-pass points have a meaning on this way.
    pub fn takes_must_pass(&self) -> bool {
        !matches!(self, Self::Line { .. } | Self::MeanBend { .. })
    }

    /// The word of the way's kind, as in the file.
    pub fn word(&self) -> &'static str {
        match self {
            Self::Rule => "rule",
            Self::Line { .. } => "line",
            Self::Shortest { .. } => "shortest",
            Self::PlaneCut { .. } => "plane_cut",
            Self::Nearest { .. } => "nearest",
            Self::Straight => "straight",
            Self::MeanBend { .. } => "mean_bend",
        }
    }

    /// The same way read from the edge's other end.
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line {
                surface,
                line,
                forward,
            } => Self::Line {
                surface: surface.clone(),
                line: *line,
                forward: !forward,
            },
            other => other.clone(),
        }
    }
}

/// The version a file needs: 1.1 when it holds a recipe, else 1.0.
pub(crate) fn needed_version(file: &TopologyFile) -> &'static str {
    if has_recipes(file) { "1.1" } else { "1.0" }
}

/// Whether the file holds an entry of format 1.1.
pub fn has_recipes(file: &TopologyFile) -> bool {
    !file.ties.is_empty()
        || file
            .edges
            .iter()
            .any(|e| e.way.is_some() || !e.must_pass.is_empty())
        || file.blocks.iter().any(|b| b.name.is_some())
}

/// The surfaces that a tie or a way names: they stay in the file without
/// faces, so a corner can be tied before its block has a wall face.
pub(crate) fn named_surfaces(file: &TopologyFile) -> BTreeSet<String> {
    file.ties
        .values()
        .map(|t| t.surface().to_string())
        .chain(
            file.edges
                .iter()
                .filter_map(|e| e.way.as_ref().and_then(Way::surface).map(str::to_string)),
        )
        .collect()
}

/// The recipes of a file are whole: every index names something that
/// exists, every surface an STL or STEP surface of the file, every block
/// name is its own.
pub(crate) fn check(file: &TopologyFile) -> Result<(), BlockError> {
    if file.format_version == "1.0" && has_recipes(file) {
        return Err(BlockError::new(
            ErrorCode::UnsupportedSchema,
            "ties, edge ways, must-pass points and block names are entries of format 1.1; the file says 1.0",
        ));
    }
    let n = file.vertices.len();
    let surface = |name: &str, what: &str| -> Result<&SurfaceShape, BlockError> {
        file.surfaces
            .iter()
            .find(|s| s.name == name)
            .map(|s| &s.shape)
            .filter(|sh| sh.is_mesh())
            .ok_or_else(|| {
                let known: Vec<&str> = file
                    .surfaces
                    .iter()
                    .filter(|s| s.shape.is_mesh())
                    .map(|s| s.name.as_str())
                    .collect();
                invalid(format!(
                    "{what} names surface `{name}`, which is not an STL or STEP surface of the file (those are: {})",
                    if known.is_empty() { "none".to_string() } else { known.join(", ") }
                ))
            })
    };
    for (&v, tie) in &file.ties {
        if v >= n {
            return Err(invalid(format!(
                "the tie of vertex {v}: the file has {n} vertices"
            )));
        }
        let shape = surface(tie.surface(), &format!("the tie of vertex {v}"))?;
        if matches!(
            tie,
            Tie::Fixed {
                at: FixedPoint::TriangleCorner,
                ..
            }
        ) && matches!(shape, SurfaceShape::Step { .. })
        {
            return Err(invalid(format!(
                "the tie of vertex {v}: a STEP surface has no triangle corners; tie it to a line or the wall"
            )));
        }
    }
    for e in &file.edges {
        let [a, b] = e.vertices;
        let what = format!("edge {a}–{b}");
        if let Some(way) = &e.way {
            if let Some(name) = way.surface() {
                surface(name, &format!("the way of {what}"))?;
            }
            match way {
                Way::PlaneCut { normal, .. } => {
                    let length = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
                    if !normal.iter().all(|x| x.is_finite()) || length <= 0.0 {
                        return Err(invalid(format!(
                            "the plane cut of {what} needs a finite normal that is not zero"
                        )));
                    }
                }
                Way::MeanBend { of } => {
                    let mut seen = BTreeSet::new();
                    for [p, q] in of {
                        if *p >= n || *q >= n || p == q {
                            return Err(invalid(format!(
                                "the mean bend of {what} follows edge {p}–{q}, which is not an edge between two vertices of the file"
                            )));
                        }
                        let k = (*p.min(q), *p.max(q));
                        if k == (a.min(b), a.max(b)) || !seen.insert(k) {
                            return Err(invalid(format!(
                                "the mean bend of {what} needs four other edges, each once"
                            )));
                        }
                    }
                }
                _ => {}
            }
        }
        if !e.must_pass.is_empty() {
            match &e.way {
                None => {
                    return Err(invalid(format!(
                        "{what} has must-pass points but no way that passes through them"
                    )));
                }
                Some(w) if !w.takes_must_pass() => {
                    return Err(invalid(format!(
                        "{what}: a way of kind {} takes no must-pass points",
                        w.word()
                    )));
                }
                _ => {}
            }
            if e.must_pass.iter().flatten().any(|x| !x.is_finite()) {
                return Err(invalid(format!(
                    "a must-pass point of {what} is not finite"
                )));
            }
        }
    }
    let mut names = BTreeMap::new();
    for (i, b) in file.blocks.iter().enumerate() {
        let Some(name) = &b.name else {
            continue;
        };
        if name.trim().is_empty() {
            return Err(invalid(format!("block {i} has an empty name")));
        }
        if let Some(j) = names.insert(name.as_str(), i) {
            return Err(invalid(format!(
                "blocks {j} and {i} are both named `{name}`; a block name is its own"
            )));
        }
    }
    Ok(())
}

/// After vertex `v` is removed: its tie goes, higher indices move down.
pub(crate) fn vertex_removed(file: &mut TopologyFile, v: usize) {
    let shift = |i: usize| if i > v { i - 1 } else { i };
    file.ties = std::mem::take(&mut file.ties)
        .into_iter()
        .filter(|(i, _)| *i != v)
        .map(|(i, t)| (shift(i), t))
        .collect();
    for e in &mut file.edges {
        if let Some(Way::MeanBend { of }) = &mut e.way {
            for pair in of.iter_mut() {
                *pair = pair.map(shift);
            }
        }
    }
}

/// Whether a recipe other than the vertex's own tie refers to vertex `v`.
pub(crate) fn uses_vertex(file: &TopologyFile, v: usize) -> bool {
    file.edges.iter().any(
        |e| matches!(&e.way, Some(Way::MeanBend { of }) if of.iter().flatten().any(|&x| x == v)),
    )
}

/// After surface `name` is removed: the ties and ways that name it go.
/// Returns the vertices that lost their tie and the edges their way.
pub(crate) fn surface_removed(
    file: &mut TopologyFile,
    name: &str,
) -> (Vec<usize>, Vec<[usize; 2]>) {
    let untied: Vec<usize> = file
        .ties
        .iter()
        .filter(|(_, t)| t.surface() == name)
        .map(|(v, _)| *v)
        .collect();
    file.ties.retain(|_, t| t.surface() != name);
    let mut unrouted = Vec::new();
    for e in &mut file.edges {
        if e.way.as_ref().and_then(Way::surface) == Some(name) {
            e.way = None;
            e.must_pass.clear();
            unrouted.push(e.vertices);
        }
    }
    (untied, unrouted)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::edit::{Edit, apply, set_surface};
    use crate::file::{EdgeChoices, SurfaceFile};
    use crate::{TemplateConfig, Vec3, check as check_file, template};

    /// A pipe O-grid (5 blocks) with an STL surface `stl` of two
    /// triangles that no block face is on yet, the case of an editor that
    /// ties corners before the wall faces exist.
    fn pipe() -> TopologyFile {
        let mut f = template(&TemplateConfig::PipeOgrid {
            radius: 1.0,
            length: 2.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 3,
            axial_cells: 2,
            wall_spacing: None,
        })
        .unwrap();
        f.surfaces.push(SurfaceFile {
            name: "stl".into(),
            shape: SurfaceShape::Stl {
                file: "pipe.stl".into(),
                patch_map: None,
                patches: Vec::new(),
            },
            faces: Vec::new(),
            edges: EdgeChoices::default(),
        });
        let square = [
            [-1.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
        ];
        f.meshes.push((
            "stl".into(),
            square.iter().map(|p| Vec3::new(p[0], p[1], p[2])).collect(),
            vec![[0, 1, 2], [0, 2, 3]],
        ));
        f
    }

    /// The edge of block `b` along `axis` from its corner 0.
    fn edge_of(f: &TopologyFile, b: usize, axis: usize) -> [usize; 2] {
        let v = f.blocks[b].vertices;
        // corner slots: 1 is along i, 3 along j, 4 along k (corner_slot)
        let to = [1, 3, 4][axis];
        [v[0], v[to]]
    }

    fn line(surface: &str, line: usize) -> Tie {
        Tie::Line {
            surface: surface.into(),
            line,
        }
    }

    fn edited(f: &TopologyFile, e: Edit) -> TopologyFile {
        apply(f, &e).unwrap_or_else(|err| panic!("{e:?}: {err}")).0
    }

    /// Invariant: a file without recipes is written as 1.0, as the same
    /// bytes as before 1.1 existed, and reads back equal; 1.1 entries in a
    /// file that says 1.0 are refused. Breaks if 1.1 is written always
    /// (older kofl and MurmelCraft builds could no longer read plain
    /// files) or if the version check is dropped; the file tests compare
    /// files, not versions.
    #[test]
    fn a_file_without_recipes_stays_1_0() {
        let f = pipe();
        let text = f.to_text().unwrap();
        assert!(text.contains("\"format_version\": \"1.0\""));
        let mut old = f.clone();
        old.format_version = "1.0".into();
        assert_eq!(text, serde_json::to_string_pretty(&old).unwrap() + "\n");
        assert!(!text.contains("ties") && !text.contains("way") && !text.contains("name\": null"));
        let mut back: TopologyFile = serde_json::from_str(&text).unwrap();
        back.meshes = f.meshes.clone();
        check_file(&back).unwrap();
        let mut tied = back.clone();
        tied.ties.insert(0, line("stl", 3));
        let e = tied.topology().unwrap_err();
        assert_eq!(e.code, ErrorCode::UnsupportedSchema, "{e}");
        tied.format_version = "1.1".into();
        check_file(&tied).unwrap();
        tied.format_version = "1.2".into();
        assert_eq!(
            tied.topology().unwrap_err().code,
            ErrorCode::UnsupportedSchema
        );
    }

    /// Invariant: every kind of tie and way, must-pass points and block
    /// names are written as 1.1 and read back as they were. Breaks if a
    /// serde attribute is lost (an entry dropped or written as null) or a
    /// kind is misspelt against the documented file.
    #[test]
    fn every_recipe_round_trips_in_1_1() {
        let mut f = pipe();
        let e = edge_of(&f, 1, 2);
        let wall = edge_of(&f, 2, 2);
        let core = edge_of(&f, 0, 2);
        f.ties.insert(e[0], line("stl", 4));
        f.ties.insert(
            e[1],
            Tie::Fixed {
                surface: "stl".into(),
                at: FixedPoint::LineCorner,
            },
        );
        f.ties.insert(
            wall[0],
            Tie::Fixed {
                surface: "stl".into(),
                at: FixedPoint::TriangleCorner,
            },
        );
        f.ties.insert(
            wall[1],
            Tie::Wall {
                surface: "stl".into(),
            },
        );
        // set by hand, not by an edit: the version is the caller's to settle
        f.settle_version();
        let ways = [
            Way::Rule,
            Way::Line {
                surface: "stl".into(),
                line: 4,
                forward: false,
            },
            Way::Shortest {
                surface: "stl".into(),
            },
            Way::PlaneCut {
                surface: "stl".into(),
                normal: [0.0, 1.0, 0.0],
            },
            Way::Nearest {
                surface: "stl".into(),
            },
            Way::Straight,
        ];
        for (k, way) in ways.into_iter().enumerate() {
            let edge = edge_of(&f, k % 5, k / 5);
            let points = if way.takes_must_pass() {
                vec![[0.1, 0.2, 0.3]]
            } else {
                Vec::new()
            };
            f = edited(
                &f,
                Edit::SetEdgeWay {
                    edge,
                    way: Some(way),
                    must_pass: points,
                },
            );
        }
        // four other axial edges (in an O-grid: the wall edges round the core)
        let mut axial: Vec<[usize; 2]> = Vec::new();
        for b in &f.blocks {
            for (p, q) in [(0, 4), (1, 5), (2, 6), (3, 7)] {
                let k = [b.vertices[p], b.vertices[q]];
                let same = |x: &[usize; 2]| x == &k || x == &[k[1], k[0]];
                if !same(&core) && !axial.iter().any(same) {
                    axial.push(k);
                }
            }
        }
        let others = [axial[0], axial[1], axial[2], axial[3]];
        f = edited(
            &f,
            Edit::SetEdgeWay {
                edge: core,
                way: Some(Way::MeanBend { of: others }),
                must_pass: Vec::new(),
            },
        );
        f = edited(
            &f,
            Edit::SetBlockName {
                block: 0,
                name: Some("core".into()),
            },
        );
        let text = f.to_text().unwrap();
        for word in [
            "\"format_version\": \"1.1\"",
            "\"on\": \"line\"",
            "\"at\": \"line_corner\"",
            "\"at\": \"triangle_corner\"",
            "\"on\": \"wall\"",
            "\"kind\": \"rule\"",
            "\"forward\": false",
            "\"kind\": \"plane_cut\"",
            "\"kind\": \"mean_bend\"",
            "\"must_pass\"",
            "\"name\": \"core\"",
        ] {
            assert!(text.contains(word), "{word} missing in\n{text}");
        }
        let mut back: TopologyFile = serde_json::from_str(&text).unwrap();
        back.meshes = f.meshes.clone();
        assert_eq!(back, f);
        check_file(&back).unwrap();
    }

    /// Invariant: a recipe that names nothing, or a kind where it has no
    /// meaning, is refused with the entry named. Breaks if a check is
    /// dropped; the editor would then save a file that a later Snap all
    /// again cannot read.
    #[test]
    fn broken_recipes_are_refused() {
        let mut ok = pipe();
        ok.format_version = "1.1".into();
        let e = edge_of(&ok, 1, 2);
        let refused = |f: &TopologyFile, words: &str| {
            let err = f.topology().unwrap_err();
            assert!(err.message.contains(words), "{words}: {err}");
        };
        let mut f = ok.clone();
        f.ties.insert(999, line("stl", 0));
        refused(&f, "the file has");
        let mut f = ok.clone();
        f.ties.insert(0, line("nowhere", 0));
        refused(&f, "not an STL or STEP surface");
        let analytic = ok
            .surfaces
            .iter()
            .find(|s| !s.shape.is_mesh())
            .unwrap()
            .name
            .clone();
        let mut f = ok.clone();
        f.ties.insert(0, Tie::Wall { surface: analytic });
        refused(&f, "not an STL or STEP surface");
        let mut f = ok.clone();
        f.surfaces.last_mut().unwrap().shape = SurfaceShape::Step {
            file: "pipe.step".into(),
            bodies: Vec::new(),
            faces: Vec::new(),
        };
        f.ties.insert(
            0,
            Tie::Fixed {
                surface: "stl".into(),
                at: FixedPoint::TriangleCorner,
            },
        );
        refused(&f, "no triangle corners");
        let with = |way: Option<Way>, must_pass: Vec<[f64; 3]>| {
            let mut f = ok.clone();
            let mut entry = crate::EdgeFile::line(e);
            entry.way = way;
            entry.must_pass = must_pass;
            f.edges.push(entry);
            f
        };
        refused(&with(None, vec![[0.0; 3]]), "no way that passes");
        let follow = Way::Line {
            surface: "stl".into(),
            line: 1,
            forward: true,
        };
        refused(
            &with(Some(follow), vec![[0.0; 3]]),
            "takes no must-pass points",
        );
        refused(
            &with(Some(Way::Straight), vec![[f64::NAN, 0.0, 0.0]]),
            "not finite",
        );
        let cut = Way::PlaneCut {
            surface: "stl".into(),
            normal: [0.0; 3],
        };
        refused(&with(Some(cut), Vec::new()), "normal");
        let bend = |of| with(Some(Way::MeanBend { of }), Vec::new());
        refused(&bend([e, [0, 1], [1, 2], [2, 3]]), "four other edges");
        refused(&bend([[0, 1], [0, 1], [1, 2], [2, 3]]), "four other edges");
        refused(
            &bend([[0, 0], [0, 1], [1, 2], [2, 3]]),
            "not an edge between",
        );
        let mut f = ok.clone();
        f.blocks[0].name = Some("a".into());
        f.blocks[3].name = Some("a".into());
        refused(&f, "both named");
        f.blocks[3].name = Some(" ".into());
        refused(&f, "empty name");
    }

    /// Invariant: the edits set and clear ties, ways and names; a way
    /// given from the edge's other end is stored in the file's direction
    /// (a line's way round and the must-pass order turn with it); the last
    /// recipe cleared writes the file as 1.0 again. Breaks if `SetEdgeWay`
    /// ignores the direction (the path would run the wrong way round a
    /// closed line) or the version is not settled after an edit.
    #[test]
    fn edits_set_ties_ways_and_names() {
        let f = pipe();
        let e = edge_of(&f, 1, 2);
        let tied = edited(
            &f,
            Edit::SetTie {
                vertex: e[0],
                tie: Some(line("stl", 2)),
            },
        );
        assert_eq!(tied.format_version, "1.1");
        let way = Way::Line {
            surface: "stl".into(),
            line: 2,
            forward: true,
        };
        let routed = edited(
            &tied,
            Edit::SetEdgeWay {
                edge: [e[1], e[0]],
                way: Some(Way::Shortest {
                    surface: "stl".into(),
                }),
                must_pass: vec![[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
            },
        );
        let entry = routed.edges.iter().find(|x| x.way.is_some()).unwrap();
        let first = if entry.vertices == e {
            [2.0, 0.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        assert_eq!(entry.must_pass[0], first);
        let back = edited(
            &routed,
            Edit::SetEdgeWay {
                edge: [e[1], e[0]],
                way: Some(way.clone()),
                must_pass: Vec::new(),
            },
        );
        let entry = back.edges.iter().find(|x| x.way.is_some()).unwrap();
        let stored = if entry.vertices == e {
            way.reversed()
        } else {
            way.clone()
        };
        assert_eq!(entry.way.as_ref(), Some(&stored));
        assert!(entry.must_pass.is_empty());
        let named = edited(
            &back,
            Edit::SetBlockName {
                block: 2,
                name: Some("ring east".into()),
            },
        );
        let clash = apply(
            &named,
            &Edit::SetBlockName {
                block: 3,
                name: Some("ring east".into()),
            },
        );
        assert!(clash.is_err());
        assert!(
            apply(
                &named,
                &Edit::SetTie {
                    vertex: 999,
                    tie: None
                }
            )
            .is_err()
        );
        assert!(
            apply(
                &named,
                &Edit::SetEdgeWay {
                    edge: [e[0], e[0]],
                    way: Some(Way::Straight),
                    must_pass: Vec::new()
                }
            )
            .is_err()
        );
        assert!(
            apply(
                &named,
                &Edit::SetEdgeWay {
                    edge: e,
                    way: None,
                    must_pass: vec![[0.0; 3]]
                }
            )
            .is_err()
        );
        let mut plain = named;
        for edit in [
            Edit::SetTie {
                vertex: e[0],
                tie: None,
            },
            Edit::SetEdgeWay {
                edge: e,
                way: None,
                must_pass: Vec::new(),
            },
            Edit::SetBlockName {
                block: 2,
                name: None,
            },
        ] {
            plain = edited(&plain, edit);
        }
        assert_eq!(plain.format_version, "1.0");
        assert!(!has_recipes(&plain));
    }

    /// Invariant: a removed vertex takes its tie with it and the ties of
    /// higher vertices move down with their vertices; a vertex that a
    /// mean bend follows is not removed. Breaks if `RemoveVertex` stops
    /// renumbering the ties (they would land on the wrong corners).
    #[test]
    fn ties_follow_a_removed_vertex() {
        let f = pipe();
        let n = f.vertices.len();
        let mut g = edited(
            &f,
            Edit::AddVertex {
                point: [0.0, 0.0, 5.0],
            },
        );
        g = edited(
            &g,
            Edit::AddVertex {
                point: [0.0, 0.0, 6.0],
            },
        );
        g = edited(
            &g,
            Edit::SetTie {
                vertex: n,
                tie: Some(line("stl", 1)),
            },
        );
        g = edited(
            &g,
            Edit::SetTie {
                vertex: n + 1,
                tie: Some(line("stl", 7)),
            },
        );
        let h = edited(&g, Edit::RemoveVertex { vertex: n });
        assert_eq!(h.ties.len(), 1);
        assert_eq!(h.ties.get(&n), Some(&line("stl", 7)));
        let mut bent = g.clone();
        let mut entry = crate::EdgeFile::line(edge_of(&g, 0, 2));
        entry.way = Some(Way::MeanBend {
            of: [
                edge_of(&g, 1, 2),
                edge_of(&g, 2, 2),
                edge_of(&g, 3, 2),
                [n, n + 1],
            ],
        });
        bent.edges.push(entry);
        let err = apply(&bent, &Edit::RemoveVertex { vertex: n }).unwrap_err();
        assert!(err.message.contains("edge way"), "{err}");
    }

    /// Invariant: a split keeps the recipes. Both halves of a split edge
    /// keep its way, each must-pass point goes to the half it lies by, the
    /// new corner is tied to the line both ends are on, and the block's
    /// name stays with the half that keeps its index. Breaks if the split
    /// rebuilds its edges without the way (the editor would lose the
    /// recipe of every edge in the chain), ties the new corner to nothing,
    /// or copies the name to both halves (the check refuses the file).
    #[test]
    fn a_split_keeps_the_recipes() {
        let f = pipe();
        let e = edge_of(&f, 1, 2);
        let (a, b) = (f.vertices[e[0]], f.vertices[e[1]]);
        let near = |t: f64| [0, 1, 2].map(|i| a[i] + t * (b[i] - a[i]));
        let mut g = edited(
            &f,
            Edit::SetTie {
                vertex: e[0],
                tie: Some(line("stl", 5)),
            },
        );
        g = edited(
            &g,
            Edit::SetTie {
                vertex: e[1],
                tie: Some(Tie::Fixed {
                    surface: "stl".into(),
                    at: FixedPoint::LineCorner,
                }),
            },
        );
        g = edited(
            &g,
            Edit::SetEdgeWay {
                edge: e,
                way: Some(Way::Shortest {
                    surface: "stl".into(),
                }),
                must_pass: vec![near(0.2), near(0.9)],
            },
        );
        g = edited(
            &g,
            Edit::SetBlockName {
                block: 1,
                name: Some("ring".into()),
            },
        );
        let blocks = g.blocks.len();
        let (h, change) = apply(
            &g,
            &Edit::SplitBlock {
                block: 1,
                axis: 2,
                at: 1,
            },
        )
        .unwrap();
        let m = *change
            .added_vertices
            .iter()
            .find(|&&m| {
                h.edges
                    .iter()
                    .any(|x| x.way.is_some() && x.vertices.contains(&m))
            })
            .unwrap();
        assert_eq!(h.ties.get(&m), Some(&line("stl", 5)));
        let halves: Vec<_> = h
            .edges
            .iter()
            .filter(|x| x.vertices.contains(&m) && x.way.is_some())
            .collect();
        assert_eq!(halves.len(), 2);
        for half in &halves {
            assert_eq!(
                half.way,
                Some(Way::Shortest {
                    surface: "stl".into()
                })
            );
            assert_eq!(half.must_pass.len(), 1, "{half:?}");
            let end = if half.vertices.contains(&e[0]) {
                0.2
            } else {
                0.9
            };
            assert_eq!(half.must_pass[0], near(end));
        }
        assert_eq!(h.blocks[1].name.as_deref(), Some("ring"));
        assert!(h.blocks[blocks..].iter().all(|b| b.name.is_none()));
        check_file(&h).unwrap();
    }

    /// Invariant: a surface that ties name stays without faces through
    /// block edits, and removing it takes its ties and ways along. Breaks
    /// if `drop_empty` removes it (every later check refuses the ties) or
    /// the removal leaves ties to a surface that is gone.
    #[test]
    fn a_tied_surface_stays_until_it_is_removed() {
        let f = pipe();
        let e = edge_of(&f, 1, 2);
        let mut g = edited(
            &f,
            Edit::SetTie {
                vertex: e[0],
                tie: Some(line("stl", 5)),
            },
        );
        g = edited(
            &g,
            Edit::SetEdgeWay {
                edge: e,
                way: Some(Way::Nearest {
                    surface: "stl".into(),
                }),
                must_pass: Vec::new(),
            },
        );
        let h = edited(
            &g,
            Edit::SplitBlock {
                block: 0,
                axis: 0,
                at: 2,
            },
        );
        assert!(
            h.surfaces
                .iter()
                .any(|s| s.name == "stl" && s.faces.is_empty())
        );
        let (gone, change) = set_surface(&h, "stl", None, None, None).unwrap();
        assert!(gone.ties.is_empty());
        assert!(gone.edges.iter().all(|x| x.way.is_none()));
        assert_eq!(change.vertices, vec![e[0]]);
        assert_eq!(gone.format_version, "1.0");
        check_file(&gone).unwrap();
    }
}
