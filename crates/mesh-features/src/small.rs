//! Step 3: what is too small for the mesh, each with an action (FE-05,
//! FE-06; the maintainer's default of 2026-12-10).
//!
//! - a **short line**: sharp, but shorter than the cells there: relaxed;
//! - a **sharp line with a loose end**: sharp and long, but an end stops
//!   in the open: relaxed, and listed for a person to look at
//!   (maintainer's card of 2026-12-10);
//! - a **narrow face** between lines, narrower than one cell: relaxed;
//! - a **thin gap** narrower than one local cell that ends blind (a
//!   clearance groove): capped at its mouth ([`crate::cap_gaps`]);
//! - a **thin gap** (fluid between two walls that face each other) and a
//!   **thin wall** (solid between them), narrower than `gap_cells` local
//!   cells: resolved with `gap_cells` cells across when that size is not
//!   below `min_size`; a thinner one stops the mesh run.
//!
//! Gaps and walls are measured with one ray per triangle from its
//! centroid along its normal (inward for a gap, outward for a wall) to
//! the first triangle that faces it within `facing_deg`.

use crate::bvh::Bvh;
use crate::propose::{Proposal, Reason};
use crate::surface::{CellSize, NONE, Point, Surface, add, dot, scale};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    ShortLine,
    /// A sharp, long line that was relaxed because an end stops in the
    /// open: listed so a person looks at it and keeps it by hand if it
    /// matters.
    LooseSharpLine,
    NarrowFace,
    ThinGap,
    ThinWall,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "action")]
pub enum Action {
    /// The mesh goes over it.
    Relax,
    /// The mesh gets this cell size there.
    Resolve {
        /// Stored as `cell_size`: beside a feature's own `size`.
        #[serde(rename = "cell_size")]
        size: f64,
    },
    /// Too small to resolve with the smallest cell: the run stops and
    /// names it until a person decides.
    Stop,
    /// A dead-end thin gap narrower than one cell: closed at its mouth by
    /// a new wall ([`crate::cap_gaps`]; card "Cap the dead-end gaps").
    Cap,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SmallFeature {
    pub kind: Kind,
    /// Its length (short line), width (narrow face) or thickness.
    pub size: f64,
    /// The local cell size it was compared with.
    pub cell: f64,
    /// Where it is (its thinnest place for a gap or wall).
    pub location: Point,
    /// Its area on the surface (0 for a line).
    pub area: f64,
    /// The lines of the proposal it concerns.
    pub lines: Vec<u32>,
    /// Its triangles: the walls of a thin gap or wall, the face of a
    /// narrow face; empty for a line.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub triangles: Vec<u32>,
    #[serde(flatten)]
    pub action: Action,
}

/// Where a zone lies.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "shape")]
pub enum ZoneShape {
    Ball { centre: Point, radius: f64 },
    Box { lo: Point, hi: Point },
}

impl ZoneShape {
    pub fn contains(&self, p: Point) -> bool {
        match self {
            Self::Ball { centre, radius } => {
                let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
                d[0] * d[0] + d[1] * d[1] + d[2] * d[2] <= radius * radius
            }
            Self::Box { lo, hi } => (0..3).all(|k| p[k] >= lo[k] && p[k] <= hi[k]),
        }
    }
}

/// A zone with its own smallest cell size ("allow smaller cells" here
/// only): it may only lower the smallest size, not raise it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct SizeZone {
    #[serde(flatten)]
    pub shape: ZoneShape,
    pub min_size: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SmallOptions {
    /// Cells across a gap or wall; one thinner than this many local
    /// cells is a small feature.
    pub gap_cells: f64,
    /// The smallest cell size the mesh may use.
    pub min_size: f64,
    /// Zones where the smallest cell size is smaller (HEAL-07).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub min_size_zones: Vec<SizeZone>,
    /// Two walls face each other when their normals are within this
    /// angle (degrees) of opposite.
    pub facing_deg: f64,
    /// Measure thin walls (solid side) too.
    pub walls: bool,
    /// Cap a thin gap narrower than one local cell when it ends blind.
    pub cap_dead_ends: bool,
}

impl SmallOptions {
    /// The smallest cell size at a point: the smallest of `min_size` and
    /// of every zone that holds the point.
    pub fn min_size_at(&self, p: Point) -> f64 {
        self.min_size_zones
            .iter()
            .filter(|z| z.shape.contains(p))
            .map(|z| z.min_size)
            .fold(self.min_size, f64::min)
    }
}

impl Default for SmallOptions {
    fn default() -> Self {
        Self {
            gap_cells: 3.0,
            min_size: 0.0,
            min_size_zones: Vec::new(),
            facing_deg: 30.0,
            walls: true,
            cap_dead_ends: true,
        }
    }
}

/// Lists the small features. `size` is the cell size the mesh will have
/// at a point of the surface. The surface must be closed with outward
/// normals for gaps and walls to be told apart; an inward-wound surface
/// is taken the other way round by its volume.
pub fn small_features(
    surface: &Surface,
    proposal: &Proposal,
    size: CellSize<'_>,
    options: &SmallOptions,
) -> Vec<SmallFeature> {
    let mut out = Vec::new();
    for (i, line) in proposal.lines.iter().enumerate() {
        if matches!(proposal.marks[i].reason, Reason::Short | Reason::Stub)
            && line.turn_mean >= proposal.options.keep_deg
        {
            let middle = line.points[line.points.len() / 2];
            out.push(SmallFeature {
                kind: Kind::ShortLine,
                size: line.length,
                cell: proposal.cell[i],
                location: surface.points[middle as usize],
                area: 0.0,
                lines: vec![i as u32],
                triangles: Vec::new(),
                action: Action::Relax,
            });
        }
    }
    for (i, line) in proposal.lines.iter().enumerate() {
        if proposal.marks[i].reason == Reason::EndsInTheOpen {
            let middle = line.points[line.points.len() / 2];
            out.push(SmallFeature {
                kind: Kind::LooseSharpLine,
                size: line.length,
                cell: proposal.cell[i],
                location: surface.points[middle as usize],
                area: 0.0,
                lines: vec![i as u32],
                triangles: Vec::new(),
                action: Action::Relax,
            });
        }
    }
    for face in &proposal.narrow_faces {
        out.push(SmallFeature {
            kind: Kind::NarrowFace,
            size: face.width,
            cell: face.cell,
            location: face.location,
            area: face.area,
            lines: face.lines.clone(),
            triangles: face.face.clone(),
            action: match face.resolve {
                Some(size) => Action::Resolve { size },
                None => Action::Relax,
            },
        });
    }

    let bvh = Bvh::new(surface);
    let outward = if surface.signed_volume() < 0.0 {
        -1.0
    } else {
        1.0
    };
    let cos_facing = -options.facing_deg.to_radians().cos();
    let n = surface.triangles.len();
    let passes: &[(Kind, f64)] = if options.walls {
        &[(Kind::ThinGap, -1.0), (Kind::ThinWall, 1.0)]
    } else {
        &[(Kind::ThinGap, -1.0)]
    };
    for &(kind, side) in passes {
        let mut thickness = vec![f64::INFINITY; n];
        let mut cell = vec![0.0; n];
        let mut across = vec![0u32; n];
        for t in 0..n {
            if surface.areas[t] <= 0.0 {
                continue;
            }
            let c = surface.centroid(t);
            let h = size.at_triangle(surface.triangles[t]);
            let direction = scale(surface.normals[t], side * outward);
            let reach = options.gap_cells * h;
            if let Some((d, hit)) = bvh.nearest(surface, c, direction, reach, t as u32)
                && dot(surface.normals[t], surface.normals[hit as usize]) <= cos_facing
            {
                thickness[t] = d;
                across[t] = hit;
                cell[t] = h;
            }
        }
        // one feature per patch of thin triangles that touch (at a
        // point is enough) or that face each other across the gap
        let mut parent: Vec<u32> = (0..n as u32).collect();
        fn find(parent: &mut [u32], mut x: u32) -> u32 {
            while parent[x as usize] != x {
                parent[x as usize] = parent[parent[x as usize] as usize];
                x = parent[x as usize];
            }
            x
        }
        let join = |parent: &mut [u32], a: u32, b: u32| {
            let (a, b) = (find(parent, a), find(parent, b));
            if a != b {
                parent[a.max(b) as usize] = a.min(b);
            }
        };
        let mut owner = vec![NONE; surface.points.len()];
        for t in 0..n {
            if !thickness[t].is_finite() {
                continue;
            }
            for p in surface.triangles[t] {
                if owner[p as usize] == NONE {
                    owner[p as usize] = t as u32;
                } else {
                    join(&mut parent, owner[p as usize], t as u32);
                }
            }
            if thickness[across[t] as usize].is_finite() {
                join(&mut parent, across[t], t as u32);
            }
        }
        let mut thinnest_of = vec![NONE; n];
        let mut area_of = vec![0.0; n];
        let mut members: Vec<Vec<u32>> = vec![Vec::new(); n];
        for t in 0..n {
            if !thickness[t].is_finite() {
                continue;
            }
            let root = find(&mut parent, t as u32) as usize;
            area_of[root] += surface.areas[t];
            members[root].push(t as u32);
            let best = thinnest_of[root];
            if best == NONE || thickness[t] < thickness[best as usize] {
                thinnest_of[root] = t as u32;
            }
        }
        for root in 0..n {
            if thinnest_of[root] == NONE {
                continue;
            }
            let (thinnest, area) = (thinnest_of[root] as usize, area_of[root]);
            let d = thickness[thinnest];
            let resolved = d / options.gap_cells;
            // the place in the middle of the gap or wall
            let location = add(
                surface.centroid(thinnest),
                scale(surface.normals[thinnest], 0.5 * d * side * outward),
            );
            out.push(SmallFeature {
                kind,
                size: d,
                cell: cell[thinnest],
                location,
                area,
                lines: Vec::new(),
                triangles: std::mem::take(&mut members[root]),
                action: if resolved >= options.min_size_at(location) {
                    Action::Resolve { size: resolved }
                } else {
                    Action::Stop
                },
            });
        }
    }
    if options.cap_dead_ends {
        let candidates: Vec<usize> = (0..out.len())
            .filter(|&i| out[i].kind == Kind::ThinGap && out[i].size < out[i].cell)
            .collect();
        let gaps: Vec<(Point, f64)> = candidates
            .iter()
            .map(|&i| (out[i].location, out[i].size))
            .collect();
        let caps = crate::cap::cap_gaps(surface, &gaps, &crate::cap::CapOptions::default())
            .map(|c| c.caps)
            .unwrap_or_default();
        for (&i, cap) in candidates.iter().zip(caps) {
            if cap.is_ok() {
                out[i].action = Action::Cap;
            }
        }
    }
    out
}
