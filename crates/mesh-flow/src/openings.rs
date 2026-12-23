//! The openings of a part: the holes one can look into from outside, what
//! lies behind each, and which of them are likely the ends of the flow
//! space.
//!
//! A hole shows as a loop round a hole in a face (the bore in a pipe's end
//! face, a port in a tube's wall), as a knife edge, or as the end of a tube
//! wall. The part is cut along all of them. Every piece, its cuts capped,
//! then encloses either matter or a void, told by the sign of its volume:
//! a boss that stands on a face is matter and no opening; a cut between two
//! voids is a step or a branch inside. What is left between a void and the
//! outside is an opening (KoflCraft MD-19, FS-09).

use std::collections::BTreeSet;

use mesh_step::Vec3;
use mesh_step::cad::CadSurface;

use crate::join::Origin;
use crate::part::{Part, Rim, Rooms, reversed};

/// How likely an opening is an end of the flow space.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Rank {
    Likely,
    Possible,
    Unlikely,
}

impl Rank {
    pub fn name(self) -> &'static str {
        match self {
            Self::Likely => "likely",
            Self::Possible => "possible",
            Self::Unlikely => "unlikely",
        }
    }
}

/// An opening of a part.
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub rim: Rim,
    /// The CAD face the hole is in, by number, where it is a hole in one.
    pub face: Option<usize>,
    /// The space behind it ([`Openings::spaces`]).
    pub space: usize,
    pub rank: Rank,
    /// Why it has this rank, in words.
    pub reason: String,
    /// The name of the surface in the CAD file that closes it, if one does.
    pub named: Option<String>,
}

/// A void of the part with an opening.
#[derive(Clone, Debug, PartialEq)]
pub struct Void {
    /// Its volume up to its openings (m³), measured on coarse triangles.
    pub volume: f64,
    /// The CAD faces round it, by number. One that another part cuts may
    /// be round two voids.
    pub faces: Vec<usize>,
    /// The largest CAD face that is round this void alone.
    pub wall: Option<usize>,
    /// Its openings ([`Openings::all`]).
    pub openings: Vec<usize>,
    /// Whether it is a drilled hole: every wall turns about one axis.
    pub drilled: bool,
    /// Whether that hole is the bore of a pipe through a larger space, by
    /// the parts round it: they are round that space too, on the same axis,
    /// and hold none of its openings.
    pub pipe: bool,
}

/// The openings of a part, the likely ones first, and the voids behind
/// them, the largest first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Openings {
    pub all: Vec<Found>,
    pub spaces: Vec<Void>,
}

/// A place the part may be cut at while the openings are looked for.
#[derive(Clone)]
struct Cut {
    rim: Rim,
    face: Option<usize>,
}

/// A loop whose solid is sharper than this is a knife edge (degrees).
const KNIFE_DEG: f64 = 75.0;

impl Part {
    /// The openings of the part (FS-09).
    pub fn openings(&self) -> Openings {
        let mut cuts = self.holes();
        // a hole another part goes through with play is no place to cut: the
        // cap would run through that part
        if self.names().len() > 1 {
            cuts.retain(|c| {
                c.rim.uneven > self.tol || self.through(&c.rim, c.rim.centre).is_none()
            });
        }
        // Where a cut does not part the inside from the outside, there is
        // another way out: the ends of the tubes there are cut too.
        let rooms = self.rooms(&refs(&cuts));
        let open: BTreeSet<usize> = cuts
            .iter()
            .filter_map(|c| {
                let [inner, outer] = self.sides(&c.rim, &rooms)?;
                (inner == outer).then_some(inner)
            })
            .collect();
        let nothing = !cuts.iter().any(|c| {
            self.sides(&c.rim, &rooms).is_some_and(|[inner, outer]| {
                rooms.volume[&inner] < 0.0 && rooms.volume[&outer] > 0.0
            })
        });
        if nothing || !open.is_empty() {
            let have: BTreeSet<Vec<usize>> = cuts.iter().map(|c| c.rim.pieces()).collect();
            for c in self.tube_ends() {
                let there = self
                    .sides(&c.rim, &rooms)
                    .is_some_and(|[inner, _]| nothing || open.contains(&inner));
                if there && !have.contains(&c.rim.pieces()) {
                    cuts.push(c);
                }
            }
        }
        // bosses are matter: no opening, and not what an opening leads to; a
        // line drawn on a flat face has nothing behind it
        loop {
            let rooms = self.rooms(&refs(&cuts));
            let before = cuts.len();
            cuts.retain(|c| {
                let least = 1e-4 * c.rim.area * c.rim.diameter();
                self.sides(&c.rim, &rooms)
                    .is_some_and(|[inner, _]| rooms.volume[&inner] < -least)
            });
            if cuts.len() == before {
                break;
            }
        }
        self.skip_recesses(&mut cuts);
        // the steps and branches inside go
        let rooms = self.rooms(&refs(&cuts));
        cuts.retain(|c| {
            self.sides(&c.rim, &rooms)
                .is_some_and(|[_, outer]| rooms.volume[&outer] > 0.0)
        });
        self.rank(cuts)
    }

    /// The rooms on the inner and the outer side of a rim.
    fn sides(&self, rim: &Rim, rooms: &Rooms) -> Option<[usize; 2]> {
        let side = |inner: bool| {
            rim.runs()
                .find_map(|&r| self.beside(r, inner))
                .map(|f| rooms.of[f])
        };
        Some([side(true)?, side(false)?])
    }

    /// The holes in faces and the knife edges.
    fn holes(&self) -> Vec<Cut> {
        let mut out: Vec<Cut> = Vec::new();
        let mut have = BTreeSet::new();
        let mut add = |rim: Option<Rim>, face: Option<usize>| {
            if let Some(rim) = rim
                && have.insert(rim.pieces())
            {
                out.push(Cut { rim, face });
            }
        };
        // the narrow end of a cone is a hole in the cone too, seen from the
        // wrong side: the face that looks less to the middle goes first
        let mut holes: Vec<_> = self.loops.iter().filter(|l| l.is_hole()).collect();
        holes.sort_by(|a, b| (a.facing + a.inward).total_cmp(&(b.facing + b.inward)));
        for l in holes {
            let face = l.runs.first().and_then(|&r| self.beside(r, true));
            add(self.hole(&l.runs), face);
        }
        for l in &self.loops {
            if l.is_tube_end() && l.solid_deg < KNIFE_DEG {
                add(self.rim(vec![l.runs.clone()]), None);
            }
        }
        out
    }

    /// The rim of a hole whose face runs it as `runs`, with the parts of
    /// the solid that end flush in it.
    fn hole(&self, runs: &[(usize, bool)]) -> Option<Rim> {
        let rim = self.rim(vec![reversed(runs)])?;
        Some(self.with_islands(rim))
    }

    /// The rim with the flat ends of the solid that lie in its plane
    /// inside it: a shaft or a hub that ends flush with a pipe leaves a
    /// ring free, not a disc.
    pub(crate) fn with_islands(&self, rim: Rim) -> Rim {
        if rim.uneven > self.tol {
            return rim;
        }
        let outline = self.round(&rim.loops[0]);
        let edges = rim.pieces();
        let mut loops = rim.loops.clone();
        for l in &self.loops {
            let flat = self.groups[l.group]
                .first()
                .is_some_and(|&f| matches!(self.brep.faces[f].surface, CadSurface::Plane { .. }));
            if !flat || l.facing < 0.9 || l.runs.iter().any(|r| edges.contains(&r.0)) {
                continue;
            }
            let points = self.round(&l.runs);
            let looks_out = unit_dot(self.turn(&points).area, rim.out) > 0.999;
            let level = points
                .iter()
                .all(|&p| (self.mesh.points[p] - rim.centre).dot(rim.out).abs() <= self.tol);
            if looks_out
                && level
                && points
                    .first()
                    .is_some_and(|&p| self.within(&outline, rim.out, self.mesh.points[p]))
            {
                loops.push(reversed(&l.runs));
            }
        }
        if loops.len() == 1 {
            return rim;
        }
        self.rim(loops).unwrap_or(rim)
    }

    /// Whether `p` lies in the outline seen along `out`.
    pub(crate) fn within(&self, outline: &[usize], out: Vec3, p: Vec3) -> bool {
        let x = if out.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u = out.cross(x);
        let v = out.cross(u);
        let at = |i: usize| {
            let d = self.mesh.points[outline[i % outline.len()]] - p;
            (d.dot(u), d.dot(v))
        };
        let mut inside = false;
        for i in 0..outline.len() {
            let ((x0, y0), (x1, y1)) = (at(i), at(i + 1));
            if (y0 > 0.0) != (y1 > 0.0) && x0 + (x1 - x0) * y0 / (y0 - y1) > 0.0 {
                inside = !inside;
            }
        }
        inside
    }

    /// The ends of tube walls, seen as openings.
    fn tube_ends(&self) -> Vec<Cut> {
        self.loops
            .iter()
            .filter(|l| l.is_tube_end())
            .filter_map(|l| {
                Some(Cut {
                    rim: self.rim(vec![l.runs.clone()])?,
                    face: None,
                })
            })
            .collect()
    }

    /// A shallow recess round one smaller hole (the seat of a screwed
    /// fitting) belongs to the outside: the opening is the hole in it.
    fn skip_recesses(&self, cuts: &mut Vec<Cut>) {
        let rooms = self.rooms(&refs(cuts));
        let at: Vec<Option<[usize; 2]>> = cuts.iter().map(|c| self.sides(&c.rim, &rooms)).collect();
        let mut drop = vec![false; cuts.len()];
        for (i, c) in cuts.iter().enumerate() {
            let Some([room, outer]) = at[i] else {
                continue;
            };
            if rooms.volume[&outer] <= 0.0 {
                continue;
            }
            // the other cuts of the room behind it
            let others: Vec<usize> = (0..cuts.len())
                .filter(|&k| k != i && at[k].is_some_and(|s| s.contains(&room)))
                .collect();
            let [k] = others[..] else {
                continue;
            };
            let deeper = at[k].is_some_and(|[inner, o]| o == room && inner != room);
            let (wide, small) = (&c.rim, &cuts[k].rim);
            let depth = -rooms.volume[&room] / wide.area;
            let way = small.centre - wide.centre;
            let aside = (way - wide.out * way.dot(wide.out)).length();
            drop[i] = deeper
                && small.area < 0.6 * wide.area
                && depth < 0.15 * wide.diameter()
                && aside < 0.05 * wide.diameter();
        }
        let mut k = 0;
        cuts.retain(|_| {
            k += 1;
            !drop[k - 1]
        });
    }

    /// The voids behind the openings and how likely each opening is.
    fn rank(&self, cuts: Vec<Cut>) -> Openings {
        let rooms = self.rooms(&refs(&cuts));
        let mut voids: Vec<(usize, Void)> = Vec::new();
        let mut walls: Vec<Vec<usize>> = Vec::new();
        let mut of = Vec::new();
        for (i, c) in cuts.iter().enumerate() {
            let Some([room, _]) = self.sides(&c.rim, &rooms) else {
                of.push(0);
                continue;
            };
            let k = voids.iter().position(|v| v.0 == room).unwrap_or_else(|| {
                // the void with the parts that float in it
                let floating = self.islands(&rooms, room, &refs(&cuts));
                let faces: Vec<usize> = self
                    .solid
                    .iter()
                    .copied()
                    .filter(|&f| rooms.of[f] == room || floating.contains(&rooms.of[f]))
                    .collect();
                let filled: f64 = floating.iter().map(|r| rooms.volume[r]).sum();
                voids.push((
                    room,
                    Void {
                        volume: -rooms.volume[&room] - filled,
                        drilled: self.one_axis(&faces).is_some(),
                        pipe: false,
                        wall: self.wall_of(&faces),
                        faces: self.cad_faces_of(&faces),
                        openings: Vec::new(),
                    },
                ));
                walls.push(faces);
                voids.len() - 1
            });
            voids[k].1.openings.push(i);
            of.push(k);
        }
        for k in 0..voids.len() {
            voids[k].1.pipe = voids[k].1.drilled
                && voids[k].1.openings.len() > 1
                && (0..voids.len()).any(|w| {
                    let around = &voids[w].1;
                    around.volume > voids[k].1.volume
                        && around.openings.len() > 1
                        && self.is_pipe(
                            &walls[k],
                            &walls[w],
                            // play round the pipe in the wall is no end of it
                            (around.openings.iter().map(|&i| &cuts[i].rim))
                                .filter(|r| !r.is_ring()),
                        )
                });
        }
        // the largest void first
        let mut order: Vec<usize> = (0..voids.len()).collect();
        order.sort_by(|&a, &b| {
            voids[b]
                .1
                .volume
                .total_cmp(&voids[a].1.volume)
                .then(voids[a].1.faces.cmp(&voids[b].1.faces))
        });
        let mut place = vec![0; voids.len()];
        for (new, &old) in order.iter().enumerate() {
            place[old] = new;
        }
        let mut spaces: Vec<Void> = order.iter().map(|&k| voids[k].1.clone()).collect();
        let through = |v: &Void| v.openings.len() > 1;
        let most = |f: &dyn Fn(&Void) -> bool| {
            spaces
                .iter()
                .filter(|v| f(v))
                .map(|v| v.volume)
                .fold(0.0f64, f64::max)
        };
        let main = most(&through);
        let largest = most(&|_| true);
        let mut all: Vec<Found> = Vec::new();
        for (i, c) in cuts.into_iter().enumerate() {
            let space = place[of[i]];
            let v = &spaces[space];
            let (rank, reason) = self.judge(&c, v, main, largest);
            all.push(Found {
                named: self.cap_name(&c.rim),
                rim: c.rim,
                face: c
                    .face
                    .and_then(|f| self.cad_faces_of(&[f]).first().copied()),
                space,
                rank,
                reason,
            });
        }
        // small holes in the wall of a flow space
        for v in &spaces {
            let widest = v
                .openings
                .iter()
                .map(|&k| all[k].rim.diameter())
                .fold(0.0f64, f64::max);
            for &k in &v.openings {
                let d = all[k].rim.diameter();
                if all[k].rank == Rank::Likely && d < 0.1 * widest && all[k].named.is_none() {
                    all[k].rank = Rank::Possible;
                    all[k].reason = format!(
                        "a small hole ({}) into the same space as openings of {}",
                        mm(d),
                        mm(widest)
                    );
                }
            }
        }
        // the likely first, then by space, then the wide ones, then by number
        let mut order: Vec<usize> = (0..all.len()).collect();
        order.sort_by(|&a, &b| {
            let (x, y) = (&all[a], &all[b]);
            let (dx, dy) = (x.rim.diameter(), y.rim.diameter());
            let near = (dx - dy).abs() <= 1e-3 * dx.max(dy);
            x.rank
                .cmp(&y.rank)
                .then(x.space.cmp(&y.space))
                .then(if near {
                    std::cmp::Ordering::Equal
                } else {
                    dy.total_cmp(&dx)
                })
                .then(x.rim.edges().cmp(&y.rim.edges()))
        });
        let mut place = vec![0; all.len()];
        for (new, &old) in order.iter().enumerate() {
            place[old] = new;
        }
        for v in &mut spaces {
            for k in &mut v.openings {
                *k = place[*k];
            }
            v.openings.sort_unstable();
        }
        Openings {
            all: order.iter().map(|&k| all[k].clone()).collect(),
            spaces,
        }
    }

    /// How likely an opening of the void `v` is, and why. `main` is the
    /// volume of the largest passage, `largest` that of the largest void.
    fn judge(&self, c: &Cut, v: &Void, main: f64, largest: f64) -> (Rank, String) {
        let size = mm(c.rim.diameter());
        let ends = v.openings.len();
        if ends < 2 {
            return if main == 0.0 && v.volume >= 0.5 * largest {
                (
                    Rank::Possible,
                    format!("{size}, the only opening of the largest space"),
                )
            } else {
                (
                    Rank::Unlikely,
                    format!("{size}, leads nowhere: the space behind it has no second opening"),
                )
            };
        }
        if v.pipe {
            return (
                Rank::Likely,
                format!("{size}, an end of a pipe through a larger space"),
            );
        }
        if v.drilled && v.volume < 0.2 * main {
            return (
                Rank::Unlikely,
                format!("{size}, a straight drilled hole beside a much larger passage"),
            );
        }
        if v.volume < 0.02 * main {
            return (
                Rank::Possible,
                format!("{size}, an end of a passage much smaller than the largest"),
            );
        }
        let what = if v.volume >= main {
            "the largest passage"
        } else {
            "a passage"
        };
        (
            Rank::Likely,
            format!("{size}, one of the {ends} ends of {what}"),
        )
    }

    /// Whether the hole with the walls `bore` is the inside of a pipe
    /// through the space with the walls `around` and the openings `ends`.
    /// A hole drilled into the housing of that space is none: its part
    /// holds the openings. Nor is one in a cover: nothing round it on the
    /// same axis is wet.
    fn is_pipe<'a>(
        &self,
        bore: &[usize],
        around: &[usize],
        ends: impl Iterator<Item = &'a Rim>,
    ) -> bool {
        let Some((o, z)) = self.one_axis(bore) else {
            return false;
        };
        let part = |f: usize| match self.origin[f] {
            Origin::Cad(c) => self.part_of(c),
            Origin::Gap(_) => None,
        };
        let parts: BTreeSet<usize> = bore.iter().filter_map(|&f| part(f)).collect();
        let mut at_ends = (ends.flat_map(Rim::pieces))
            .flat_map(|e| &self.uses[e])
            .filter_map(|&(f, _)| part(f));
        if at_ends.any(|p| parts.contains(&p)) {
            return false;
        }
        let outside = |f: &usize| {
            let axis = match &self.brep.faces[*f].surface {
                CadSurface::Cylinder { frame, .. } | CadSurface::Cone { frame, .. } => frame,
                _ => return false,
            };
            let d = axis.origin - o;
            axis.z.cross(z).length() < 1e-3
                && (d - z * d.dot(z)).length() <= 1e-3 * self.size
                && part(*f).is_some_and(|p| parts.contains(&p))
        };
        around.iter().any(outside)
    }

    /// The axis every face turns about or lies square to, if they share
    /// one: a point on it and its direction.
    fn one_axis(&self, faces: &[usize]) -> Option<(Vec3, Vec3)> {
        let line = faces
            .iter()
            .find_map(|&f| match &self.brep.faces[f].surface {
                CadSurface::Cylinder { frame, .. } | CadSurface::Cone { frame, .. } => {
                    Some((frame.origin, frame.z))
                }
                _ => None,
            });
        let (o, z) = line?;
        let near = |p: Vec3| {
            let d = p - o;
            (d - z * d.dot(z)).length() <= 1e-3 * self.size
        };
        let along = |d: Vec3| d.cross(z).length() < 1e-3;
        let turned = |&f: &usize| match &self.brep.faces[f].surface {
            CadSurface::Plane { frame } => along(frame.z),
            CadSurface::Cylinder { frame, .. }
            | CadSurface::Cone { frame, .. }
            | CadSurface::Torus { frame, .. } => along(frame.z) && near(frame.origin),
            CadSurface::Sphere { frame, .. } => near(frame.origin),
            CadSurface::Nurbs(_) => false,
        };
        faces.iter().all(turned).then_some((o, z))
    }

    /// The name of the surface of the CAD file that lies over a rim.
    fn cap_name(&self, rim: &Rim) -> Option<String> {
        self.cap_face(rim).map(|f| {
            let face = &self.brep.faces[f];
            let body = &self.brep.bodies[face.body];
            if body.faces.len() > 1 && !face.name.is_empty() {
                face.name.clone()
            } else {
                body.name.clone()
            }
        })
    }

    /// The face of a surface body of the file that covers a rim: every
    /// point of the rim and its middle lie on its triangles.
    pub(crate) fn cap_face(&self, rim: &Rim) -> Option<usize> {
        let points = self.round(&rim.loops[0]);
        let reach = rim.length;
        self.sheets.iter().copied().find(|&f| {
            let tris: Vec<[Vec3; 3]> = self
                .mesh
                .triangles
                .iter()
                .zip(&self.mesh.face_of)
                .filter(|(_, g)| **g == f)
                .map(|(t, _)| t.map(|i| self.mesh.points[i]))
                .collect();
            let near = |p: Vec3, by: f64| tris.iter().any(|t| (nearest(p, *t) - p).length() <= by);
            // the two outlines are cut into other pieces
            let slack = 4.0 * self.tol + 0.01 * reach;
            tris.iter()
                .flatten()
                .any(|p| (*p - rim.centre).length() < reach)
                && near(rim.centre, slack.max(1.5 * rim.uneven))
                && points
                    .iter()
                    .step_by((points.len() / 24).max(1))
                    .all(|&p| near(self.mesh.points[p], slack))
        })
    }
}

fn refs(cuts: &[Cut]) -> Vec<&Rim> {
    cuts.iter().map(|c| &c.rim).collect()
}

fn unit_dot(a: Vec3, b: Vec3) -> f64 {
    let l = a.length() * b.length();
    if l > 0.0 { a.dot(b) / l } else { 0.0 }
}

/// A diameter in words.
pub(crate) fn mm(d: f64) -> String {
    format!("{} wide", length(d))
}

/// A length in millimetres.
pub(crate) fn length(d: f64) -> String {
    let x = d * 1e3;
    let digits = if x >= 100.0 {
        1
    } else if x >= 1.0 {
        2
    } else {
        4
    };
    let s = format!("{x:.digits$}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    format!("{s} mm")
}

/// The point of the triangle nearest to `p` (Ericson, Real-Time Collision
/// Detection, 2005, section 5.1.5).
pub(crate) fn nearest(p: Vec3, [a, b, c]: [Vec3; 3]) -> Vec3 {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(bp), ac.dot(bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(cp), ac.dot(cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 >= d3 && d5 >= d6 {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let s = 1.0 / (va + vb + vc);
    a + ab * (vb * s) + ac * (vc * s)
}
