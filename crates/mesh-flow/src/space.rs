//! The flow space of a part: the CAD faces reached from its openings, seen
//! from the fluid, with a cap over every opening and a straight duct where
//! one is asked for (FS-11 to FS-14; KoflCraft MD-06, MD-08, MD-19).
//!
//! For one solid nothing is cut out of anything: its walls are whole faces
//! of the CAD file, turned round. The result is a B-rep like the one a STEP
//! file gives, so it is cut into triangles and meshed on its exact faces as
//! any other model.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use mesh_step::Vec3;
use mesh_step::cad::{CadSurface, Frame, NurbsCurve, NurbsSurface};
use mesh_step::step::{StepBody, StepBrep, StepEdge, StepFace};

use crate::cap::across;
use crate::openings::{Openings, mm, nearest};
use crate::part::{HashMap, Part, Rim, Rooms, Run, place, reversed, unit};

/// What an opening is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Role {
    Inlet,
    Outlet,
    /// Closed: the cap is a wall.
    Wall,
    Symmetry,
}

impl Role {
    pub const ALL: [Self; 4] = [Self::Inlet, Self::Outlet, Self::Wall, Self::Symmetry];

    pub fn name(self) -> &'static str {
        match self {
            Self::Inlet => "inlet",
            Self::Outlet => "outlet",
            Self::Wall => "wall",
            Self::Symmetry => "symmetry",
        }
    }

    /// The role called `name`.
    pub fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|r| r.name() == name)
    }
}

/// An opening someone chose.
#[derive(Clone, Debug, PartialEq)]
pub struct Opening {
    pub name: String,
    pub role: Role,
    /// The CAD edges round it, by number.
    pub edges: Vec<usize>,
    /// The direction out of the part; without one it is found.
    pub out: Option<Vec3>,
    /// The length of a straight duct in front of it (metres); 0 for none.
    pub extend: f64,
}

/// Where a face of the flow space comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Source {
    /// This face of the CAD file.
    Cad(usize),
    /// The cap over this opening.
    Cap(usize),
    /// The duct in front of this opening.
    Duct(usize),
}

/// A flow space, or several that do not touch.
#[derive(Clone, Debug)]
pub struct FlowSpace {
    /// One solid body per space, its faces looking out of the fluid.
    pub brep: StepBrep,
    /// Where every face of [`FlowSpace::brep`] comes from.
    pub source: Vec<Source>,
    /// The openings of every body, by their place in the list given.
    pub openings: Vec<Vec<usize>>,
    /// The rim of every opening of the list, as it was used.
    pub rims: Vec<Rim>,
}

/// Why there is no flow space.
#[derive(Clone, Debug, PartialEq)]
pub enum Refusal {
    /// From these openings one gets outside another way.
    Leak(Leak),
    /// Anything else, in words.
    Other(String),
}

/// A way from the inside of an opening to its outside.
#[derive(Clone, Debug, PartialEq)]
pub struct Leak {
    /// The openings it was found from, by their place in the list.
    pub from: Vec<usize>,
    /// The holes that are open and not in the list, the widest first.
    pub holes: Vec<Rim>,
    /// Where the way leads outside (metres).
    pub at: Vec3,
    /// The CAD faces along the way, by number.
    pub path: Vec<usize>,
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Other(s) => f.write_str(s),
            Self::Leak(l) => {
                write!(f, "the space is not closed: ")?;
                if l.holes.is_empty() {
                    return write!(
                        f,
                        "from inside one gets outside at {} without passing an opening; mark the opening there",
                        place(l.at)
                    );
                }
                let one = l.holes.len() == 1;
                write!(
                    f,
                    "{} open and not marked: ",
                    if one {
                        "one more hole is".to_string()
                    } else {
                        format!("{} more holes are", l.holes.len())
                    }
                )?;
                for (i, h) in l.holes.iter().take(6).enumerate() {
                    if i > 0 {
                        write!(f, ", ")?;
                    }
                    write!(f, "{} at {}", mm(h.diameter()), place(h.centre))?;
                }
                if l.holes.len() > 6 {
                    write!(f, " and {} more", l.holes.len() - 6)?;
                }
                write!(
                    f,
                    "; mark {} as an opening, or with the role wall to close it",
                    if one { "it" } else { "each" }
                )
            }
        }
    }
}

fn other(s: impl Into<String>) -> Refusal {
    Refusal::Other(s.into())
}

impl Part {
    /// The rim one means by pointing at CAD edge `edge`: the hole it runs
    /// round, whole, with the direction out of the part (FS-10).
    pub fn rim_at_edge(&self, edge: usize) -> Result<Rim, String> {
        let e = self.edge(edge);
        let users = self.uses.get(e).map_or(&[][..], Vec::as_slice);
        if users.is_empty() {
            return Err(format!(
                "edge {edge} does not belong to the part {:?}",
                self.name()
            ));
        }
        let mut best: Option<(u8, f64, f64, Rim)> = None;
        for l in &self.loops {
            if !l.runs.iter().any(|r| r.0 == e) {
                continue;
            }
            // a hole in a face, then the end of a tube, then any line that
            // closes; the shorter one of two alike, and of one line seen
            // from two sides the face that looks less to the middle
            let (kind, runs) = if l.is_hole() {
                (0, reversed(&l.runs))
            } else if l.is_tube_end() {
                (1, l.runs.clone())
            } else {
                (2, l.runs.clone())
            };
            let side = l.facing + l.inward;
            if best
                .as_ref()
                .is_some_and(|b| (b.0, b.1, b.2) <= (kind, l.length, side))
            {
                continue;
            }
            if let Some(rim) = self.rim(vec![runs]) {
                best = Some((kind, l.length, side, rim));
            }
        }
        let Some((kind, _, _, rim)) = best else {
            return Err(format!(
                "edge {edge} lies inside a wall (a seam of the CAD face): choose an edge at the end of the wall"
            ));
        };
        if kind == 2 {
            // the inner line of a ring means the ring
            let ring = self
                .loops
                .iter()
                .filter_map(|l| {
                    let runs = if l.is_hole() {
                        reversed(&l.runs)
                    } else if l.is_tube_end() {
                        l.runs.clone()
                    } else {
                        return None;
                    };
                    let whole = self.with_islands(self.rim(vec![runs])?);
                    let inner = whole.loops.iter().skip(1).flatten().any(|r| r.0 == e);
                    inner.then_some(whole)
                })
                .min_by(|a, b| a.area.total_cmp(&b.area));
            if let Some(ring) = ring {
                return Ok(ring);
            }
            return Ok(self.with_islands(self.outward(rim)));
        }
        Ok(self.with_islands(rim))
    }

    /// The rim one means by pointing at CAD face `face`, near `at` where
    /// that is known: the hole in an end face, or the opening a surface of
    /// the CAD file closes (FS-10).
    pub fn rim_at_face(&self, face: usize, at: Option<Vec3>) -> Result<Rim, String> {
        if self.sheets.contains(&face) {
            return self
                .openings()
                .all
                .into_iter()
                .map(|o| o.rim)
                .find(|r| self.cap_face(r) == Some(face))
                .ok_or_else(|| {
                    format!("the surface CAD face {face} is on closes no opening of the part")
                });
        }
        let group = self
            .group
            .get(face)
            .copied()
            .filter(|&g| g < self.groups.len())
            .ok_or_else(|| {
                format!(
                    "CAD face {face} does not belong to the part {:?}",
                    self.name()
                )
            })?;
        let mut holes: Vec<(f64, Rim)> = self
            .loops
            .iter()
            .filter(|l| l.group == group && l.is_hole())
            .filter_map(|l| Some((0.0, self.rim(vec![reversed(&l.runs)])?)))
            .collect();
        for (d, r) in &mut holes {
            // the nearest hole; without a point the widest
            *d = match at {
                Some(p) => self
                    .round(&r.loops[0])
                    .iter()
                    .map(|&i| (self.mesh.points[i] - p).length())
                    .fold(f64::INFINITY, f64::min),
                None => -r.area,
            };
        }
        holes
            .into_iter()
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, r)| self.with_islands(r))
            .ok_or_else(|| {
                format!("CAD face {face} has no hole in it: choose an edge of the opening instead")
            })
    }

    /// The rim of the edges `edges`, which must close (FS-10).
    pub fn rim_of(&self, edges: &[usize], out: Option<Vec3>) -> Result<Rim, String> {
        // the edges of a ring are two closed lines
        let known = |rim: &Rim| {
            let mut e: Vec<usize> = edges.iter().map(|&e| self.edge(e)).collect();
            e.sort_unstable();
            e.dedup();
            rim.edges() == e
        };
        if let Some(&first) = edges.first()
            && let Ok(rim) = self.rim_at_edge(first)
            && known(&rim)
        {
            return Ok(match out {
                Some(o) if o.dot(rim.out) < 0.0 => rim.turned(),
                _ => rim,
            });
        }
        let runs = self.close(edges)?;
        let rim = self
            .rim(vec![runs])
            .ok_or("the chosen edges enclose no area")?;
        Ok(self.with_islands(match out {
            Some(o) if o.dot(rim.out) < 0.0 => rim.turned(),
            Some(_) => rim,
            None => self.outward(rim),
        }))
    }

    /// `rim` with its outside where the outside of the part is: the void
    /// behind it encloses a negative volume. Where the cut parts nothing,
    /// the direction away from the middle of the part.
    fn outward(&self, rim: Rim) -> Rim {
        let rooms = self.rooms(&[&rim]);
        let of = |inner: bool| {
            rim.runs()
                .find_map(|&r| self.beside(r, inner))
                .map(|f| rooms.of[f])
        };
        if let (Some(a), Some(b)) = (of(true), of(false))
            && a != b
        {
            return if rooms.volume[&a] <= rooms.volume[&b] {
                rim
            } else {
                rim.turned()
            };
        }
        let all: Vec<Vec3> = self
            .faces
            .iter()
            .flat_map(|&f| &self.brep.faces[f].edges)
            .flat_map(|&e| self.brep.edges[e].ends)
            .collect();
        let middle = all.iter().fold(Vec3::ZERO, |s, p| s + *p) / all.len().max(1) as f64;
        if (rim.centre - middle).dot(rim.out) >= 0.0 {
            rim
        } else {
            rim.turned()
        }
    }

    /// The flow space behind `openings`. With faces in `inside`, only the
    /// spaces with one of them on their wall, and an opening whose outside
    /// holds one is turned round: "the flow is on this side".
    pub fn flow_space(&self, openings: &[Opening], inside: &[usize]) -> Result<FlowSpace, Refusal> {
        if openings.is_empty() {
            return Err(other(
                "no opening is marked: the flow space is found from its openings",
            ));
        }
        let mut names = BTreeSet::new();
        let mut taken: BTreeMap<usize, usize> = BTreeMap::new();
        let mut rims = Vec::new();
        for (i, o) in openings.iter().enumerate() {
            if !names.insert(o.name.as_str()) {
                return Err(other(format!(
                    "two openings are named {:?}; every opening needs a name of its own",
                    o.name
                )));
            }
            if !(o.extend.is_finite() && o.extend >= 0.0) {
                return Err(other(format!(
                    "the duct in front of {:?} must have a length of 0 or more",
                    o.name
                )));
            }
            let rim = self
                .rim_of(&o.edges, o.out)
                .map_err(|e| other(format!("opening {:?}: {e}", o.name)))?;
            for e in rim.edges() {
                if let Some(k) = taken.insert(e, i) {
                    return Err(other(format!(
                        "the openings {:?} and {:?} share CAD edge {e}",
                        openings[k].name, o.name
                    )));
                }
            }
            rims.push(rim);
        }
        for &f in inside {
            if !self.faces.contains(&f) {
                return Err(other(format!(
                    "CAD face {f}, named as one the fluid touches, does not belong to the part {:?}",
                    self.name()
                )));
            }
        }
        let mut rooms = self.rooms(&rims.iter().collect::<Vec<_>>());
        // the person says where the inside is
        let turned: Vec<usize> = (0..rims.len())
            .filter(|&i| {
                let [a, b] = self.both(&rims[i], &rooms);
                a != b
                    && inside.iter().any(|&f| rooms.of[f] == b)
                    && !inside.iter().any(|&f| rooms.of[f] == a)
            })
            .collect();
        if !turned.is_empty() {
            for i in turned {
                rims[i] = rims[i].turned();
            }
            rooms = self.rooms(&rims.iter().collect::<Vec<_>>());
        }
        let open: Vec<usize> = (0..rims.len())
            .filter(|&i| {
                let [a, b] = self.both(&rims[i], &rooms);
                a == b
            })
            .collect();
        if !open.is_empty() {
            return Err(Refusal::Leak(self.leak(open, &rims)));
        }
        // the spaces, in the order of their first opening
        let mut spaces: Vec<(usize, Vec<usize>)> = Vec::new();
        for (i, r) in rims.iter().enumerate() {
            let [a, b] = self.both(r, &rooms);
            if rooms.volume[&a] >= 0.0 {
                return Err(other(format!(
                    "behind the opening {:?} there is no free space but the solid itself{}",
                    openings[i].name,
                    if rooms.volume[&b] < 0.0 {
                        "; its direction points into the part"
                    } else {
                        ""
                    }
                )));
            }
            match spaces.iter_mut().find(|s| s.0 == a) {
                Some(s) => s.1.push(i),
                None => spaces.push((a, vec![i])),
            }
        }
        if !inside.is_empty() {
            spaces.retain(|(room, _)| inside.iter().any(|&f| rooms.of[f] == *room));
            if spaces.is_empty() {
                return Err(other(
                    "no opening leads to the CAD face that is named as one the fluid touches",
                ));
            }
        }
        // an opening in another space would leave a hole in it
        for (i, r) in rims.iter().enumerate() {
            let [_, b] = self.both(r, &rooms);
            if let Some(s) = spaces.iter().find(|s| s.0 == b) {
                return Err(other(format!(
                    "the opening {:?} ends inside the space behind {:?}",
                    openings[i].name, openings[s.1[0]].name
                )));
            }
        }
        for (i, r) in rims.iter().enumerate() {
            self.check_cap(&openings[i], r).map_err(other)?;
        }
        let built = Builder::new(self, openings, &rims)
            .build(&spaces, &rooms)
            .map_err(other)?;
        Ok(FlowSpace { rims, ..built })
    }

    /// The rooms inside and outside a rim.
    fn both(&self, rim: &Rim, rooms: &Rooms) -> [usize; 2] {
        [true, false].map(|inner| {
            rim.runs()
                .find_map(|&r| self.beside(r, inner))
                .map_or(usize::MAX, |f| rooms.of[f])
        })
    }

    /// Where the space behind the openings `open` leads outside.
    fn leak(&self, open: Vec<usize>, rims: &[Rim]) -> Leak {
        // the holes the search knows and the list does not have
        let marked: BTreeSet<usize> = rims.iter().flat_map(Rim::edges).collect();
        let found: Openings = self.openings();
        let missing: Vec<Rim> = found
            .all
            .into_iter()
            .map(|o| o.rim)
            .filter(|r| r.edges().iter().all(|e| !marked.contains(e)))
            .collect();
        let all: Vec<&Rim> = rims.iter().chain(&missing).collect();
        let rooms = self.rooms(&all);
        let behind: BTreeSet<usize> = open
            .iter()
            .map(|&i| self.both(&rims[i], &rooms))
            .filter(|[a, b]| a != b)
            .map(|[a, _]| a)
            .collect();
        let mut holes: Vec<Rim> = missing
            .iter()
            .filter(|r| {
                let [a, b] = self.both(r, &rooms);
                a != b && behind.contains(&a)
            })
            .cloned()
            .collect();
        holes.sort_by(|a, b| b.area.total_cmp(&a.area));
        let path = self.way_out(&rims[open[0]], rims);
        let at = holes.first().map_or_else(
            || self.sharpest(&path).unwrap_or(rims[open[0]].centre),
            |h| h.centre,
        );
        Leak {
            from: open,
            holes,
            at,
            path,
        }
    }

    /// The fewest faces from the inside of `rim` to its outside, over
    /// edges no rim runs.
    fn way_out(&self, rim: &Rim, rims: &[Rim]) -> Vec<usize> {
        let cut: BTreeSet<usize> = rims.iter().flat_map(Rim::edges).collect();
        let start: Vec<usize> = rim.runs().filter_map(|&r| self.beside(r, true)).collect();
        let goal: BTreeSet<usize> = rim.runs().filter_map(|&r| self.beside(r, false)).collect();
        let mut from: HashMap<usize, usize> = start.iter().map(|&f| (f, f)).collect();
        let mut next: VecDeque<usize> = start.into_iter().collect();
        while let Some(f) = next.pop_front() {
            if goal.contains(&f) {
                let mut path = vec![f];
                let mut at = f;
                while from[&at] != at {
                    at = from[&at];
                    path.push(at);
                }
                path.reverse();
                return path;
            }
            for &e in &self.brep.faces[f].edges {
                if cut.contains(&e) {
                    continue;
                }
                for &(g, _) in &self.uses[e] {
                    from.entry(g).or_insert_with(|| {
                        next.push_back(g);
                        f
                    });
                }
            }
        }
        Vec::new()
    }

    /// The middle of the sharpest edge between two faces of a way.
    fn sharpest(&self, path: &[usize]) -> Option<Vec3> {
        let mut best: Option<(f64, Vec3)> = None;
        for w in path.windows(2) {
            for (e, u) in self.uses.iter().enumerate() {
                if !(u.iter().any(|x| x.0 == w[0]) && u.iter().any(|x| x.0 == w[1])) {
                    continue;
                }
                let p = &self.mesh.edge_points[e];
                let m = p.len() / 2;
                let (Some(&a), Some(&b)) = (p.get(m.saturating_sub(1)), p.get(m)) else {
                    continue;
                };
                let (Some(s), Some(t)) = (self.left(a, b), self.left(b, a)) else {
                    continue;
                };
                let bend = 1.0 - self.normal(s).dot(self.normal(t));
                if best.is_none_or(|x| bend > x.0) {
                    best = Some((bend, self.mesh.points[b]));
                }
            }
        }
        best.map(|b| b.1)
    }

    /// Whether a flat cap and its duct are free of the part itself.
    fn check_cap(&self, o: &Opening, rim: &Rim) -> Result<(), String> {
        let outline = self.round(&rim.loops[0]);
        let on: BTreeSet<usize> = rim.loops.iter().flat_map(|l| self.round(l)).collect();
        // the faces beside the rim may touch it, the others may not
        let level = rim.uneven <= self.tol;
        for &f in &self.faces {
            if level
                && let CadSurface::Plane { frame } = &self.brep.faces[f].surface
                && frame.z.cross(rim.out).length() < 1e-6
                && (frame.origin - rim.centre).dot(rim.out).abs() <= self.tol
                && rim.runs().any(|&r| self.beside(r, true) == Some(f))
            {
                return Err(format!(
                    "opening {:?}: its rim runs round the outside of the end face (CAD face {f}); choose the edge of the hole in it",
                    o.name
                ));
            }
        }
        let top = rim.centre + rim.out * (rim.uneven + o.extend);
        let mut planes = Vec::new();
        if level {
            planes.push((rim.centre, "its cap"));
        }
        if o.extend > 0.0 {
            planes.push((top, "the duct in front of it"));
        }
        for (t, tri) in self.mesh.triangles.iter().enumerate() {
            let f = self.mesh.face_of[t];
            if self.group[f] == usize::MAX {
                continue;
            }
            for i in 0..3 {
                let (a, b) = (tri[i], tri[(i + 1) % 3]);
                if a > b || on.contains(&a) || on.contains(&b) {
                    continue;
                }
                let (p, q) = (self.mesh.points[a], self.mesh.points[b]);
                // where the edge passes the cap, or the mouth of its duct
                for &(centre, what) in &planes {
                    let (dp, dq) = ((p - centre).dot(rim.out), (q - centre).dot(rim.out));
                    if (dp > 0.0) == (dq > 0.0) || dp.abs().min(dq.abs()) <= self.tol {
                        continue;
                    }
                    let x = p + (q - p) * (dp / (dp - dq));
                    let x = x - rim.out * (x - rim.centre).dot(rim.out);
                    if self.within(&outline, rim.out, x) && !self.in_island(rim, x) {
                        return Err(format!(
                            "opening {:?}: the part itself (CAD face {f}) passes through {what} at {}",
                            o.name,
                            place(x)
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn in_island(&self, rim: &Rim, p: Vec3) -> bool {
        rim.loops[1..].iter().any(|l| {
            let outline = self.round(l);
            self.within(&outline, rim.out, p)
                || (0..outline.len()).any(|i| {
                    let a = self.mesh.points[outline[i]];
                    let b = self.mesh.points[outline[(i + 1) % outline.len()]];
                    (nearest(p, [a, b, b]) - p).length() <= 10.0 * self.tol
                })
        })
    }
}

/// Puts the faces of a flow space together.
struct Builder<'a> {
    part: &'a Part,
    openings: &'a [Opening],
    rims: &'a [Rim],
    out: StepBrep,
    source: Vec<Source>,
    /// The new number of an edge of the part, in one piece or several, in
    /// the direction of its curve.
    edges: HashMap<usize, Vec<usize>>,
}

impl<'a> Builder<'a> {
    fn new(part: &'a Part, openings: &'a [Opening], rims: &'a [Rim]) -> Self {
        let b = &part.brep;
        Self {
            part,
            openings,
            rims,
            out: StepBrep {
                unit: b.unit.clone(),
                to_metre: b.to_metre,
                precision: b.precision,
                system: b.system.clone(),
                ..StepBrep::default()
            },
            source: Vec::new(),
            edges: HashMap::default(),
        }
    }

    fn build(mut self, spaces: &[(usize, Vec<usize>)], rooms: &Rooms) -> Result<FlowSpace, String> {
        // a closed curve that is no circle is cut in three where a duct
        // starts at it: its duct wall would close on itself
        let mut split = BTreeSet::new();
        for (o, r) in self.openings.iter().zip(self.rims) {
            if o.extend > 0.0 {
                for &(e, _) in r.runs() {
                    let c = &self.part.brep.edges[e];
                    if (c.ends[0] - c.ends[1]).length() <= self.part.tol
                        && self.circle(&c.curve, r.out).is_none()
                    {
                        split.insert(e);
                    }
                }
            }
        }
        for (k, (room, openings)) in spaces.iter().enumerate() {
            let mut faces = Vec::new();
            for &f in &self.part.faces {
                if rooms.of[f] == *room {
                    faces.push(self.wall(f, k, &split)?);
                }
            }
            for &i in openings {
                faces.extend(self.duct_and_cap(i, k, &split)?);
            }
            let name = if spaces.len() == 1 {
                "fluid".to_string()
            } else {
                format!("fluid_{}", k + 1)
            };
            self.out.bodies.push(StepBody {
                part: self.part.name().to_string(),
                name,
                solid: true,
                shells: vec![faces.clone()],
                faces,
                color: None,
                material: None,
                hidden: false,
            });
        }
        for (f, face) in self.out.faces.iter().enumerate() {
            for &e in &face.edges {
                let at = &mut self.out.edges[e].faces;
                if !at.contains(&f) {
                    at.push(f);
                }
            }
        }
        Ok(FlowSpace {
            brep: self.out,
            source: self.source,
            openings: spaces.iter().map(|s| s.1.clone()).collect(),
            rims: Vec::new(),
        })
    }

    fn push_edge(&mut self, curve: NurbsCurve) -> usize {
        let (a, b) = curve.domain();
        self.out.edges.push(StepEdge {
            ends: [curve.point(a), curve.point(b)],
            curve,
            faces: Vec::new(),
        });
        self.out.edges.len() - 1
    }

    /// The edge `run` of the part in the flow space, piece after piece.
    fn runs(&mut self, run: Run, split: &BTreeSet<usize>) -> Result<Vec<Run>, String> {
        let (e, fw) = run;
        if !self.edges.contains_key(&e) {
            let old = &self.part.brep.edges[e];
            let new = if split.contains(&e) {
                let (a, b) = old.curve.domain();
                let at = |k: usize| a + (b - a) * k as f64 / 3.0;
                let pieces: Option<Vec<NurbsCurve>> = (0..3)
                    .map(|k| old.curve.between(at(k), at(k + 1)))
                    .collect();
                pieces
                    .ok_or_else(|| format!("CAD edge {e} cannot be cut in pieces"))?
                    .into_iter()
                    .map(|c| self.push_edge(c))
                    .collect()
            } else {
                // the ends as the file has them
                self.out.edges.push(StepEdge {
                    faces: Vec::new(),
                    ..old.clone()
                });
                vec![self.out.edges.len() - 1]
            };
            self.edges.insert(e, new);
        }
        let pieces = &self.edges[&e];
        Ok(if fw {
            pieces.iter().map(|&p| (p, true)).collect()
        } else {
            pieces.iter().rev().map(|&p| (p, false)).collect()
        })
    }

    fn push_face(&mut self, face: StepFace, source: Source) -> usize {
        let mut face = face;
        let mut edges: Vec<usize> = face.loops.iter().flatten().map(|r| r.0).collect();
        edges.sort_unstable();
        edges.dedup();
        face.edges = edges;
        self.out.faces.push(face);
        self.source.push(source);
        self.out.faces.len() - 1
    }

    /// A face of the part seen from the fluid.
    fn wall(&mut self, f: usize, body: usize, split: &BTreeSet<usize>) -> Result<usize, String> {
        let old = self.part.brep.faces[f].clone();
        let mut loops = Vec::with_capacity(old.loops.len());
        for l in &old.loops {
            let mut round = Vec::with_capacity(l.len());
            for r in reversed(l) {
                round.extend(self.runs(r, split)?);
            }
            loops.push(round);
        }
        let face = StepFace {
            body,
            same_sense: !old.same_sense,
            loops,
            ..old
        };
        Ok(self.push_face(face, Source::Cad(f)))
    }

    /// The duct in front of an opening, if it has one, and its cap.
    fn duct_and_cap(
        &mut self,
        i: usize,
        body: usize,
        split: &BTreeSet<usize>,
    ) -> Result<Vec<usize>, String> {
        let rim = &self.rims[i];
        let (mut surface, mut same_sense) = self.part.cap(rim)?;
        let mut faces = Vec::new();
        let mut loops = Vec::with_capacity(rim.loops.len());
        for l in &rim.loops {
            let mut round = Vec::new();
            for &r in l {
                round.extend(self.runs(r, split)?);
            }
            loops.push(round);
        }
        let length = self.openings[i].extend;
        if length > 0.0 {
            // the duct ends flat, however the rim runs
            let mouth = Mouth::new(rim, length).ok_or("the opening has no direction")?;
            for round in &mut loops {
                let (walls, top) = self.duct(round, &mouth, i, body)?;
                faces.extend(walls);
                *round = top;
            }
            surface = CadSurface::Plane { frame: mouth.0 };
            same_sense = true;
        }
        let face = StepFace {
            name: self.openings[i].name.clone(),
            body,
            surface,
            same_sense,
            edges: Vec::new(),
            loops,
            color: None,
        };
        faces.push(self.push_face(face, Source::Cap(i)));
        Ok(faces)
    }

    /// The walls of the duct over the loop `round` up to its mouth, and the
    /// loop there.
    fn duct(
        &mut self,
        round: &[Run],
        mouth: &Mouth,
        opening: usize,
        body: usize,
    ) -> Result<(Vec<usize>, Vec<Run>), String> {
        let start = |b: &StepBrep, r: Run| b.edges[r.0].ends[usize::from(!r.1)];
        let single = round.len() == 1;
        // the straight edges between the walls, at the start of every run
        let mut sides = Vec::new();
        if !single {
            for &r in round {
                let p = start(&self.out, r);
                let line = NurbsCurve::new(
                    1,
                    vec![p, mouth.over(p)],
                    vec![1.0; 2],
                    vec![0.0, 0.0, 1.0, 1.0],
                )
                .ok_or("a duct has no length")?;
                sides.push(self.push_edge(line));
            }
        }
        let mut walls = Vec::new();
        let mut top = Vec::new();
        for (k, &(e, fw)) in round.iter().enumerate() {
            let base = self.out.edges[e].clone();
            let mut curve = base.curve.clone();
            for p in &mut curve.points {
                *p = mouth.over(*p);
            }
            self.out.edges.push(StepEdge {
                ends: base.ends.map(|p| mouth.over(p)),
                curve,
                faces: Vec::new(),
            });
            let far = self.out.edges.len() - 1;
            top.push((far, fw));
            let (surface, same_sense) = self.side(&base.curve, fw, mouth)?;
            let loops = if single {
                vec![vec![(e, fw)], vec![(far, !fw)]]
            } else {
                vec![vec![
                    (e, fw),
                    (sides[(k + 1) % round.len()], true),
                    (far, !fw),
                    (sides[k], false),
                ]]
            };
            let face = StepFace {
                name: String::new(),
                body,
                surface,
                same_sense,
                edges: Vec::new(),
                loops,
                color: None,
            };
            walls.push(self.push_face(face, Source::Duct(opening)));
        }
        Ok((walls, top))
    }

    /// The surface a curve sweeps on its way to the mouth, and whether its
    /// own normal looks out of the duct where the curve is run as `fw`
    /// says.
    fn side(
        &self,
        curve: &NurbsCurve,
        fw: bool,
        mouth: &Mouth,
    ) -> Result<(CadSurface, bool), String> {
        let out = mouth.0.z;
        let (a, b) = curve.domain();
        let bad = || "a duct wall cannot be made from its edge".to_string();
        if let Some((centre, radius)) = self.circle(curve, out) {
            let frame = Frame::from_axes(centre, out, across(out)).ok_or_else(bad)?;
            // an arc that turns with the cap bulges outwards; one round a
            // hub, or a dent, looks to its middle
            let (p, d, _) = curve.eval(0.5 * (a + b));
            let d = if fw { d } else { d * -1.0 };
            let same = d.cross(out).dot(p - centre) > 0.0;
            return Ok((CadSurface::Cylinder { frame, radius }, same));
        }
        let (p, q) = (curve.point(a), curve.point(b));
        let along = q - p;
        let straight = curve
            .points
            .iter()
            .all(|c| (*c - p).cross(along).length() <= 0.1 * self.part.tol * along.length())
            && along.length() > 0.0;
        if straight {
            let d = if fw { along } else { along * -1.0 };
            let normal = unit(d.cross(out)).ok_or_else(bad)?;
            let frame = Frame::from_axes(p, normal, out).ok_or_else(bad)?;
            return Ok((CadSurface::Plane { frame }, true));
        }
        let n = curve.points.len();
        let mut points = Vec::with_capacity(2 * n);
        let mut weights = Vec::with_capacity(2 * n);
        for (c, &w) in curve.points.iter().zip(&curve.weights) {
            points.extend([*c, mouth.over(*c)]);
            weights.extend([w, w]);
        }
        let s = NurbsSurface::new(
            curve.degree,
            1,
            n,
            2,
            points,
            weights,
            curve.knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .ok_or_else(bad)?;
        Ok((CadSurface::Nurbs(Box::new(s)), fw))
    }

    /// The circle square to `out` a curve lies on.
    fn circle(&self, curve: &NurbsCurve, out: Vec3) -> Option<(Vec3, f64)> {
        let (a, b) = curve.domain();
        let at = |x: f64| curve.point(a + (b - a) * x);
        let (p, q, r) = (at(0.0), at(0.31), at(0.67));
        let (u, v) = (q - p, r - p);
        let n = u.cross(v);
        let nn = n.dot(n);
        if nn <= 1e-12 * u.dot(u) * v.dot(v) || unit(n)?.cross(out).length() > 1e-6 {
            return None;
        }
        let centre = p + (v.cross(n) * u.dot(u) * -1.0 + u.cross(n) * v.dot(v)) * (-0.5 / nn);
        let radius = (p - centre).length();
        if radius > 1e3 * self.part.size {
            return None;
        }
        let tol = 0.1 * self.part.tol;
        (0..=32)
            .all(|k| ((at(f64::from(k) / 32.0) - centre).length() - radius).abs() <= tol)
            .then_some((centre, radius))
    }
}

/// The plane a duct ends in, square to it.
struct Mouth(Frame);

impl Mouth {
    /// `length` past the outermost point of the rim.
    fn new(rim: &Rim, length: f64) -> Option<Self> {
        let end = rim.centre + rim.out * (rim.uneven + length);
        Frame::from_axes(end, rim.out, across(rim.out)).map(Self)
    }

    /// The point of the plane straight ahead of `p`.
    fn over(&self, p: Vec3) -> Vec3 {
        p + self.0.z * (self.0.origin - p).dot(self.0.z)
    }
}
