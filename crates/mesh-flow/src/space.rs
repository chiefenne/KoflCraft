//! The flow space of a part: the CAD faces reached from its openings, seen
//! from the fluid, with a cap over every opening and a straight duct where
//! one is asked for (FS-11 to FS-14; KoflCraft MD-06, MD-08, MD-19).
//!
//! For one solid nothing is cut out of anything: its walls are whole faces
//! of the CAD file, turned round. Of several parts ([`crate::part`]) they
//! are the pieces no other part touches. A part that floats in the fluid,
//! touching no wall, is an island: its faces belong to the space it is in.
//! The result is a B-rep like the one a STEP file gives, so it is cut into
//! triangles and meshed on its exact faces as any other model.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use mesh_step::Vec3;
use mesh_step::cad::{CadSurface, Frame, NurbsCurve, NurbsSurface};
use mesh_step::step::{StepBody, StepBrep, StepEdge, StepFace};

use crate::cap::across;
use crate::join::Origin;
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
    /// Its middle (metres), where it is known. Another part can cut one
    /// CAD edge into the rims of several openings; then it says which.
    pub centre: Option<Vec3>,
    /// The name of the space it leads into (`water`); empty for none.
    pub space: String,
}

impl Opening {
    /// The opening `name` round the CAD edges `edges`.
    pub fn new(name: impl Into<String>, role: Role, edges: Vec<usize>) -> Self {
        Self {
            name: name.into(),
            role,
            edges,
            out: None,
            extend: 0.0,
            centre: None,
            space: String::new(),
        }
    }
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
    /// The end of the filling of this gap between two parts
    /// ([`Part::gaps`]).
    Gap(usize),
}

/// A flow space, or several that do not touch.
#[derive(Clone, Debug)]
pub struct FlowSpace {
    /// One solid body per space, its faces looking out of the fluid, named
    /// as its openings say, else `fluid`, or `fluid_1`, `fluid_2` ...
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
    Leak(Box<Leak>),
    /// Two spaces that are named apart are one.
    Mixed(Box<Mixed>),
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
    /// The open gap the way leads through, if one is on it
    /// ([`Part::gaps`]), and its words.
    pub gap: Option<usize>,
    through: String,
}

/// A way from one named space into another.
#[derive(Clone, Debug, PartialEq)]
pub struct Mixed {
    /// The names of the two.
    pub names: [String; 2],
    /// An opening of each, by its place in the list.
    pub openings: [usize; 2],
    /// The open gap the way leads through, if one is on it
    /// ([`Part::gaps`]).
    pub gap: Option<usize>,
    /// Where on the way that is (metres).
    pub at: Vec3,
    /// The CAD faces along the way, by number.
    pub path: Vec<usize>,
    /// The gap in words.
    through: String,
}

impl std::fmt::Display for Mixed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let [a, b] = &self.names;
        write!(
            f,
            "{a} and {b} are one space: there is a way from the one to the other"
        )?;
        if self.gap.is_some() {
            write!(f, " through the gap {}; close that gap", self.through)
        } else {
            write!(
                f,
                " near {}; give their openings the same space, or check the parts there",
                place(self.at)
            )
        }
    }
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Other(s) => f.write_str(s),
            Self::Mixed(m) => m.fmt(f),
            Self::Leak(l) => {
                write!(f, "the space is not closed: ")?;
                if l.gap.is_some() {
                    return write!(
                        f,
                        "from inside one gets outside through the gap {}; close that gap, or keep it and mark its opening",
                        l.through
                    );
                }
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
    /// The rim one means by pointing at CAD edge `edge`, near `at` where
    /// that is known: the hole it runs round, whole, with the direction out
    /// of the part (FS-10).
    pub fn rim_at_edge(&self, edge: usize, at: Option<Vec3>) -> Result<Rim, String> {
        let mut pieces: Vec<usize> = self.edges_on(edge).collect();
        if pieces.is_empty() {
            return Err(self.no_edge(edge));
        }
        // of an edge that is cut, the piece that is meant
        if let Some(p) = at
            && pieces.len() > 1
        {
            let far = |&e: &usize| {
                let c = &self.brep.edges[e].curve;
                (c.closest(p).point - p).length()
            };
            pieces.sort_by(|a, b| far(a).total_cmp(&far(b)));
        }
        let mut why = String::new();
        for e in pieces {
            match self.rim_at(e) {
                Ok(rim) => return Ok(rim),
                Err(e) if why.is_empty() => why = e,
                Err(_) => {}
            }
        }
        Err(why)
    }

    /// [`Self::rim_at_edge`] of an edge by its number in the part's own
    /// B-rep.
    fn rim_at(&self, e: usize) -> Result<Rim, String> {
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
                "edge {} lies inside a wall (a seam of the CAD face): choose an edge at the end of the wall",
                self.cad_edges(&[e]).first().copied().unwrap_or(e)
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
        let sheet = (self.sheets.iter().copied()).find(|&f| self.origin[f] == Origin::Cad(face));
        if sheet.is_some() {
            return self
                .openings()
                .all
                .into_iter()
                .map(|o| o.rim)
                .find(|r| self.cap_face(r) == sheet)
                .ok_or_else(|| {
                    format!("the surface CAD face {face} is on closes no opening of the part")
                });
        }
        let groups: BTreeSet<usize> = (self.pieces_of_face(face)).map(|f| self.group[f]).collect();
        if groups.is_empty() {
            return Err(self.no_face(face));
        }
        let mut holes: Vec<(f64, Rim)> = self
            .loops
            .iter()
            .filter(|l| groups.contains(&l.group) && l.is_hole())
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

    /// The rim of the CAD edges `edges`, which must close, near `at` where
    /// that is known (FS-10).
    pub fn rim_of(
        &self,
        edges: &[usize],
        out: Option<Vec3>,
        at: Option<Vec3>,
    ) -> Result<Rim, String> {
        let on: Vec<usize> = edges.iter().flat_map(|&e| self.edges_on(e)).collect();
        let want = self.cad_edges(&on);
        // the holes with just these edges: one, unless other parts cut an
        // edge into the rims of several
        let mut known: Vec<Rim> = Vec::new();
        for e in edges.first().into_iter().flat_map(|&e| self.edges_on(e)) {
            if let Ok(rim) = self.rim_at(e)
                && rim.edges() == want
                && known.iter().all(|k| k.pieces() != rim.pieces())
            {
                known.push(rim);
            }
        }
        if let Some(p) = at {
            known.sort_by(|a, b| {
                let far = |r: &Rim| (r.centre - p).length();
                far(a).total_cmp(&far(b))
            });
        } else if known.len() > 1 {
            return Err(format!(
                "{} openings have these edges, because another part cuts them; say which by its middle",
                known.len()
            ));
        }
        if let Some(rim) = known.into_iter().next() {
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
            .solid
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
    /// holds one is turned round: "the flow is on this side". With names in
    /// `keep`, only the spaces called so. Openings of one space that name
    /// it differently are refused: what should be apart is not.
    pub fn flow_space(
        &self,
        openings: &[Opening],
        inside: &[usize],
        keep: &[String],
    ) -> Result<FlowSpace, Refusal> {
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
                .rim_of(&o.edges, o.out, o.centre)
                .map_err(|e| other(format!("opening {:?}: {e}", o.name)))?;
            for e in rim.pieces() {
                if let Some(k) = taken.insert(e, i) {
                    return Err(other(format!(
                        "the openings {:?} and {:?} share CAD edge {}",
                        openings[k].name,
                        o.name,
                        self.cad_edges(&[e]).first().copied().unwrap_or(e)
                    )));
                }
            }
            rims.push(rim);
        }
        let mut marked: Vec<usize> = Vec::new();
        for &f in inside {
            let before = marked.len();
            marked.extend(self.pieces_of_face(f));
            if marked.len() == before {
                return Err(other(format!(
                    "a CAD face is named as one the fluid touches, but {}",
                    self.no_face(f)
                )));
            }
        }
        let inside = &marked[..];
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
            return Err(Refusal::Leak(Box::new(self.leak(open, &rims))));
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
        self.check_spaces(openings, &spaces, &rims)?;
        if !inside.is_empty() {
            spaces.retain(|(room, _)| inside.iter().any(|&f| rooms.of[f] == *room));
            if spaces.is_empty() {
                return Err(other(
                    "no opening leads to the CAD face that is named as one the fluid touches",
                ));
            }
        }
        let mut spaces = self.named(openings, spaces);
        if !keep.is_empty() {
            let names: Vec<&str> = spaces.iter().map(|s| s.name.as_str()).collect();
            if let Some(k) = keep.iter().find(|k| !names.contains(&k.as_str())) {
                return Err(other(format!(
                    "there is no space called {k:?}; the openings lead into {}",
                    names.join(", ")
                )));
            }
            spaces.retain(|s| keep.contains(&s.name));
        }
        // an opening in another space would leave a hole in it
        for (i, r) in rims.iter().enumerate() {
            let [_, b] = self.both(r, &rooms);
            if let Some(s) = spaces.iter().find(|s| s.rooms[0] == b) {
                return Err(other(format!(
                    "the opening {:?} ends inside the space behind {:?}",
                    openings[i].name, openings[s.openings[0]].name
                )));
            }
        }
        // the caps of what is taken; of the others only the rim counts
        for (i, r) in rims.iter().enumerate() {
            if spaces.iter().any(|s| s.openings.contains(&i)) {
                self.check_cap(&openings[i], r).map_err(other)?;
            }
        }
        let all: Vec<&Rim> = rims.iter().collect();
        for s in &mut spaces {
            let floating = self.islands(&rooms, s.rooms[0], &all);
            s.rooms.extend(floating);
        }
        let built = Builder::new(self, openings, &rims)
            .build(&spaces, &rooms)
            .map_err(other)?;
        Ok(FlowSpace { rims, ..built })
    }

    /// Whether every space has one name and every name one space.
    fn check_spaces(
        &self,
        openings: &[Opening],
        spaces: &[(usize, Vec<usize>)],
        rims: &[Rim],
    ) -> Result<(), Refusal> {
        let mut of: BTreeMap<&str, usize> = BTreeMap::new();
        for (k, (_, mine)) in spaces.iter().enumerate() {
            let mut named = mine
                .iter()
                .copied()
                .filter(|&i| !openings[i].space.is_empty());
            let Some(first) = named.next() else { continue };
            let name = openings[first].space.as_str();
            if let Some(i) = named.find(|&i| openings[i].space != name) {
                return Err(Refusal::Mixed(Box::new(self.mixed(
                    openings,
                    [first, i],
                    rims,
                ))));
            }
            if let Some(o) = of.insert(name, k) {
                let there = (spaces[o].1.iter()).find(|&&i| openings[i].space == name);
                return Err(other(format!(
                    "the openings {:?} and {:?} both name the space {name:?}, but no way leads from one to the other: name two spaces, or mark the opening that is missing",
                    openings[there.copied().unwrap_or(first)].name,
                    openings[first].name
                )));
            }
        }
        Ok(())
    }

    /// The way between two openings of one space that name it differently.
    fn mixed(&self, openings: &[Opening], two: [usize; 2], rims: &[Rim]) -> Mixed {
        let beside = |i: usize| -> Vec<usize> {
            rims[i]
                .runs()
                .filter_map(|&r| self.beside(r, true))
                .collect()
        };
        let goal: BTreeSet<usize> = beside(two[1]).into_iter().collect();
        let path = self.way(beside(two[0]), &goal, rims);
        let faces = self.cad_faces_of(&path);
        let gap = self.gap_on(&faces);
        let at = gap
            .map(|g| self.gaps()[g].centre)
            .or_else(|| self.sharpest(&path))
            .unwrap_or(rims[two[1]].centre);
        Mixed {
            names: two.map(|i| openings[i].space.clone()),
            openings: two,
            gap,
            at,
            path: faces,
            through: gap.map_or_else(String::new, |g| self.gaps()[g].words()),
        }
    }

    /// The first open gap between two parts that the CAD faces `faces` run
    /// along.
    fn gap_on(&self, faces: &[usize]) -> Option<usize> {
        self.gaps()
            .iter()
            .position(|g| !g.is_filled() && g.faces.iter().flatten().any(|f| faces.contains(f)))
    }

    /// The spaces with their names: what their openings say, else `fluid`,
    /// or `fluid_1`, `fluid_2` ... where there are several.
    fn named(&self, openings: &[Opening], spaces: Vec<(usize, Vec<usize>)>) -> Vec<Behind> {
        let given: BTreeSet<&str> = openings.iter().map(|o| o.space.as_str()).collect();
        let several = spaces.len() > 1;
        let mut free = (1..)
            .map(|k| format!("fluid_{k}"))
            .filter(|n| !given.contains(n.as_str()));
        spaces
            .into_iter()
            .enumerate()
            .map(|(k, (room, mine))| {
                let own = mine
                    .iter()
                    .map(|&i| openings[i].space.clone())
                    .find(|n| !n.is_empty());
                let number = free.next().filter(|_| several);
                Behind {
                    name: own.or(number).unwrap_or_else(|| {
                        if several {
                            format!("fluid_{}", k + 1)
                        } else {
                            "fluid".into()
                        }
                    }),
                    rooms: vec![room],
                    openings: mine,
                }
            })
            .collect()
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
        let marked: BTreeSet<usize> = rims.iter().flat_map(Rim::pieces).collect();
        let found: Openings = self.openings();
        let missing: Vec<Rim> = found
            .all
            .into_iter()
            .map(|o| o.rim)
            .filter(|r| r.pieces().iter().all(|e| !marked.contains(e)))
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
        let path_faces = self.cad_faces_of(&path);
        // a hole between two parts is the end of the gap between them
        let gap = match holes.first() {
            None => self.gap_on(&path_faces),
            Some(h) => {
                let on: Vec<usize> = h.runs().filter_map(|&r| self.beside(r, true)).collect();
                let on = self.cad_faces_of(&on);
                self.gaps().iter().position(|g| {
                    !g.is_filled() && g.faces.iter().all(|s| s.iter().any(|f| on.contains(f)))
                })
            }
        };
        let at = (holes.first().map(|h| h.centre))
            .or_else(|| gap.map(|g| self.gaps()[g].centre))
            .or_else(|| self.sharpest(&path))
            .unwrap_or(rims[open[0]].centre);
        Leak {
            from: open,
            holes,
            at,
            path: path_faces,
            gap,
            through: gap.map_or_else(String::new, |g| self.gaps()[g].words()),
        }
    }

    /// The fewest faces from the inside of `rim` to its outside, over
    /// edges no rim runs.
    fn way_out(&self, rim: &Rim, rims: &[Rim]) -> Vec<usize> {
        let start: Vec<usize> = rim.runs().filter_map(|&r| self.beside(r, true)).collect();
        let goal: BTreeSet<usize> = rim.runs().filter_map(|&r| self.beside(r, false)).collect();
        self.way(start, &goal, rims)
    }

    /// The fewest faces from one of `start` to one of `goal`, over edges no
    /// rim runs.
    fn way(&self, start: Vec<usize>, goal: &BTreeSet<usize>, rims: &[Rim]) -> Vec<usize> {
        let cut: BTreeSet<usize> = rims.iter().flat_map(Rim::pieces).collect();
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
        // the faces beside the rim may touch it, the others may not
        let level = rim.uneven <= self.tol;
        for &f in &self.solid {
            if level
                && let CadSurface::Plane { frame } = &self.brep.faces[f].surface
                && frame.z.cross(rim.out).length() < 1e-6
                && (frame.origin - rim.centre).dot(rim.out).abs() <= self.tol
                && rim.runs().any(|&r| self.beside(r, true) == Some(f))
            {
                return Err(format!(
                    "opening {:?}: its rim runs round the outside of the end face ({}); choose the edge of the hole in it",
                    o.name,
                    self.face_words(f)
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
        for (centre, what) in planes {
            if let Some((f, x)) = self.through(rim, centre) {
                return Err(format!(
                    "opening {:?}: the part itself ({}) passes through {what} at {}",
                    o.name,
                    self.face_words(f),
                    place(x)
                ));
            }
        }
        Ok(())
    }

    /// Where a face of the part passes through the plane at `centre` within
    /// the outline of the flat rim `rim`.
    pub(crate) fn through(&self, rim: &Rim, centre: Vec3) -> Option<(usize, Vec3)> {
        let outline = self.round(&rim.loops[0]);
        let on: BTreeSet<usize> = rim.loops.iter().flat_map(|l| self.round(l)).collect();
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
                let (dp, dq) = ((p - centre).dot(rim.out), (q - centre).dot(rim.out));
                if (dp > 0.0) == (dq > 0.0) || dp.abs().min(dq.abs()) <= self.tol {
                    continue;
                }
                let x = p + (q - p) * (dp / (dp - dq));
                let x = x - rim.out * (x - rim.centre).dot(rim.out);
                if self.within(&outline, rim.out, x) && !self.in_island(rim, x) {
                    return Some((f, x));
                }
            }
        }
        None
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

/// A space that is taken.
struct Behind {
    name: String,
    /// Its room, and those of the parts that float in it.
    rooms: Vec<usize>,
    /// Its openings, by their place in the list.
    openings: Vec<usize>,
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

    fn build(mut self, spaces: &[Behind], rooms: &Rooms) -> Result<FlowSpace, String> {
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
        for (k, space) in spaces.iter().enumerate() {
            let mut shells = Vec::with_capacity(space.rooms.len());
            for &room in &space.rooms {
                let mut shell = Vec::new();
                for &f in &self.part.solid {
                    if rooms.of[f] == room {
                        shell.push(self.wall(f, k, &split)?);
                    }
                }
                shells.push(shell);
            }
            for &i in &space.openings {
                shells[0].extend(self.duct_and_cap(i, k, &split)?);
            }
            self.out.bodies.push(StepBody {
                part: self.part.name().to_string(),
                name: space.name.clone(),
                solid: true,
                faces: shells.concat(),
                shells,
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
            openings: spaces.iter().map(|s| s.openings.clone()).collect(),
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
        let source = match self.part.origin[f] {
            Origin::Cad(c) => Source::Cad(c),
            Origin::Gap(k) => Source::Gap(k),
        };
        Ok(self.push_face(face, source))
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
