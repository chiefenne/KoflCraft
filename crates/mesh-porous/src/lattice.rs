//! A zone ready to be evaluated (PS-07, PS-10, PS-23, PS-24, PS-27): its
//! phases found for the region it fills, its graded wall, and a report on
//! what the grading gives there. A zone without a grading takes the plain
//! way through its generator and costs nothing more.

use std::f64::consts::TAU;

use serde::Serialize;

use crate::body::{Point, sub};
use crate::dual::Dual;
use crate::file::{Generator, Issue, Zone, issue};
use crate::grade::{Combine, D_HOUSING, MAX_DISTANCES, Vars, profile_of};
use crate::honeycomb::Honeycomb;
use crate::housing::{Baked, Housed, Shell, in_parallel};
use crate::phase::{How, Phase, Phases, Region};
use crate::tpms::{Form, Tpms};

/// Places the report looks at along the region's longest side.
const LOOKS: usize = 48;
/// By how much a cell may miss the size asked for before it is a problem.
const MISS: f64 = 0.5;

/// A value and where it is, in file coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Extreme {
    pub value: f64,
    pub at: Point,
}

/// The smallest and the largest value.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Span {
    pub min: Extreme,
    pub max: Extreme,
}

impl Span {
    fn add(slot: &mut Option<Self>, value: f64, at: Point) {
        let e = Extreme { value, at };
        match slot {
            None => *slot = Some(Self { min: e, max: e }),
            Some(s) => {
                if value < s.min.value {
                    s.min = e;
                }
                if value > s.max.value {
                    s.max = e;
                }
            }
        }
    }
}

/// Where a cell is farthest from the size asked for.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Miss {
    /// 0 x (or r), 1 y (or round the axis), 2 z.
    pub axis: usize,
    pub asked: f64,
    pub got: f64,
    pub at: Point,
}

/// What a grading gives over the region a zone fills (PS-08, PS-27).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct GradeReport {
    /// What is not as it should be, each with a place.
    pub problems: Vec<String>,
    /// Wall thickness; for a network by how much its struts grow.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub thickness: Option<Span>,
    /// Cell size along x (or r), y (or round the axis) and z.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_x: Option<Span>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_y: Option<Span>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_z: Option<Span>,
    /// Sizes by formula: a size that changes across the cells cannot be
    /// met everywhere without bending or tearing them.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub farthest_from_asked: Option<Miss>,
}

/// The structure at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Walls {
    /// The solid field, below zero in the walls.
    pub solid: f64,
    /// Above zero in passage a, below in b.
    pub side: f64,
    /// By how much the wall (a network's struts) is thicker here than the
    /// generator's own.
    pub grown: f64,
    /// Honeycombs: the middle of the channel's cell, in the lattice
    /// frame, half the channel's width and its wall.
    pub channel: Option<(Point, f64, f64)>,
}

/// A zone with its phases for the region it fills.
#[derive(Clone, Debug, PartialEq)]
pub struct Lattice {
    pub zone: Zone,
    pub region: Region,
    pub phases: Phases,
    /// The steepness of the first and the second type of a blend.
    pub(crate) steep: [f64; 2],
    /// The step the blend's weight is differenced with.
    pub(crate) step: f64,
    /// `None` for a plain zone.
    pub report: Option<GradeReport>,
}

impl Lattice {
    /// A zone over a region of its own frame, without a housing.
    pub fn alone(zone: &Zone, region: Region) -> Result<Self, Issue> {
        Self::alone_after(None, zone, region)
    }

    fn alone_after(before: Option<&Self>, zone: &Zone, region: Region) -> Result<Self, Issue> {
        if zone.grade.as_ref().is_some_and(|g| g.needs_housing()) {
            return Err(issue(
                format!("zone \"{}\"", zone.name),
                "its grading follows d_housing, so it needs its housing",
            ));
        }
        let mut out = Self::new(before, zone, region, None)?;
        if !zone.is_plain() {
            out.report = Some(out.look(None, &|_| true));
        }
        Ok(out)
    }

    /// A piece of `cells` cells (of the size the generator has) along
    /// each axis from the lattice's origin; round an axis `cells[0]` cells
    /// to every side of it. `length` is a honeycomb's along z.
    pub fn piece(zone: &Zone, cells: [usize; 3], length: Option<f64>) -> Result<Self, Issue> {
        Self::piece_after(None, zone, cells, length)
    }

    /// [`Lattice::piece`] after a change: the phases of the lattice
    /// `before` stay where the change leaves the cells as they are, since
    /// solving them is most of the work.
    pub fn piece_after(
        before: Option<&Self>,
        zone: &Zone,
        cells: [usize; 3],
        length: Option<f64>,
    ) -> Result<Self, Issue> {
        let period = zone.generator.period();
        let longest = period.iter().flatten().fold(0.0f64, |a, &b| a.max(b));
        let mut region = Region {
            lo: [0.0; 3],
            hi: [0, 1, 2].map(|a| match period[a] {
                Some(p) => p * cells[a] as f64,
                None => length.unwrap_or(longest),
            }),
        };
        if zone.around.is_some() {
            let r = region.hi[0];
            region.lo = [-r, -r, 0.0];
            region.hi[1] = r;
        }
        Self::alone_after(before, zone, region)
    }

    /// A zone in its housing.
    pub fn in_housing(zone: &Zone, shell: &Shell) -> Result<Self, Issue> {
        Self::in_housing_after(None, zone, shell)
    }

    /// [`Lattice::in_housing`] after a change, as
    /// [`Lattice::piece_after`].
    pub fn in_housing_after(
        before: Option<&Self>,
        zone: &Zone,
        shell: &Shell,
    ) -> Result<Self, Issue> {
        let (lo, hi) = shell.body.bounds();
        let grown = shell.housing.wall;
        let mut region = Region {
            lo: [f64::INFINITY; 3],
            hi: [f64::NEG_INFINITY; 3],
        };
        for c in 0..8 {
            let p = [0, 1, 2].map(|k| if c >> k & 1 == 1 { hi[k] } else { lo[k] });
            let q = zone.frame.to_local(p);
            for k in 0..3 {
                region.lo[k] = region.lo[k].min(q[k] - grown);
                region.hi[k] = region.hi[k].max(q[k] + grown);
            }
        }
        let mut out = Self::new(before, zone, region, Some(&shell.baked))?;
        if !zone.is_plain() {
            let housed = Housed {
                zone: &out.zone,
                lattice: &out,
                shell,
            };
            let inside = |p: Point| {
                let s = shell.baked.sample(p);
                housed.flow(p, &s) < 0.0 && housed.room(p, &s) < 0.0
            };
            let report = out.look(Some(&shell.baked), &inside);
            out.report = Some(report);
        }
        Ok(out)
    }

    /// Whether `zone` over `region` has the same cells, whatever else is
    /// different.
    fn has_cells_of(&self, zone: &Zone, region: &Region) -> bool {
        let cells = |z: &Zone| (z.around, z.frame, z.generator.period());
        let (Some(a), Some(b)) = (&self.zone.grade, &zone.grade) else {
            return false;
        };
        // The housing may be another one.
        let moves = b.cell.as_ref().is_some_and(|c| {
            let mut formulas = c.formulas.iter().flatten();
            formulas.any(|f| f.uses(D_HOUSING))
        });
        !moves
            && self.region == *region
            && cells(&self.zone) == cells(zone)
            && a.cell == b.cell
            && a.distances == b.distances
    }

    fn new(
        before: Option<&Self>,
        zone: &Zone,
        region: Region,
        housing: Option<&Baked>,
    ) -> Result<Self, Issue> {
        let period = zone.generator.period().map(|p| p.unwrap_or(1.0));
        let shortest = period.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let mut out = Self {
            zone: zone.clone(),
            region,
            phases: Phases::even(period, zone.around),
            steep: [1.0; 2],
            step: 0.01 * shortest,
            report: None,
        };
        let Some(g) = &zone.grade else {
            return Ok(out);
        };
        if let (Some(b), Generator::Tpms(t)) = (&g.blend, &zone.generator) {
            out.steep = [t.steepness(), b.tpms.steepness()].map(|s| s.max(1e-9));
        }
        let Some(c) = &g.cell else {
            return Ok(out);
        };
        if let Some(b) = before.filter(|b| b.has_cells_of(zone, &region)) {
            out.phases = b.phases.clone();
            return Ok(out);
        }
        let round = zone.around.is_some();
        let profile = |a: usize| profile_of(a, round).unwrap_or(1);
        if c.has_formula() {
            let sizes = |q: Point| {
                let vars = out.vars(q, housing);
                [0, 1, 2].map(|a| match profile_of(a, round) {
                    Some(p) => c.size(period[a], a, p, &vars),
                    None => period[a],
                })
            };
            let solved = Phases::solved(period, zone.around, &region, &sizes);
            out.phases = solved.map_err(|q| {
                let p = zone.frame.to_world(q).map(|x| format!("{x:.3}"));
                issue(
                    format!("zone \"{}\".grade.cell", zone.name),
                    format!(
                        "gives no cell size above zero near [{}]: {:?}",
                        p.join(", "),
                        sizes(q)
                    ),
                )
            })?;
        } else {
            let graded =
                [0, 1, 2].map(|a| profile_of(a, round).is_some_and(|p| c.profiles[p].is_some()));
            out.phases = Phases::tables(period, zone.around, &region, graded, &|a, v| {
                c.along(period[a], profile(a), v)
            });
        }
        Ok(out)
    }

    /// The variables of the formulas at a point of the lattice frame.
    fn vars(&self, q: Point, housing: Option<&Baked>) -> Vars {
        let mut v = [Dual::constant(0.0); D_HOUSING + 1 + MAX_DISTANCES];
        let r = q[0].hypot(q[1]);
        for (v, x) in v.iter_mut().zip([q[0], q[1], q[2], r]) {
            v.v = x;
        }
        let Some(g) = &self.zone.grade else {
            return Vars(v);
        };
        if let (true, Some(b)) = (g.needs_housing(), housing) {
            v[D_HOUSING].v = b.sample(self.zone.frame.to_world(q)).wall.max(0.0);
        }
        for (i, d) in g.distances.iter().enumerate().take(MAX_DISTANCES) {
            if g.uses(D_HOUSING + 1 + i) {
                v[D_HOUSING + 1 + i].v = d.at(q);
            }
        }
        Vars(v)
    }

    /// The generator's own wall; `None` for a network and a surface.
    pub fn wall(&self) -> Option<f64> {
        match &self.zone.generator {
            Generator::Tpms(t) => match t.form {
                Form::Sheet { wall } => Some(wall),
                _ => None,
            },
            Generator::Honeycomb(h) => Some(h.wall),
        }
    }

    /// By how much the wall is thicker at a point than the generator's.
    pub fn grown(&self, q: Point, housing: Option<&Baked>) -> f64 {
        match self.zone.grade.as_ref().and_then(|g| g.thickness.as_ref()) {
            Some(c) => {
                let own = self.wall().unwrap_or(0.0);
                c.value(own, &self.vars(q, housing)) - own
            }
            None => 0.0,
        }
    }

    /// How much of the blend's second type is at a point, 0 to 1.
    pub fn weight(&self, q: Point, housing: Option<&Baked>) -> f64 {
        match self.zone.grade.as_ref().and_then(|g| g.blend.as_ref()) {
            Some(b) => {
                let start = match b.weight.combine {
                    Combine::Product => 1.0,
                    Combine::Sum => 0.0,
                };
                b.weight
                    .value(start, &self.vars(q, housing))
                    .clamp(0.0, 1.0)
            }
            None => 0.0,
        }
    }

    /// The solid field at a point of the lattice frame, below zero in the
    /// walls. `housing` is the housing's grid, for gradings that follow
    /// the distance to it.
    pub fn solid(&self, q: Point, housing: Option<&Baked>) -> f64 {
        self.walls(q, housing).solid
    }

    pub fn walls(&self, q: Point, housing: Option<&Baked>) -> Walls {
        match &self.zone.generator {
            Generator::Tpms(t) => {
                if self.zone.is_plain() {
                    let (solid, side) = t.solid_and_side(q);
                    return Walls {
                        solid,
                        side,
                        grown: 0.0,
                        channel: None,
                    };
                }
                self.tpms(t, q, housing)
            }
            Generator::Honeycomb(h) => self.honeycomb(h, q, housing),
        }
    }

    fn tpms(&self, t: &Tpms, q: Point, housing: Option<&Baked>) -> Walls {
        let phase = self.phases.at(q);
        let level = |t: &Tpms| match t.form {
            Form::Network { level } => level,
            _ => 0.0,
        };
        let one = |t: &Tpms, steep: f64| {
            let f = t.function(phase.at);
            let d = f.d.map(|d| d / steep);
            let grad = [0, 1, 2].map(|k| (0..3).map(|a| d[a] * phase.grad[a][k]).sum::<f64>());
            ((f.v - level(t)) / steep, grad)
        };
        let blend = self.zone.grade.as_ref().and_then(|g| g.blend.as_ref());
        let (value, grad) = match blend {
            None => one(t, 1.0),
            Some(b) => {
                let w = self.weight(q, housing);
                let (f0, g0) = one(t, self.steep[0]);
                let (f1, g1) = one(&b.tpms, self.steep[1]);
                let grad = [0, 1, 2].map(|k| {
                    let (mut a, mut b) = (q, q);
                    a[k] += self.step;
                    b[k] -= self.step;
                    let change = self.weight(a, housing) - self.weight(b, housing);
                    (1.0 - w) * g0[k] + w * g1[k] + (f1 - f0) * change / (2.0 * self.step)
                });
                ((1.0 - w) * f0 + w * f1, grad)
            }
        };
        let g = grad.iter().map(|g| g * g).sum::<f64>().sqrt();
        let side = value / g.max(t.floor());
        let grown = self.grown(q, housing);
        let solid = match t.form {
            Form::Sheet { wall } => side.abs() - 0.5 * (wall + grown),
            Form::Network { .. } => side - 0.5 * grown,
            Form::Surface => side,
        };
        Walls {
            solid,
            side,
            grown,
            channel: None,
        }
    }

    /// The place in the plane of a honeycomb's cells, in the lengths of
    /// its even lattice, and how it changes in space.
    fn across(&self, h: &Honeycomb, phase: &Phase) -> ([f64; 2], [Point; 2]) {
        let scale = h.period().map(|p| p / TAU);
        (
            [0, 1].map(|a| phase.at[a] * scale[a]),
            [0, 1].map(|a| phase.grad[a].map(|g| g * scale[a])),
        )
    }

    fn honeycomb(&self, h: &Honeycomb, q: Point, housing: Option<&Baked>) -> Walls {
        if self.zone.is_plain() {
            let (c, b) = h.cell_of([q[0], q[1]]);
            let half = h.channel_apothem();
            return Walls {
                solid: h.solid(q),
                side: if b { -half } else { h.wall },
                grown: 0.0,
                channel: Some(([c[0], c[1], q[2]], half, h.wall)),
            };
        }
        let phase = self.phases.at(q);
        let (u, j) = self.across(h, &phase);
        let (local, down) = h.fold(u);
        let (c, b) = h.cell_of(u);
        let centre = self.centre(h, q, c, (local, j));
        // A channel's wall has one thickness round it, so its sides stay
        // flat: that at the middle of its cell.
        let grown = self.grown(centre, housing);
        let wall = h.wall + grown;
        let (solid, half) = h.channel(local, down, lie(&j).0, wall);
        Walls {
            solid,
            side: if b { -half } else { wall },
            grown,
            channel: Some((centre, half, wall)),
        }
    }

    /// The middle of the cell round `c` in the plane of the cells through
    /// `q`: a few of Newton's steps from there.
    fn centre(&self, h: &Honeycomb, q: Point, c: [f64; 2], first: ([f64; 2], [Point; 2])) -> Point {
        let mut at = q;
        let (mut off, mut j) = first;
        for step in 0..3 {
            if step > 0 {
                let (u, now) = self.across(h, &self.phases.at(at));
                off = [u[0] - c[0], u[1] - c[1]];
                if let Some(n) = self.zone.around {
                    let all = f64::from(n) * h.period()[1];
                    off[1] -= all * (off[1] / all).round();
                }
                j = now;
            }
            // The shortest way that changes the place by `off`.
            let (_, g) = lie(&j);
            let det = g[0] * g[2] - g[1] * g[1];
            let l = [
                (g[2] * off[0] - g[1] * off[1]) / det,
                (g[0] * off[1] - g[1] * off[0]) / det,
            ];
            at = [0, 1, 2].map(|k| at[k] - l[0] * j[0][k] - l[1] * j[1][k]);
        }
        at
    }

    /// The cell sizes at a point: 2π over the phases' gradients.
    pub fn cells(&self, q: Point) -> [f64; 3] {
        self.phases
            .at(q)
            .grad
            .map(|g| TAU / g.iter().map(|g| g * g).sum::<f64>().sqrt().max(1e-300))
    }

    /// The shortest cell in the region, which sets how fine a grid has to
    /// be, and the thinnest wall there. Cells round an axis get narrower
    /// than any wall towards it: those below half the widest do not count.
    pub fn finest(&self) -> (f64, Option<f64>) {
        let period = self.zone.generator.period();
        let mut short = period
            .iter()
            .flatten()
            .fold(f64::INFINITY, |a, &b| a.min(b));
        let mut wall = self.wall();
        if let Some(r) = &self.report {
            let round = self.zone.around.map(|_| 0.5);
            let cells = [(r.cell_x, None), (r.cell_y, round), (r.cell_z, None)];
            let least = cells
                .iter()
                .filter_map(|(s, share)| {
                    s.map(|s| s.min.value.max(share.unwrap_or(0.0) * s.max.value))
                })
                .fold(f64::INFINITY, f64::min);
            if least.is_finite() {
                short = least;
            }
            if let (Some(_), Some(t)) = (wall, r.thickness) {
                wall = Some(t.min.value.max(0.0));
            }
        }
        (short, wall)
    }

    /// Whether anything of a honeycomb changes along its channels.
    pub(crate) fn changes_along_z(&self) -> bool {
        let Some(g) = &self.zone.grade else {
            return false;
        };
        [&g.thickness, &g.cell]
            .iter()
            .filter_map(|c| c.as_ref())
            .any(|c| c.profiles[2].is_some() || c.has_formula())
    }

    /// Look at the walls and cells over the region, where `inside` says
    /// so (of points in file coordinates).
    fn look(
        &self,
        housing: Option<&Baked>,
        inside: &(dyn Fn(Point) -> bool + Sync),
    ) -> GradeReport {
        #[derive(Clone, Copy, Default)]
        struct Look {
            at: Point,
            wall: f64,
            cells: [f64; 3],
            asked: [f64; 3],
            half: f64,
        }
        let size = sub(self.region.hi, self.region.lo);
        let step = size.iter().fold(0.0f64, |a, &b| a.max(b)) / LOOKS as f64;
        let n = size.map(|s| ((s / step).round() as usize).max(4));
        let period = self.zone.generator.period();
        let round = self.zone.around.is_some();
        let graded = self.zone.grade.as_ref().and_then(|g| g.cell.as_ref());
        let solved = matches!(self.phases.how, How::Solved(_));
        let mut looks: Vec<Option<Look>> = vec![None; n.iter().product()];
        in_parallel(&mut looks, |m, slot| {
            let ijk = [m % n[0], m / n[0] % n[1], m / n[0] / n[1]];
            let q = [0, 1, 2]
                .map(|k| self.region.lo[k] + (ijk[k] as f64 + 0.5) / n[k] as f64 * size[k]);
            let at = self.zone.frame.to_world(q);
            if !inside(at) {
                return;
            }
            let cells = self.cells(q);
            let mut asked = cells;
            if let (true, Some(c)) = (solved, graded) {
                let vars = self.vars(q, housing);
                for a in 0..3 {
                    if let (Some(p), Some(own)) = (profile_of(a, round), period[a]) {
                        asked[a] = c.size(own, a, p, &vars);
                    }
                }
            }
            let half = match &self.zone.generator {
                Generator::Honeycomb(_) => self.walls(q, housing).channel.map_or(0.0, |c| c.1),
                Generator::Tpms(_) => 0.0,
            };
            *slot = Some(Look {
                at,
                wall: self.wall().unwrap_or(0.0) + self.grown(q, housing),
                cells,
                asked,
                half,
            });
        });
        let looks: Vec<Look> = looks.into_iter().flatten().collect();
        let mut out = GradeReport::default();
        let mut cell = [None; 3];
        let grows = !matches!(&self.zone.generator, Generator::Tpms(t) if t.form == Form::Surface);
        for l in &looks {
            if grows {
                Span::add(&mut out.thickness, l.wall, l.at);
            }
            for a in 0..3 {
                if period[a].is_none() {
                    continue;
                }
                Span::add(&mut cell[a], l.cells[a], l.at);
                let miss = |got: f64, asked: f64| (got / asked).ln().abs();
                let worst = out
                    .farthest_from_asked
                    .map_or(1e-3, |m| miss(m.got, m.asked));
                if solved && miss(l.cells[a], l.asked[a]) > worst {
                    out.farthest_from_asked = Some(Miss {
                        axis: a,
                        asked: l.asked[a],
                        got: l.cells[a],
                        at: l.at,
                    });
                }
            }
        }
        [out.cell_x, out.cell_y, out.cell_z] = cell;
        // Each problem once: how much of the part it takes, and its worst
        // place.
        let mut tell = |bad: &dyn Fn(&Look) -> Option<f64>, what: &dyn Fn(&Look) -> String| {
            let found: Vec<(f64, &Look)> = looks
                .iter()
                .filter_map(|l| bad(l).map(|b| (b, l)))
                .collect();
            if let Some((_, l)) = found.iter().max_by(|a, b| a.0.total_cmp(&b.0)) {
                let share = 100.0 * found.len() as f64 / looks.len() as f64;
                let at = l.at.map(|x| format!("{x:.3}")).join(", ");
                out.problems.push(format!(
                    "{} near [{at}]; so in {share:.1} % of the structure",
                    what(l)
                ));
            }
        };
        let sheet = matches!(&self.zone.generator, Generator::Tpms(t) if matches!(t.form, Form::Sheet { .. }));
        let comb = match &self.zone.generator {
            Generator::Honeycomb(h) => Some(h.fillet),
            Generator::Tpms(_) => None,
        };
        let short = |l: &Look| l.cells.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        if sheet || comb.is_some() {
            tell(
                &|l| (l.wall <= 0.0 || l.wall.is_nan()).then_some(-l.wall),
                &|l| format!("the wall is gone ({:.4})", l.wall),
            );
        } else if grows {
            tell(&|l| (!l.wall.is_finite()).then_some(0.0), &|_| {
                "the struts' growth is not a number".into()
            });
        }
        if sheet {
            tell(
                &|l| (l.wall >= 0.5 * short(l)).then(|| l.wall / short(l)),
                &|l| {
                    format!(
                        "the wall ({:.4}) is half the cell ({:.4}) or more, so passages close",
                        l.wall,
                        short(l)
                    )
                },
            );
        }
        if let Some(fillet) = comb {
            tell(&|l| (l.half <= 0.0).then_some(-l.half), &|l| {
                format!("the wall ({:.4}) fills the cell, so channels close", l.wall)
            });
            tell(
                &|l| (l.half > 0.0 && fillet >= l.half).then_some(fillet - l.half),
                &|l| {
                    format!(
                        "the fillet ({fillet:.4}) does not fit channels of half width {:.4} and is made smaller",
                        l.half
                    )
                },
            );
        }
        if solved {
            let far = |l: &Look| {
                (0..3)
                    .map(|a| (l.cells[a] / l.asked[a]).ln().abs())
                    .fold(0.0, f64::max)
            };
            tell(&|l| (far(l) > (1.0 + MISS).ln()).then(|| far(l)), &|l| {
                let a = (0..3)
                    .max_by(|a, b| {
                        let m = |a: usize| (l.cells[a] / l.asked[a]).ln().abs();
                        m(*a).total_cmp(&m(*b))
                    })
                    .unwrap_or(0);
                format!(
                    "a cell is {:.4} along {} where {:.4} is asked: the size changes too fast across the cells",
                    l.cells[a],
                    axis_name(a, round),
                    l.asked[a]
                )
            });
        }
        out
    }
}

/// What the cell size of axis `a` is measured along.
pub fn axis_name(a: usize, round: bool) -> &'static str {
    match (a, round) {
        (0, false) => "x",
        (0, true) => "r",
        (1, false) => "y",
        (1, true) => "the round",
        _ => "z",
    }
}

/// How a cell lies in space from the gradients of its two lengths: the
/// lower triangle `[a, b, c]` with `[[a, 0], [b, c]]` times its transpose
/// the matrix of their products, and that matrix `[xx, xy, yy]`.
fn lie(j: &[Point; 2]) -> ([f64; 3], [f64; 3]) {
    let dot = |a: &Point, b: &Point| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let g = [dot(&j[0], &j[0]), dot(&j[0], &j[1]), dot(&j[1], &j[1])];
    let a = g[0].sqrt();
    let b = g[1] / a;
    ([a, b, (g[2] - b * b).max(1e-300).sqrt()], g)
}
