//! Healing: the repairs of [`crate::repair`] in a safe order, with a log
//! (HEAL-13, HEAL-14). MurmelCraft's Heal step and `kofl`'s `heal.repair`
//! and `kofl mesh` run the same code, so a surface comes out the same
//! whichever program heals it.
//!
//! [`Healing`] holds the surface while it is healed, says of every
//! triangle where it came from, and writes down each repair
//! ([`HealLog`]). [`Healing::safe`] does what cannot change the shape:
//! joins points closer than the tolerance, removes duplicates and
//! triangles without area, turns shells outward. [`Healing::all`] goes on
//! with what the checks propose by default: removes fins and small loose
//! pieces, fills holes, cuts crossings. [`Healing::apply`] does one chosen
//! repair on chosen items.

use crate::arrange::{IntersectionFix, repair_intersections};
use crate::heal::{Fill, HealError, HealItem, HealKind, HealOptions, HealReport, Repair, check};
use crate::repair::{
    RepairError, Repaired, fill_hole, flatten, flip, orient_outward, remove, remove_flat,
    split_non_manifold, weld,
};
use crate::stored::{HealLog, HealLogEntry};
use crate::surface::{NONE, Point};
use std::collections::HashMap;
use std::fmt;

/// Where a triangle of a healed surface came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TriangleSource {
    /// A triangle of the input (or a part of it, where it was cut).
    Input(u32),
    /// The flat cap of a hole: opening 0, 1, ... in the order they were
    /// closed. An opening is a patch of its own.
    Opening(u32),
    /// Made to close a gap in the surface around it.
    Filled,
}

/// Why a repair was not done.
#[derive(Clone, Debug, PartialEq)]
pub enum HealingError {
    Repair(RepairError),
    /// The check of this surface lists no item of this number.
    NoItem(u32),
    /// The items are of more than one kind.
    MixedKinds,
    /// The item's points must be joined first.
    JoinPointsFirst,
    /// This repair does not mend this kind of item.
    NotFor {
        kind: HealKind,
        repair: Repair,
    },
}

impl fmt::Display for HealingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Repair(e) => write!(f, "{e}"),
            Self::NoItem(n) => write!(f, "the check of this surface has no item {n}"),
            Self::MixedKinds => write!(f, "one repair takes items of one kind"),
            Self::JoinPointsFirst => write!(
                f,
                "points of this item lie almost on each other: join the near points first, then check again"
            ),
            Self::NotFor { kind, repair } => match repair {
                Repair::ByHand => write!(
                    f,
                    "{} has no automatic repair: mend it in the CAD model",
                    kind.code()
                ),
                _ => write!(f, "this repair does not mend {}", kind.code()),
            },
        }
    }
}

impl std::error::Error for HealingError {}

impl From<RepairError> for HealingError {
    fn from(e: RepairError) -> Self {
        Self::Repair(e)
    }
}

impl From<HealError> for HealingError {
    fn from(e: HealError) -> Self {
        Self::Repair(RepairError::Check(e))
    }
}

impl HealItem {
    /// The repairs a person can choose from, the default first.
    pub fn choices(&self) -> Vec<Repair> {
        let more: &[Repair] = match self.kind {
            HealKind::Hole => &[
                Repair::FillHole { fill: Fill::Flat },
                Repair::FillHole { fill: Fill::Smooth },
            ],
            HealKind::Fin => &[Repair::RemoveFin, Repair::SplitNonManifold],
            HealKind::LoosePiece => &[Repair::RemovePieces, Repair::Keep],
            HealKind::NearPoints
            | HealKind::ZeroArea
            | HealKind::Needles
            | HealKind::SelfIntersection
            | HealKind::AlmostPlanar => &[Repair::Keep],
            _ => &[],
        };
        let mut out = vec![self.default_option];
        out.extend(more.iter().filter(|r| **r != self.default_option));
        out
    }
}

/// A surface while it is healed.
#[derive(Clone, Debug)]
pub struct Healing {
    pub points: Vec<Point>,
    pub triangles: Vec<[u32; 3]>,
    /// Where each triangle came from.
    pub source: Vec<TriangleSource>,
    /// The repairs done so far.
    pub log: HealLog,
    openings: u32,
    /// Points were taken apart on purpose: they are not joined again.
    split: bool,
    /// A repair was done: the triangles are no longer the input's.
    changed: bool,
}

impl Healing {
    /// Starts on a triangle soup. Corners on the same coordinates become
    /// one point (as every STL needs); nothing else changes.
    pub fn new(points: &[Point], triangles: &[[u32; 3]]) -> Result<Self, HealingError> {
        if points.len() >= NONE as usize || triangles.len() >= NONE as usize / 3 {
            return Err(HealError::TooLarge.into());
        }
        if let Some(point) = points.iter().position(|p| p.iter().any(|c| !c.is_finite())) {
            return Err(HealError::NotFinite { point }.into());
        }
        if let Some(triangle) = triangles
            .iter()
            .position(|t| t.iter().any(|&v| v as usize >= points.len()))
        {
            return Err(HealError::PointIndex { triangle }.into());
        }
        let mut rep: Vec<u32> = (0..points.len() as u32).collect();
        let mut first: HashMap<[u64; 3], u32> = HashMap::with_capacity(points.len());
        for (i, p) in points.iter().enumerate() {
            // -0 and 0 are one place
            let key = p.map(|c| if c == 0.0 { 0 } else { c.to_bits() });
            rep[i] = *first.entry(key).or_insert(i as u32);
        }
        let mut new = vec![NONE; points.len()];
        let mut kept = Vec::with_capacity(first.len());
        let mut soup = Vec::with_capacity(triangles.len());
        for t in triangles {
            soup.push(t.map(|v| {
                let r = rep[v as usize] as usize;
                if new[r] == NONE {
                    new[r] = kept.len() as u32;
                    kept.push(points[r]);
                }
                new[r]
            }));
        }
        Ok(Self {
            points: kept,
            source: (0..soup.len() as u32).map(TriangleSource::Input).collect(),
            triangles: soup,
            log: HealLog::default(),
            openings: 0,
            split: false,
            changed: false,
        })
    }

    /// The openings closed with a flat cap so far.
    pub fn openings(&self) -> u32 {
        self.openings
    }

    fn options<'a>(&self, options: &HealOptions<'a>) -> HealOptions<'a> {
        HealOptions {
            weld: options.weld && !self.split,
            // these are numbered as the input's triangles
            patches: if self.changed { None } else { options.patches },
            cad_faces: None,
            ..*options
        }
    }

    /// What is wrong with the surface now. `patches` of the options holds
    /// only until the first repair: give them with [`Self::check_with`].
    pub fn check(&self, options: &HealOptions<'_>) -> Result<HealReport, HealingError> {
        Ok(check(
            &self.points,
            &self.triangles,
            &self.options(options),
        )?)
    }

    /// [`Self::check`] with the patch of each present triangle, for the
    /// almost flat patches.
    pub fn check_with(
        &self,
        patches: &[i32],
        options: &HealOptions<'_>,
    ) -> Result<HealReport, HealingError> {
        Ok(check(
            &self.points,
            &self.triangles,
            &HealOptions {
                patches: Some(patches),
                ..self.options(options)
            },
        )?)
    }

    /// The patch of every triangle, from the patches of the input's:
    /// opening `k` is patch `first_opening + k`, and a filled triangle
    /// takes the patch of its neighbours.
    pub fn patches(&self, input: &[u32], first_opening: u32) -> Vec<u32> {
        let mut out: Vec<u32> = self
            .source
            .iter()
            .map(|s| match s {
                TriangleSource::Input(t) => input.get(*t as usize).copied().unwrap_or(0),
                TriangleSource::Opening(k) => first_opening + k,
                TriangleSource::Filled => NONE,
            })
            .collect();
        if !out.contains(&NONE) {
            return out;
        }
        let mut across: HashMap<[u32; 2], Vec<u32>> = HashMap::new();
        for (t, tri) in self.triangles.iter().enumerate() {
            for k in 0..3 {
                across
                    .entry(edge_key(tri[k], tri[(k + 1) % 3]))
                    .or_default()
                    .push(t as u32);
            }
        }
        // ring by ring from the walls inward
        loop {
            let mut found: Vec<(usize, u32)> = Vec::new();
            for (t, tri) in self.triangles.iter().enumerate() {
                if out[t] != NONE {
                    continue;
                }
                let next = (0..3)
                    .flat_map(|k| &across[&edge_key(tri[k], tri[(k + 1) % 3])])
                    .map(|&s| out[s as usize])
                    .filter(|&p| p != NONE)
                    .min();
                if let Some(p) = next {
                    found.push((t, p));
                }
            }
            if found.is_empty() {
                break;
            }
            for (t, p) in found {
                out[t] = p;
            }
        }
        for p in &mut out {
            if *p == NONE {
                *p = 0;
            }
        }
        out
    }

    /// Takes over a repaired surface; `made` is the source of the
    /// triangles the repair made.
    fn take(&mut self, r: Repaired, made: TriangleSource) {
        self.changed = true;
        self.source = r
            .triangle_from
            .iter()
            .map(|&f| {
                if f == NONE {
                    made
                } else {
                    self.source[f as usize]
                }
            })
            .collect();
        self.points = r.points;
        self.triangles = r.triangles;
    }

    /// A log entry for a repair that starts now.
    fn entry(&self, repair: Repair, items: &[&HealItem], by_hand: bool) -> HealLogEntry {
        let one = match items {
            [i] => Some(*i),
            _ => None,
        };
        HealLogEntry {
            step: 0,
            repair,
            item: one.map(|i| i.number),
            kind: items.first().map(|i| i.kind),
            at: one.map(|i| i.at),
            bounds: one.map(|i| i.bounds),
            points: [self.points.len(), 0],
            triangles: [self.triangles.len(), 0],
            by_hand,
            note: if items.len() > 1 {
                format!("{} places", items.len())
            } else {
                String::new()
            },
        }
    }

    fn done(&mut self, mut entry: HealLogEntry) {
        entry.points[1] = self.points.len();
        entry.triangles[1] = self.triangles.len();
        self.log.push(entry);
    }

    /// The repairs that do not change the shape: near points joined,
    /// duplicates removed, triangles without area taken out without
    /// opening the surface, every shell wound outward. Returns how many
    /// repairs were done.
    pub fn safe(&mut self, options: &HealOptions<'_>) -> Result<usize, HealingError> {
        let before = self.log.entries.len();
        let quick = HealOptions {
            self_intersections: false,
            patches: None,
            ..*options
        };
        let r = self.check(&quick)?;
        if let Some(Repair::Weld { tol }) = r.near_points.first().map(|i| i.default_option) {
            let items: Vec<&HealItem> = r.near_points.iter().collect();
            let e = self.entry(Repair::Weld { tol }, &items, false);
            self.take(
                weld(&self.points, &self.triangles, tol),
                TriangleSource::Filled,
            );
            self.done(e);
        }
        for kind in [HealKind::DuplicateTriangles, HealKind::ZeroArea] {
            let r = self.check(&quick)?;
            let items: Vec<&HealItem> = r.list(kind).iter().collect();
            if !items.is_empty() {
                self.repair_items(&items, Repair::Remove, false, &quick)?;
            }
        }
        let r = self.check(&quick)?;
        if !r.winding.is_empty() || !r.inward_shells.is_empty() {
            let o = self.options(&quick);
            let turned = orient_outward(&self.points, &self.triangles, &o)?;
            if turned.triangles != self.triangles {
                let items: Vec<&HealItem> = r.winding.iter().chain(&r.inward_shells).collect();
                let e = self.entry(Repair::OrientOutward, &items, false);
                self.take(turned, TriangleSource::Filled);
                self.done(e);
            }
        }
        Ok(self.log.entries.len() - before)
    }

    /// Every repair the checks propose by default: first the safe ones,
    /// then fins and small loose pieces removed, holes filled, crossings
    /// cut. What has no automatic repair stays, and so do edges of more
    /// than two triangles that no fin explains: taking their points apart
    /// does not last in a file whose readers join equal points. Returns
    /// how many repairs were done.
    pub fn all(&mut self, options: &HealOptions<'_>) -> Result<usize, HealingError> {
        let before = self.log.entries.len();
        self.safe(options)?;
        // each round does one kind; a surface that asks for more rounds
        // than this is not getting better
        for _ in 0..12 {
            let steps = self.log.entries.len();
            let r = self.check(options)?;
            let small: Vec<&HealItem> = r
                .loose_pieces
                .iter()
                .filter(|i| i.default_option == Repair::RemovePieces)
                .collect();
            if !r.fins.is_empty() {
                let items: Vec<&HealItem> = r.fins.iter().collect();
                self.repair_items(&items, Repair::RemoveFin, false, options)?;
            } else if !small.is_empty() {
                self.repair_items(&small, Repair::RemovePieces, false, options)?;
            } else if !r.holes.is_empty() {
                for fill in [Fill::Flat, Fill::Smooth] {
                    let how = Repair::FillHole { fill };
                    let items: Vec<&HealItem> =
                        r.holes.iter().filter(|i| i.default_option == how).collect();
                    // a flat cap keeps the numbers of the points and
                    // triangles there are, so the list still holds
                    if !items.is_empty() {
                        self.repair_items(&items, how, false, options)?;
                    }
                }
            } else if !r.self_intersections.is_empty() {
                let items: Vec<&HealItem> = r.self_intersections.iter().collect();
                let was = self.triangles.clone();
                self.repair_items(&items, Repair::RepairIntersections, false, options)?;
                if self.triangles == was {
                    break;
                }
                self.safe(options)?;
            }
            if self.log.entries.len() == steps {
                break;
            }
        }
        Ok(self.log.entries.len() - before)
    }

    /// One repair on items of one kind, by their numbers in
    /// [`Self::check`] of the surface as it is now with the same options;
    /// `None` takes each item's default. `Keep` changes nothing. The cut
    /// of crossings always takes every place at once.
    pub fn apply(
        &mut self,
        numbers: &[u32],
        repair: Option<Repair>,
        by_hand: bool,
        options: &HealOptions<'_>,
    ) -> Result<(), HealingError> {
        let r = self.check(options)?;
        self.apply_to(&r, numbers, repair, by_hand, options)
    }

    /// [`Self::apply`] with the report at hand (of the surface as it is
    /// now).
    pub fn apply_to(
        &mut self,
        report: &HealReport,
        numbers: &[u32],
        repair: Option<Repair>,
        by_hand: bool,
        options: &HealOptions<'_>,
    ) -> Result<(), HealingError> {
        let mut items: Vec<&HealItem> = Vec::with_capacity(numbers.len());
        for &n in numbers {
            let i = report
                .items()
                .find(|i| i.number == n)
                .ok_or(HealingError::NoItem(n))?;
            if !items.iter().any(|x| x.number == n) {
                items.push(i);
            }
        }
        let Some(kind) = items.first().map(|i| i.kind) else {
            return Ok(());
        };
        if items.iter().any(|i| i.kind != kind) {
            return Err(HealingError::MixedKinds);
        }
        // these repairs follow edges, which near points hide
        if matches!(kind, HealKind::Hole | HealKind::NonManifold | HealKind::Fin)
            && !report.near_points.is_empty()
        {
            let near: std::collections::HashSet<u32> = report
                .near_points
                .iter()
                .flat_map(|i| i.points.iter().copied())
                .collect();
            if items.iter().any(|i| {
                i.points
                    .iter()
                    .chain(i.edges.iter().flatten())
                    .any(|p| near.contains(p))
            }) {
                return Err(HealingError::JoinPointsFirst);
            }
        }
        match repair {
            Some(r) => self.repair_items(&items, r, by_hand, options),
            None => {
                // the defaults of one kind can differ: one group each
                let mut left = items;
                while let Some(first) = left.first().map(|i| i.default_option) {
                    let same = |i: &&HealItem| {
                        std::mem::discriminant(&i.default_option) == std::mem::discriminant(&first)
                            && (!matches!(first, Repair::FillHole { .. })
                                || i.default_option == first)
                    };
                    let (now, later): (Vec<_>, Vec<_>) = left.into_iter().partition(same);
                    self.repair_items(&now, first, by_hand, options)?;
                    left = later;
                    if !left.is_empty() && !matches!(first, Repair::FillHole { .. } | Repair::Keep)
                    {
                        // the numbers no longer hold
                        break;
                    }
                }
                Ok(())
            }
        }
    }

    /// `repair` on `items`, which are of one kind and from a check of the
    /// surface as it is now (capped holes since keep it valid).
    fn repair_items(
        &mut self,
        items: &[&HealItem],
        repair: Repair,
        by_hand: bool,
        options: &HealOptions<'_>,
    ) -> Result<(), HealingError> {
        let Some(kind) = items.first().map(|i| i.kind) else {
            return Ok(());
        };
        let triangles: Vec<u32> = items
            .iter()
            .flat_map(|i| i.triangles.iter().copied())
            .collect();
        let refuse = || HealingError::NotFor { kind, repair };
        let mut entry = self.entry(repair, items, by_hand);
        let mut made = TriangleSource::Filled;
        let repaired = match (repair, kind) {
            (Repair::Keep, _) => return Ok(()),
            (Repair::Weld { tol }, HealKind::NearPoints | HealKind::Needles) => {
                // each item asks for its own tolerance
                let own = items
                    .iter()
                    .filter_map(|i| match i.default_option {
                        Repair::Weld { tol } => Some(tol),
                        _ => None,
                    })
                    .fold(0.0, f64::max);
                let tol = if items.iter().any(|i| i.default_option == repair) {
                    own
                } else {
                    tol
                };
                entry.repair = Repair::Weld { tol };
                weld(&self.points, &self.triangles, tol)
            }
            (Repair::Remove, HealKind::DuplicateTriangles) => {
                remove(&self.points, &self.triangles, &triangles)?
            }
            (Repair::Remove, HealKind::ZeroArea) => {
                let (r, left) = remove_flat(&self.points, &self.triangles, &triangles)?;
                if left > 0 {
                    entry.note =
                        format!("{left} left: taking them out would open or fold the surface");
                }
                if r.triangles == self.triangles {
                    return Ok(());
                }
                r
            }
            (Repair::Flip, HealKind::Winding) | (Repair::OrientOutward, HealKind::InwardShell) => {
                flip(&self.points, &self.triangles, &triangles)?
            }
            (Repair::RemoveFin, HealKind::Fin)
            | (Repair::RemovePieces | Repair::Remove, HealKind::LoosePiece) => {
                remove(&self.points, &self.triangles, &triangles)?
            }
            (Repair::SplitNonManifold, HealKind::NonManifold | HealKind::Fin) => {
                let edges: Vec<[u32; 2]> =
                    items.iter().flat_map(|i| i.edges.iter().copied()).collect();
                self.split = true;
                split_non_manifold(&self.points, &self.triangles, &edges)
            }
            (Repair::FillHole { fill }, HealKind::Hole) => {
                let mut failed = Vec::new();
                for item in items {
                    match fill_hole(&self.points, &self.triangles, &item.points, fill) {
                        Ok(r) => {
                            let made = match fill {
                                Fill::Flat => TriangleSource::Opening(self.openings),
                                Fill::Smooth => TriangleSource::Filled,
                            };
                            if fill == Fill::Flat {
                                self.openings += 1;
                            }
                            self.take(r, made);
                        }
                        Err(e) => failed.push(e),
                    }
                }
                if failed.len() == items.len()
                    && let Some(e) = failed.pop()
                {
                    // Auto leaves it in the list, a person is told why
                    return if by_hand { Err(e.into()) } else { Ok(()) };
                }
                if let Some(e) = failed.first() {
                    entry.note = format!(
                        "{} of {} filled; the others: {e}",
                        items.len() - failed.len(),
                        items.len()
                    );
                }
                self.done(entry);
                return Ok(());
            }
            (Repair::Flatten, HealKind::AlmostPlanar) => {
                for item in items {
                    let r = flatten(&self.points, &self.triangles, &item.triangles)?;
                    self.take(r, TriangleSource::Filled);
                }
                self.done(entry);
                return Ok(());
            }
            (Repair::RepairIntersections, HealKind::SelfIntersection) => {
                let o = self.options(options);
                let (r, places) = repair_intersections(&self.points, &self.triangles, &o)?;
                let count = |fix| places.iter().filter(|p| p.fix == fix).count();
                let (cut, filled, left) = (
                    count(IntersectionFix::Cut),
                    count(IntersectionFix::Filled),
                    count(IntersectionFix::Left),
                );
                entry.note = format!("{cut} places cut, {filled} filled, {left} left");
                if let Some(p) = places.iter().find(|p| !p.reason.is_empty()) {
                    entry.note.push_str(&format!(" ({})", p.reason));
                }
                made = TriangleSource::Filled;
                r
            }
            _ => return Err(refuse()),
        };
        self.take(repaired, made);
        self.done(entry);
        Ok(())
    }
}

fn edge_key(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}
