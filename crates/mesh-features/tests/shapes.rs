//! The three steps on shapes built here from coordinates (public by
//! construction): a box, a prism with a faceted round side, a box with a
//! chamfer, a plate with a slot, and a surface with noise.
//!
//! Keep rule (SW-18): every test names a relation of the geometry (which
//! edges of a known shape are edges), not a tuned number.

use mesh_features::{
    Action, CapOptions, CellSize, Class, DetectOptions, End, Kind, NONE, Point, ProposeOptions,
    Reason, SmallOptions, Surface, apply_caps, cap_gaps, detect, hand_marks, propose,
    small_features,
};
use std::collections::HashMap;

/// Collects triangles and welds equal points.
#[derive(Default)]
struct Build {
    index: HashMap<[u64; 3], u32>,
    points: Vec<Point>,
    triangles: Vec<[u32; 3]>,
}

impl Build {
    fn point(&mut self, p: Point) -> u32 {
        let key = p.map(|c| ((c * 1e9).round() / 1e9 + 0.0).to_bits());
        *self.index.entry(key).or_insert_with(|| {
            self.points.push(p);
            (self.points.len() - 1) as u32
        })
    }

    fn triangle(&mut self, a: Point, b: Point, c: Point) {
        let t = [self.point(a), self.point(b), self.point(c)];
        self.triangles.push(t);
    }

    /// A planar quad a, b, c, d (counter-clockwise seen from outside),
    /// cut into `n` by `m` cells of two triangles.
    fn quad(&mut self, a: Point, b: Point, c: Point, d: Point, n: usize, m: usize) {
        let at = |u: f64, v: f64| {
            let mut p = [0.0; 3];
            for k in 0..3 {
                p[k] = (1.0 - u) * (1.0 - v) * a[k]
                    + u * (1.0 - v) * b[k]
                    + u * v * c[k]
                    + (1.0 - u) * v * d[k];
            }
            p
        };
        for i in 0..n {
            for j in 0..m {
                let (u0, u1) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
                let (v0, v1) = (j as f64 / m as f64, (j + 1) as f64 / m as f64);
                self.triangle(at(u0, v0), at(u1, v0), at(u1, v1));
                self.triangle(at(u0, v0), at(u1, v1), at(u0, v1));
            }
        }
    }

    /// An axis-aligned box, every side cut into cells of about `h`.
    fn cuboid(&mut self, lo: Point, hi: Point, h: f64) {
        let n = |k: usize| (((hi[k] - lo[k]) / h).round() as usize).max(1);
        let p = |x: usize, y: usize, z: usize| {
            [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]]
        };
        self.quad(p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0), n(1), n(0));
        self.quad(p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1), n(0), n(1));
        self.quad(p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1), n(0), n(2));
        self.quad(p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0), n(2), n(0));
        self.quad(p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0), n(2), n(1));
        self.quad(p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1), n(1), n(2));
    }

    /// A prism along z over a regular polygon of `sides` sides: a round
    /// bar as an STL writer leaves it.
    fn prism(&mut self, radius: f64, height: f64, sides: usize, layers: usize) {
        let ring = |i: usize, z: f64| {
            let a = std::f64::consts::TAU * (i % sides) as f64 / sides as f64;
            [radius * a.cos(), radius * a.sin(), z]
        };
        for i in 0..sides {
            self.triangle([0.0, 0.0, 0.0], ring(i + 1, 0.0), ring(i, 0.0));
            self.triangle([0.0, 0.0, height], ring(i, height), ring(i + 1, height));
            for l in 0..layers {
                let (z0, z1) = (
                    height * l as f64 / layers as f64,
                    height * (l + 1) as f64 / layers as f64,
                );
                self.triangle(ring(i, z0), ring(i + 1, z0), ring(i + 1, z1));
                self.triangle(ring(i, z0), ring(i + 1, z1), ring(i, z1));
            }
        }
    }

    /// A face over a grid of parameter breaks, `at(u, v)` its points
    /// (the normal is along d at/du x d at/dv), without the cells `skip`
    /// names by their middle.
    fn grid(
        &mut self,
        at: impl Fn(f64, f64) -> Point,
        us: &[f64],
        vs: &[f64],
        skip: impl Fn(f64, f64) -> bool,
    ) {
        for i in 0..us.len() - 1 {
            for j in 0..vs.len() - 1 {
                let (u0, u1, v0, v1) = (us[i], us[i + 1], vs[j], vs[j + 1]);
                if skip(0.5 * (u0 + u1), 0.5 * (v0 + v1)) {
                    continue;
                }
                self.triangle(at(u0, v0), at(u1, v0), at(u1, v1));
                self.triangle(at(u0, v0), at(u1, v1), at(u0, v1));
            }
        }
    }

    fn surface(self) -> Surface {
        Surface::new(self.points, self.triangles).expect("a valid surface")
    }
}

fn steps(
    surface: &Surface,
    cell: f64,
    min_size: f64,
) -> (
    mesh_features::Detection,
    mesh_features::Proposal,
    Vec<mesh_features::SmallFeature>,
) {
    let detection = detect(surface, &DetectOptions::default(), None);
    let size = CellSize::Uniform(cell);
    let proposal = propose(surface, &detection, size, None, &ProposeOptions::default());
    let small = small_features(
        surface,
        &proposal,
        size,
        &SmallOptions {
            min_size,
            ..SmallOptions::default()
        },
    );
    (detection, proposal, small)
}

fn kept(proposal: &mesh_features::Proposal) -> Vec<&mesh_features::Line> {
    proposal
        .lines
        .iter()
        .zip(&proposal.marks)
        .filter(|(_, m)| m.class == Class::Keep)
        .map(|(l, _)| l)
        .collect()
}

/// Invariant: the edges of a box are its twelve lines between eight
/// corners, all kept, and nothing on its flat sides is a line. Breaks
/// when chaining cuts a line at a point of the triangulation or takes a
/// diagonal for an edge.
#[test]
fn a_box_has_twelve_kept_lines_between_eight_corners() {
    let mut b = Build::default();
    b.cuboid([0.0; 3], [10.0, 20.0, 30.0], 2.5);
    let surface = b.surface();
    let (detection, proposal, small) = steps(&surface, 2.5, 0.1);
    assert_eq!(detection.lines.len(), 12);
    assert_eq!(kept(&proposal).len(), 12);
    let total: f64 = detection.lines.iter().map(|l| l.length).sum();
    assert!((total - 4.0 * (10.0 + 20.0 + 30.0)).abs() < 1e-9);
    for l in &detection.lines {
        assert_eq!(l.ends, [End::Corner { lines: 3 }; 2]);
        assert!((l.turn_mean - 90.0).abs() < 1e-9 && l.convex == 1.0 && !l.closed);
    }
    assert!(small.is_empty(), "{small:?}");
}

/// Invariant: on a round bar written as a 8-sided prism (45 degrees a
/// facet) with facets narrower than the cells, only the two rims are
/// kept, as closed loops; the facet lines are relaxed as facets of a
/// curved face. Breaks when a facet angle alone makes a kept line (the
/// failure of the maintainer's case), or when the rims go with the
/// facets.
#[test]
fn a_faceted_round_bar_keeps_its_rims_only() {
    let mut b = Build::default();
    b.prism(3.0, 20.0, 8, 8);
    let surface = b.surface();
    let (detection, proposal, _) = steps(&surface, 2.5, 0.1);
    assert_eq!(
        detection.lines.len(),
        8 + 2 * 8,
        "8 facet lines and 2 rims of 8 pieces"
    );
    let kept = kept(&proposal);
    assert_eq!(kept.len(), 2);
    for l in kept {
        assert!(l.closed && (l.turn_mean - 90.0).abs() < 1e-6);
        assert!(
            l.points
                .iter()
                .all(|&p| [0.0, 20.0].contains(&surface.points[p as usize][2]))
        );
    }
    let facets = proposal
        .marks
        .iter()
        .filter(|m| m.reason == Reason::FacetOfCurvedFace)
        .count();
    assert_eq!(facets, 8);
}

/// Invariant: the same bar with cells much smaller than its facets is a
/// prism: its facet lines are real edges and are kept. Breaks when
/// "narrow" is judged without the cell size.
#[test]
fn the_same_bar_with_small_cells_keeps_its_facet_lines() {
    let mut b = Build::default();
    b.prism(3.0, 20.0, 8, 8);
    let surface = b.surface();
    let (detection, proposal, _) = steps(&surface, 0.5, 0.1);
    assert_eq!(kept(&proposal).len(), detection.lines.len());
}

/// Invariant: a chamfer narrower than a cell is one small feature
/// (narrow face, relaxed), and of its two lines exactly one is relaxed,
/// so the box keeps an edge there. Breaks when both lines of a chamfer
/// go (the corner is rounded away) or both stay (a sliver face in the
/// mesh).
#[test]
fn a_narrow_chamfer_gives_up_one_of_its_two_lines() {
    // a bar along z with the section (0,0) (10,0) (10,9.6) (9.6,10) (0,10)
    let section = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 9.6],
        [9.6, 10.0],
        [0.0, 10.0],
    ];
    let mut b = Build::default();
    let length = 30.0;
    for i in 0..5 {
        let (p, q) = (section[i], section[(i + 1) % 5]);
        b.quad(
            [p[0], p[1], 0.0],
            [q[0], q[1], 0.0],
            [q[0], q[1], length],
            [p[0], p[1], length],
            1,
            12,
        );
    }
    for i in 1..4 {
        let (o, p, q) = (section[0], section[i], section[i + 1]);
        b.triangle([o[0], o[1], 0.0], [q[0], q[1], 0.0], [p[0], p[1], 0.0]);
        b.triangle(
            [o[0], o[1], length],
            [p[0], p[1], length],
            [q[0], q[1], length],
        );
    }
    let surface = b.surface();
    let (_, proposal, small) = steps(&surface, 2.5, 0.1);
    let along_chamfer = |l: &mesh_features::Line| {
        l.points.iter().all(|&p| {
            let [x, y, _] = surface.points[p as usize];
            (x - 10.0).abs() + (y - 9.6).abs() < 1e-9 || (x - 9.6).abs() + (y - 10.0).abs() < 1e-9
        })
    };
    let (mut keep, mut relax) = (0, 0);
    for (l, m) in proposal.lines.iter().zip(&proposal.marks) {
        if along_chamfer(l) && l.length > 0.9 * length {
            match m.class {
                Class::Keep => keep += 1,
                _ => {
                    relax += 1;
                    assert_eq!(m.reason, Reason::NarrowFace);
                }
            }
        }
    }
    assert_eq!((keep, relax), (1, 1));
    let narrow: Vec<_> = small
        .iter()
        .filter(|f| f.kind == Kind::NarrowFace)
        .collect();
    assert_eq!(narrow.len(), 1);
    assert!(
        (narrow[0].size - 0.4 * 2f64.sqrt()).abs() < 0.05,
        "{}",
        narrow[0].size
    );
    assert_eq!(narrow[0].action, Action::Relax);
    // Keep rule (FE-08): a person who keeps the relaxed chamfer line by
    // hand wants the chamfer resolved, so the rule must not give up the
    // other line in exchange: both stay. Breaks when hand-kept lines are
    // left out of the narrow-face rule (it then relaxes the partner).
    let relaxed_line = proposal
        .lines
        .iter()
        .zip(&proposal.marks)
        .find(|(l, m)| along_chamfer(l) && l.length > 0.9 * length && m.class == Class::Relax)
        .unwrap()
        .0;
    let hand = hand_marks(&surface, &[(relaxed_line.points.as_slice(), Class::Keep)]);
    let detection = detect(&surface, &DetectOptions::default(), None);
    let again = propose(
        &surface,
        &detection,
        CellSize::Uniform(2.5),
        Some(&hand),
        &ProposeOptions::default(),
    );
    let kept_along: usize = again
        .lines
        .iter()
        .zip(&again.marks)
        .filter(|(l, m)| along_chamfer(l) && l.length > 0.9 * length && m.class == Class::Keep)
        .count();
    assert_eq!(kept_along, 2);
    // Keep rule (FE-06): with rings resolved, a chamfer that the smallest
    // cell can resolve (0.3 below its width of 0.57) keeps both lines and
    // is listed once, to be resolved at its width; one the smallest cell
    // cannot resolve (1.0) still gives up a line. Breaks when the ring
    // rule ignores the smallest cell, or lists the ring as relaxed too.
    let chamfer_with = |smallest: f64| {
        let options = ProposeOptions {
            resolve_rings: Some(smallest),
            ..ProposeOptions::default()
        };
        let size = CellSize::Uniform(2.5);
        let proposal = propose(&surface, &detection, size, None, &options);
        let small = small_features(&surface, &proposal, size, &SmallOptions::default());
        let kept = proposal
            .lines
            .iter()
            .zip(&proposal.marks)
            .filter(|(l, m)| along_chamfer(l) && l.length > 0.9 * length && m.class == Class::Keep)
            .count();
        let narrow: Vec<_> = small
            .into_iter()
            .filter(|f| f.kind == Kind::NarrowFace)
            .collect();
        (kept, narrow)
    };
    let (kept_lines, narrow) = chamfer_with(0.3);
    assert_eq!(kept_lines, 2);
    assert_eq!(narrow.len(), 1);
    assert_eq!(narrow[0].lines.len(), 2);
    match narrow[0].action {
        Action::Resolve { size } => assert!((size - 0.4 * 2f64.sqrt()).abs() < 0.05, "{size}"),
        other => panic!("the ring is not resolved: {other:?}"),
    }
    let (kept_lines, narrow) = chamfer_with(1.0);
    assert_eq!(kept_lines, 1);
    assert_eq!(narrow.len(), 1);
    assert_eq!(narrow[0].action, Action::Relax);
}

/// Invariant: two walls 0.9 apart with fluid between are one thin gap of
/// 0.9; with 3 cells across it is resolved at 0.3 when the smallest
/// cell is 0.25, and stops the run when the smallest cell is 0.5. The
/// plates on both sides of the slot (1.0 thick) are thin walls. Breaks
/// when the gap is measured on the solid side or the two sides of one
/// gap are reported apart.
#[test]
fn a_slot_is_one_thin_gap_resolved_or_stopped_by_the_smallest_cell() {
    // fluid: a U of two big boxes joined by a slot 0.9 high is too much
    // to build; a flat box 20 x 20 x 0.9 is the slot itself
    let mut b = Build::default();
    b.cuboid([0.0; 3], [20.0, 20.0, 0.9], 2.0);
    let surface = b.surface();
    for (min_size, stops) in [(0.25, false), (0.5, true)] {
        let (_, _, small) = steps(&surface, 2.0, min_size);
        let gaps: Vec<_> = small.iter().filter(|f| f.kind == Kind::ThinGap).collect();
        assert_eq!(gaps.len(), 1, "{small:?}");
        assert!((gaps[0].size - 0.9).abs() < 1e-9);
        assert!(
            (gaps[0].location[2] - 0.45).abs() < 1e-9,
            "the middle of the gap"
        );
        match gaps[0].action {
            Action::Resolve { size } => assert!(!stops && (size - 0.3).abs() < 1e-9),
            Action::Stop => assert!(stops),
            Action::Relax => panic!("a gap is never relaxed"),
            Action::Cap => panic!("the flat box is all gap: nothing to cap it against"),
        }
        assert!(
            small.iter().all(|f| f.kind != Kind::ThinWall),
            "nothing solid is thin here"
        );
    }
}

/// Invariant: a sharp, long crease that fades out inside a face (both
/// ends in the open) is relaxed and listed as a sharp line with a loose
/// end, so a person sees it (maintainer's card of 2026-12-10). Breaks
/// when such a line is kept silently or dropped without a trace.
#[test]
fn a_sharp_crease_that_fades_out_is_relaxed_and_listed() {
    // an open sheet with a roof of height 2 along y that tapers to
    // nothing before the border
    let height = |y: f64| 2.0 * ((8.0 - y.abs()) / 3.0).clamp(0.0, 1.0);
    let z = |x: f64, y: f64| height(y) * (1.0 - x.abs()).max(0.0);
    let mut b = Build::default();
    for i in -4..4 {
        for j in -10..10 {
            let (x0, x1, y0, y1) = (
                f64::from(i),
                f64::from(i + 1),
                f64::from(j),
                f64::from(j + 1),
            );
            let p = |x: f64, y: f64| [x, y, z(x, y)];
            b.triangle(p(x0, y0), p(x1, y0), p(x1, y1));
            b.triangle(p(x0, y0), p(x1, y1), p(x0, y1));
        }
    }
    let surface = b.surface();
    let (_, proposal, small) = steps(&surface, 1.0, 0.1);
    // the line through the top of the roof
    let top = surface
        .points
        .iter()
        .position(|p| *p == [0.0, 0.0, 2.0])
        .expect("the top") as u32;
    let (line, mark) = proposal
        .lines
        .iter()
        .zip(&proposal.marks)
        .find(|(l, _)| l.points.contains(&top))
        .expect("the ridge is a candidate");
    assert!(line.turn_mean > 100.0 && line.length >= 10.0);
    assert_eq!(
        (mark.class, mark.reason),
        (Class::Relax, Reason::EndsInTheOpen)
    );
    let listed: Vec<_> = small
        .iter()
        .filter(|f| f.kind == Kind::LooseSharpLine)
        .collect();
    assert!(
        listed
            .iter()
            .any(|f| (f.size - line.length).abs() < 1e-12 && f.location[0] == 0.0)
    );
    assert!(listed.iter().all(|f| f.action == Action::Relax));
}

/// Invariant: a mark set by hand is never changed by the proposal, and
/// it is stored by point numbers, so it holds for a detection with
/// other angles. Breaks when `propose` overrides a hand mark or the
/// marks are tied to line numbers.
#[test]
fn hand_marks_win_and_survive_another_detection() {
    let mut b = Build::default();
    b.prism(3.0, 20.0, 8, 8);
    let surface = b.surface();
    let size = CellSize::Uniform(2.5);
    let first = detect(&surface, &DetectOptions::default(), None);
    // keep one facet line by hand, relax one rim by hand
    let facet = first
        .lines
        .iter()
        .find(|l| l.length > 19.0)
        .expect("a facet line");
    let rim = first
        .lines
        .iter()
        .find(|l| {
            l.points
                .iter()
                .all(|&p| surface.points[p as usize][2] == 0.0)
        })
        .expect("a piece of the lower rim");
    let marks = hand_marks(
        &surface,
        &[
            (&facet.points[..], Class::Keep),
            (&rim.points[..], Class::Relax),
        ],
    );
    for options in [
        DetectOptions::default(),
        DetectOptions {
            strong_deg: 30.0,
            weak_deg: 10.0,
            ..DetectOptions::default()
        },
    ] {
        let detection = detect(&surface, &options, None);
        let proposal = propose(
            &surface,
            &detection,
            size,
            Some(&marks),
            &ProposeOptions::default(),
        );
        let reason_of = |points: &[u32]| {
            proposal
                .lines
                .iter()
                .zip(&proposal.marks)
                .find(|(l, _)| l.points.iter().all(|p| points.contains(p)))
                .map(|(_, m)| (m.class, m.reason))
        };
        assert_eq!(
            reason_of(&facet.points),
            Some((Class::Keep, Reason::KeptByHand))
        );
        assert_eq!(
            reason_of(&rim.points),
            Some((Class::Relax, Reason::RelaxedByHand))
        );
    }
}

/// Invariant: every candidate edge is in exactly one line of the
/// proposal, and the result does not depend on the order of the
/// triangles. Breaks when re-chaining loses or doubles an edge, or when
/// a walk depends on storage order (MurmelCraft and KoflCraft must give
/// the same lines, FE-13).
#[test]
fn the_proposal_partitions_the_candidate_edges_and_ignores_triangle_order() {
    let mut b = Build::default();
    b.prism(3.0, 20.0, 8, 8);
    b.cuboid([10.0, 0.0, 0.0], [20.0, 10.0, 0.6], 2.0);
    let (points, triangles) = (b.points.clone(), b.triangles.clone());
    let surface = b.surface();
    let (detection, proposal, _) = steps(&surface, 2.5, 0.1);
    let mut count = vec![0; surface.edges.len()];
    for l in &proposal.lines {
        for &e in &l.edges {
            count[e as usize] += 1;
        }
    }
    for (e, &c) in count.iter().enumerate() {
        assert_eq!(
            c,
            usize::from(detection.edge_kind[e] != mesh_features::EDGE_NONE)
        );
    }
    let mut reversed = triangles;
    reversed.reverse();
    let again = Surface::new(points, reversed).expect("a valid surface");
    let (_, other, _) = steps(&again, 2.5, 0.1);
    let key = |p: &mesh_features::Proposal| -> Vec<(Vec<u32>, Class)> {
        p.lines
            .iter()
            .zip(&p.marks)
            .map(|(l, m)| (l.points.clone(), m.class))
            .collect()
    };
    assert_eq!(key(&proposal), key(&other));
}

/// Invariant: a broken surface is refused with what is wrong, never a
/// panic (SW-16, SW-17).
#[test]
fn broken_surfaces_are_refused() {
    use mesh_features::Error;
    let p = vec![
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    assert_eq!(
        Surface::new(p.clone(), vec![[0, 1, 7]]).err(),
        Some(Error::PointIndex { triangle: 0 })
    );
    let mut nan = p.clone();
    nan[2][1] = f64::NAN;
    assert_eq!(
        Surface::new(nan, vec![[0, 1, 2]]).err(),
        Some(Error::NotFinite { point: 2 })
    );
    let fan = vec![[0, 1, 2], [0, 1, 3], [0, 1, 4]];
    assert_eq!(
        Surface::new(p.clone(), fan).err(),
        Some(Error::NonManifold { points: [0, 1] })
    );
    // an open surface is allowed: its border is fixed and kept
    let open = Surface::new(p, vec![[0, 1, 2]]).expect("one triangle");
    let detection = detect(&open, &DetectOptions::default(), None);
    let proposal = propose(
        &open,
        &detection,
        CellSize::Uniform(10.0),
        None,
        &ProposeOptions::default(),
    );
    assert_eq!(
        proposal.marks.len(),
        3,
        "its three sides, cut at the sharp turns"
    );
    assert!(
        proposal
            .marks
            .iter()
            .all(|m| (m.class, m.reason) == (Class::Keep, Reason::Border))
    );
}

/// Fluid: a box 10 x 10 x 10 with a slot 0.6 x 6 x 2 on its top (x 4 to
/// 4.6, y 2 to 8, z 10 to 12); with `through` a second box on top that the
/// slot joins to the first.
fn slotted(through: bool) -> Surface {
    let xs = [0.0, 2.0, 4.0, 4.6, 6.0, 8.0, 10.0];
    let ys = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    let za = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    let zb = [12.0, 14.0, 16.0, 18.0, 20.0, 22.0];
    let zs = [10.0, 11.0, 12.0];
    let (sx, sy) = ([4.0, 4.6], [2.0, 4.0, 6.0, 8.0]);
    let hole = |x: f64, y: f64| (4.0..4.6).contains(&x) && (2.0..8.0).contains(&y);
    let none = |_: f64, _: f64| false;
    let mut b = Build::default();
    let cuboid = |b: &mut Build, zz: &[f64], bottom_hole: bool, top_hole: bool| {
        let (z0, z1) = (zz[0], zz[zz.len() - 1]);
        b.grid(
            |u, v| [v, u, z0],
            &ys,
            &xs,
            |u, v| bottom_hole && hole(v, u),
        );
        b.grid(|u, v| [u, v, z1], &xs, &ys, |u, v| top_hole && hole(u, v));
        b.grid(|u, v| [u, 0.0, v], &xs, zz, none);
        b.grid(|u, v| [v, 10.0, u], zz, &xs, none);
        b.grid(|u, v| [0.0, v, u], zz, &ys, none);
        b.grid(|u, v| [10.0, u, v], &ys, zz, none);
    };
    cuboid(&mut b, &za, false, true);
    if through {
        cuboid(&mut b, &zb, true, false);
    } else {
        b.grid(|u, v| [u, v, 12.0], &sx, &sy, none);
    }
    b.grid(|u, v| [4.0, v, u], &zs, &sy, none);
    b.grid(|u, v| [4.6, u, v], &sy, &zs, none);
    b.grid(|u, v| [u, 2.0, v], &sx, &zs, none);
    b.grid(|u, v| [v, 8.0, u], &zs, &sx, none);
    b.surface()
}

/// Invariant: a thin gap narrower than one cell that ends blind (a slot
/// into a wall) is capped flat at its mouth, and the capped surface is
/// the box without the slot, closed and outward (card "Cap the dead-end
/// gaps", 2026-12-11). Breaks when the dead-end test, the mouth plane or
/// the fill changes; the engine tests only see the file entry.
#[test]
fn a_dead_end_slot_narrower_than_a_cell_is_capped_at_its_mouth() {
    let surface = slotted(false);
    assert!((surface.signed_volume() - (1000.0 + 0.6 * 6.0 * 2.0)).abs() < 1e-9);
    let (_, _, small) = steps(&surface, 2.0, 0.1);
    let gaps: Vec<_> = small.iter().filter(|f| f.kind == Kind::ThinGap).collect();
    assert_eq!(gaps.len(), 1, "{small:?}");
    assert!((gaps[0].size - 0.6).abs() < 1e-9);
    assert_eq!(gaps[0].action, Action::Cap);

    let capping = cap_gaps(&surface, &[(gaps[0].location, 0.6)], &CapOptions::default())
        .expect("a valid surface");
    let cap = capping.caps[0].as_ref().expect("capped");
    assert!(
        (cap.added_area - 0.6 * 6.0).abs() < 1e-9,
        "{}",
        cap.added_area
    );
    let capped = apply_caps(&capping);
    let closed = Surface::new(capped.points, capped.triangles).expect("a valid surface");
    assert!(closed.edges.iter().all(|e| !e.is_border()), "closed");
    assert!(
        (closed.signed_volume() - 1000.0).abs() < 1e-9,
        "the box alone"
    );
    assert!(
        capped
            .origin
            .iter()
            .zip(&capped.cap_of)
            .all(|(&o, &c)| (o == NONE) != (c == NONE)),
        "every triangle comes from the input or from the cap"
    );
}

/// Invariant: a thin gap open at both ends (a slot joining two boxes) is
/// a channel and is never capped, however thin. Breaks when the mouth test
/// lets a passage of the flow be closed.
#[test]
fn a_slot_that_joins_two_spaces_is_not_capped() {
    let surface = slotted(true);
    let (_, _, small) = steps(&surface, 2.0, 0.1);
    let gaps: Vec<_> = small.iter().filter(|f| f.kind == Kind::ThinGap).collect();
    assert_eq!(gaps.len(), 1, "{small:?}");
    assert!(
        matches!(gaps[0].action, Action::Resolve { .. }),
        "{:?}",
        gaps[0].action
    );
    let capping = cap_gaps(&surface, &[(gaps[0].location, 0.6)], &CapOptions::default())
        .expect("a valid surface");
    assert!(capping.caps[0].is_err(), "{:?}", capping.caps[0]);
}

/// Invariant: the gap width of a wall of the slot is the slot's width,
/// with the one ray and with the cone, and an update after points moved
/// gives what a new measure gives. Breaks when the width map and the caps
/// stop sharing one definition or the refit misses a moved triangle.
#[test]
fn the_slot_walls_are_as_wide_as_the_slot_and_updates_match() {
    use mesh_features::{GapOptions, GapWidth, heal::Control};
    let surface = slotted(false);
    let o = GapOptions {
        reach: 20.0,
        ..GapOptions::default()
    };
    let g = GapWidth::new(&surface, &o, Control::default()).unwrap();
    let in_slot = |t: usize| {
        let c = surface.centroid(t);
        c[2] > 10.0 && c[2] < 12.0 && (c[0] - 4.0).abs() < 1e-9 || (c[0] - 4.6).abs() < 1e-9
    };
    let walls: Vec<usize> = (0..surface.triangles.len())
        .filter(|&t| in_slot(t) && surface.normals[t][0].abs() > 0.99)
        .collect();
    assert!(!walls.is_empty());
    for &t in &walls {
        assert!((g.width[t] - 0.6).abs() < 1e-9, "{}", g.width[t]);
    }
    let cone = GapWidth::new(
        &surface,
        &GapOptions { cone_rays: 8, ..o },
        Control::default(),
    )
    .unwrap();
    for &t in &walls {
        assert!((cone.width[t] - 0.6).abs() < 0.05, "{}", cone.width[t]);
    }
    // move the slot's wall x = 4.6 out by 0.2 (its points above z = 10)
    let mut moved_surface = surface.clone();
    let moved: Vec<u32> = (0..surface.points.len() as u32)
        .filter(|&p| {
            let q = surface.points[p as usize];
            (q[0] - 4.6).abs() < 1e-9
                && q[2] > 10.0 + 1e-9
                && q[1] > 2.0 + 1e-9
                && q[1] < 8.0 - 1e-9
        })
        .collect();
    assert!(!moved.is_empty());
    for &p in &moved {
        moved_surface.points[p as usize][0] += 0.2;
    }
    let moved_surface =
        Surface::new(moved_surface.points, moved_surface.triangles).expect("a valid surface");
    let mut g2 = GapWidth::new(&surface, &o, Control::default()).unwrap();
    g2.update(&moved_surface, &moved);
    let fresh = GapWidth::new(&moved_surface, &o, Control::default()).unwrap();
    assert_eq!(g2.width, fresh.width);
    assert_eq!(g2.across, fresh.across);
}

/// Invariant: a thin gap lists exactly the walls that face across it as
/// its triangles, and its cap names a wall of the slot as the wall it
/// closes. Breaks when the zone colour or the cap patch of MurmelCraft's
/// preview would differ from the mesh.
#[test]
fn a_thin_gap_names_its_walls_and_its_cap_names_its_wall() {
    let surface = slotted(false);
    let (_, _, small) = steps(&surface, 2.0, 0.1);
    let gap = small.iter().find(|f| f.kind == Kind::ThinGap).unwrap();
    assert!(!gap.triangles.is_empty());
    for &t in &gap.triangles {
        let c = surface.centroid(t as usize);
        assert!(c[2] > 10.0 && c[2] <= 12.0, "a slot wall: {c:?}");
    }
    let capping = cap_gaps(
        &surface,
        &[(gap.location, gap.size)],
        &CapOptions::default(),
    )
    .unwrap();
    let cap = capping.caps[0].as_ref().unwrap();
    let wall = surface.centroid(cap.wall as usize);
    assert!(wall[2] > 10.0 && wall[2] < 12.0, "{wall:?}");
}

/// Invariant: the reasons a gap is not capped keep their names and
/// codes (MurmelCraft shows each in words). Breaks when a variant is
/// renamed, renumbered or dropped.
#[test]
fn the_reasons_for_no_cap_are_stable() {
    use mesh_features::NotCapped;
    let all = [
        (NotCapped::NotFound, "CAP01", r#"{"why":"not_found"}"#),
        (NotCapped::Open, "CAP02", r#"{"why":"open"}"#),
        (
            NotCapped::Border { loops: 3 },
            "CAP03",
            r#"{"why":"border","loops":3}"#,
        ),
        (
            NotCapped::Channel { distance: 1.5 },
            "CAP04",
            r#"{"why":"channel","distance":1.5}"#,
        ),
        (
            NotCapped::TooLarge { points: 9 },
            "CAP05",
            r#"{"why":"too_large","points":9}"#,
        ),
        (NotCapped::Fold, "CAP06", r#"{"why":"fold"}"#),
    ];
    for (v, code, json) in all {
        assert_eq!(v.code(), code);
        assert_eq!(serde_json::to_string(&v).unwrap(), json);
        assert!(!v.words().is_empty());
    }
}

/// Invariant: a gap narrower than two cells beside a seed (a cap or a
/// ring) is one funnel with the gap's width and its length along the gap
/// (a flat slot: its long side); far from every seed there is none. Breaks
/// when the funnel zones stop following the width map.
#[test]
fn the_slot_beside_a_seed_is_one_funnel() {
    use mesh_features::{FunnelOptions, GapOptions, GapWidth, funnels, heal::Control};
    let surface = slotted(false);
    let g = GapWidth::new(
        &surface,
        &GapOptions {
            reach: 20.0,
            ..GapOptions::default()
        },
        Control::default(),
    )
    .unwrap();
    let size = CellSize::Uniform(1.0);
    let near = funnels(
        &surface,
        &g,
        size,
        &[[4.3, 5.0, 10.0]],
        &FunnelOptions::default(),
    );
    assert_eq!(near.len(), 1, "{near:?}");
    let f = &near[0];
    assert!((f.width - 0.6).abs() < 1e-9);
    assert!((f.length - 6.0).abs() < 1e-9, "{}", f.length);
    assert!(
        (f.at[0] - 4.3).abs() < 1e-9,
        "the middle of the gap: {:?}",
        f.at
    );
    let far = funnels(
        &surface,
        &g,
        size,
        &[[0.0, 0.0, 0.0]],
        &FunnelOptions::default(),
    );
    assert!(far.is_empty());
}

/// Invariant: a zone with a smaller smallest cell size turns the slot's
/// stop into a resolve when it holds the gap's middle, and changes
/// nothing when it lies elsewhere; a zone never raises the smallest size
/// (HEAL-07). Breaks when the zone is ignored or applied everywhere.
#[test]
fn a_zone_with_smaller_cells_resolves_the_gap_it_holds() {
    use mesh_features::{SizeZone, ZoneShape};
    let mut b = Build::default();
    b.cuboid([0.0; 3], [20.0, 20.0, 0.9], 2.0);
    let surface = b.surface();
    let detection = detect(&surface, &DetectOptions::default(), None);
    let size = CellSize::Uniform(2.0);
    let proposal = propose(&surface, &detection, size, None, &ProposeOptions::default());
    let gap_action = |zones: Vec<SizeZone>| {
        let small = small_features(
            &surface,
            &proposal,
            size,
            &SmallOptions {
                min_size: 0.5,
                min_size_zones: zones,
                ..SmallOptions::default()
            },
        );
        let gaps: Vec<_> = small.iter().filter(|f| f.kind == Kind::ThinGap).collect();
        assert_eq!(gaps.len(), 1, "{small:?}");
        gaps[0].action
    };
    let ball = |centre, min_size| SizeZone {
        shape: ZoneShape::Ball {
            centre,
            radius: 1.0,
        },
        min_size,
    };
    assert_eq!(gap_action(vec![]), Action::Stop);
    let middle = small_features(
        &surface,
        &proposal,
        size,
        &SmallOptions {
            min_size: 0.5,
            ..SmallOptions::default()
        },
    )
    .into_iter()
    .find(|f| f.kind == Kind::ThinGap)
    .map(|f| f.location)
    .expect("the gap");
    match gap_action(vec![ball(middle, 0.25)]) {
        Action::Resolve { size } => assert!((size - 0.3).abs() < 1e-9),
        other => panic!("the zone holds the gap: {other:?}"),
    }
    assert_eq!(
        gap_action(vec![ball([100.0, 0.0, 0.0], 0.25)]),
        Action::Stop
    );
    assert_eq!(gap_action(vec![ball(middle, 1.0)]), Action::Stop);
    let boxed = SizeZone {
        shape: ZoneShape::Box {
            lo: [-1.0, -1.0, -1.0],
            hi: [21.0, 21.0, 2.0],
        },
        min_size: 0.2,
    };
    assert!(matches!(gap_action(vec![boxed]), Action::Resolve { .. }));
}
