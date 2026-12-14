//! A closed tube cut open (automatic rough blocking, the closed coil).
//!
//! A part without openings that is one closed tube (a ring, a coil) has no
//! inlet and no outlet for the flow potential the regions and the sweep
//! stations are found from. [`cut_loop`] cuts its tetrahedral mesh open at
//! one section of the tube: the tetrahedra the section crosses are split,
//! and the section's two sides become boundary faces, an inlet where the
//! loop starts and an outlet where it ends, on the same surface. The cut
//! mesh is an open tube like any other, so the potential, the regions and
//! the sweep stations follow as for a pipe; its first and last stations
//! are the same loop of the wall, which lets the blocks close.
//!
//! Three sections are built, to be measured against each other (ALG-16):
//!
//! - [`Section::Harmonic`]: the flattest of 24 level sets of the potential
//!   that runs once round the loop, a harmonic function with a jump of one
//!   across a seam
//!   (a discrete harmonic 1-form; Tong, Alliez, Cohen-Steiner, Desbrun,
//!   "Designing quadrangulations with discrete harmonic forms", SGP 2006;
//!   Gu and Yau, "Global conformal surface parameterization", SGP 2003,
//!   use the same forms on surfaces). After the cut, the potential from
//!   the inlet to the outlet is that function, so its level sets do not
//!   notice the cut. The seam only says where the jump is counted and
//!   does not move the potential: it is a piece of a front, as below.
//! - [`Section::Front`]: a piece of the front that is half as far from a
//!   seed node as the farthest node, along the edges of the mesh
//!   (Dijkstra, "A note on two problems in connexion with graphs", 1959):
//!   the front runs both ways round the loop and crosses it twice.
//! - [`Section::Spectral`]: one of the two nodal sections of the Fiedler
//!   vector (Fiedler, "Algebraic connectivity of graphs", 1973).
//!
//! A prism that a section leaves of a tetrahedron is cut into three
//! tetrahedra with the diagonal of each four-sided face through its node
//! of the smallest number, so two neighbours cut their shared face alike
//! (Dompierre, Labbé, Vallet, Camarero, "How to subdivide pyramids,
//! prisms and hexahedra into tetrahedra", IMR 1999).

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet, VecDeque};

use mesh_core::geometry::Vec3;

use super::{Fem, FieldStats, Role, TetMesh, face_key, fiedler, neighbours, sparse};

/// Where a closed tube is cut open.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Section {
    /// A level set of the potential that runs once round the loop.
    Harmonic,
    /// A piece of the front half-way from a seed node to the farthest node.
    Front,
    /// A nodal section of the Fiedler vector.
    Spectral,
}

/// A closed tube cut open at one section.
#[derive(Clone, Debug)]
pub struct LoopCut {
    /// The cut mesh: the nodes of the closed mesh with their numbers, then
    /// the nodes on the section (each twice, once per side). The side of
    /// the section where the loop starts is an [`Role::Inlet`], the side
    /// where it ends an [`Role::Outlet`].
    pub mesh: TetMesh,
    /// Where each node of the cut mesh lies in the closed mesh: the point
    /// `a + t (b - a)` of its nodes `a` and `b` (`a == b` and `t == 0` for
    /// a node of the closed mesh).
    pub origin: Vec<(usize, usize, f64)>,
    /// How many tetrahedra of the closed mesh the section crosses.
    pub split: usize,
    /// The faces of one side of the section, and their area.
    pub cap_faces: usize,
    pub cap_area: f64,
    pub stats: FieldStats,
}

/// A section must stay this share of an edge away from its ends, so no
/// piece of a split tetrahedron is flat.
const CLEAR: f64 = 0.05;

/// The levels tried for a harmonic section.
const LEVELS: usize = 24;

/// How far each node is from a seed node (the first node of the first
/// tetrahedron) along the edges of the mesh, over the largest such
/// distance: 0 at the seed, 1 at the node farthest from it.
fn front(mesh: &TetMesh) -> Vec<f64> {
    let n = mesh.points.len();
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); n];
    for t in &mesh.tets {
        for a in 0..4 {
            for b in 0..4 {
                if a != b {
                    next[t[a]].push(t[b]);
                }
            }
        }
    }
    for list in &mut next {
        list.sort_unstable();
        list.dedup();
    }
    let mut far = vec![f64::INFINITY; n];
    let Some(seed) = mesh.tets.first().map(|t| t[0]) else {
        return vec![0.0; n];
    };
    far[seed] = 0.0;
    // distances are not negative, so their bits are in their order
    let mut heap = BinaryHeap::from([Reverse((0u64, seed))]);
    while let Some(Reverse((bits, i))) = heap.pop() {
        let here = f64::from_bits(bits);
        if here > far[i] {
            continue;
        }
        for &j in &next[i] {
            let there = here + (mesh.points[j] - mesh.points[i]).length();
            if there < far[j] {
                far[j] = there;
                heap.push(Reverse((there.to_bits(), j)));
            }
        }
    }
    let most = far
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0, f64::max);
    far.iter()
        .map(|&v| {
            if v.is_finite() && most > 0.0 {
                v / most
            } else {
                0.0
            }
        })
        .collect()
}

/// The tetrahedra a level set crosses (`above` per node), in connected
/// pieces: two crossed tetrahedra belong together when they share a face
/// the level set crosses.
fn crossed_pieces(
    mesh: &TetMesh,
    adjacent: &[[Option<usize>; 4]],
    above: &[bool],
) -> Vec<Vec<usize>> {
    let crossed: Vec<bool> = mesh
        .tets
        .iter()
        .map(|t| {
            let up = t.iter().filter(|&&v| above[v]).count();
            up > 0 && up < 4
        })
        .collect();
    let mut seen = vec![false; mesh.tets.len()];
    let mut pieces = Vec::new();
    for start in 0..mesh.tets.len() {
        if !crossed[start] || seen[start] {
            continue;
        }
        seen[start] = true;
        let mut piece = vec![start];
        let mut at = 0;
        while at < piece.len() {
            let k = piece[at];
            at += 1;
            let t = mesh.tets[k];
            for a in 0..4 {
                let face = [t[(a + 1) % 4], t[(a + 2) % 4], t[(a + 3) % 4]];
                let up = face.iter().filter(|&&v| above[v]).count();
                if up == 0 || up == 3 {
                    continue;
                }
                if let Some(o) = adjacent[k][a]
                    && crossed[o]
                    && !seen[o]
                {
                    seen[o] = true;
                    piece.push(o);
                }
            }
        }
        pieces.push(piece);
    }
    pieces
}

/// The edges of a piece that its level set crosses, as (lower node, upper
/// node).
fn crossing_edges(mesh: &TetMesh, piece: &[usize], above: &[bool]) -> HashSet<(usize, usize)> {
    let mut edges = HashSet::new();
    for &k in piece {
        let t = mesh.tets[k];
        for a in 0..4 {
            for b in 0..4 {
                if !above[t[a]] && above[t[b]] {
                    edges.insert((t[a], t[b]));
                }
            }
        }
    }
    edges
}

/// Whether a walk through the mesh can cross the piece of a level set an
/// uneven number of times and come back: the piece is a section of a loop
/// and does not cut the mesh in two. Counting +1 for each crossing upward
/// and -1 downward gives every node a number when the piece cuts the mesh
/// in two, and a contradiction when it does not.
fn is_section_of_a_loop(mesh: &TetMesh, crossing: &HashSet<(usize, usize)>) -> bool {
    let n = mesh.points.len();
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); n];
    for t in &mesh.tets {
        for a in 0..4 {
            for b in 0..4 {
                if a != b {
                    next[t[a]].push(t[b]);
                }
            }
        }
    }
    let step = |i: usize, j: usize| -> i64 {
        if crossing.contains(&(i, j)) {
            1
        } else if crossing.contains(&(j, i)) {
            -1
        } else {
            0
        }
    };
    let mut count: Vec<Option<i64>> = vec![None; n];
    for start in 0..n {
        if count[start].is_some() || next[start].is_empty() {
            continue;
        }
        count[start] = Some(0);
        let mut queue = VecDeque::from([(start, 0i64)]);
        while let Some((i, at)) = queue.pop_front() {
            for &j in &next[i] {
                let there = at + step(i, j);
                match count[j] {
                    None => {
                        count[j] = Some(there);
                        queue.push_back((j, there));
                    }
                    Some(c) if c != there => return true,
                    Some(_) => {}
                }
            }
        }
    }
    false
}

/// The potential that runs once round the loop, as the values of each
/// tetrahedron at its four nodes: harmonic, and one higher at a node above
/// the seam for the tetrahedra the seam crosses, so that it gains one on
/// every way round the loop. The values of two tetrahedra at a shared node
/// differ by a whole number.
fn harmonic(
    mesh: &TetMesh,
    fem: &Fem,
    seam: &[usize],
    above: &[bool],
) -> Result<(Vec<[f64; 4]>, FieldStats), String> {
    let n = mesh.points.len();
    let mut on_seam = vec![false; mesh.tets.len()];
    for &k in seam {
        on_seam[k] = true;
    }
    let jump = |k: usize, a: usize| -> f64 {
        if on_seam[k] && above[mesh.tets[k][a]] {
            1.0
        } else {
            0.0
        }
    };
    // minimise the Dirichlet energy of (phi + jump): K phi = -K_t jump_t
    let mut b = vec![0.0; n];
    for &k in seam {
        let t = mesh.tets[k];
        for a in 0..4 {
            for c in 0..4 {
                b[t[a]] -= fem.volume[k] * fem.grads[k][a].dot(fem.grads[k][c]) * jump(k, c);
            }
        }
    }
    // no flux anywhere: the potential is free by a constant, pin one node
    let Some(pin) = (0..n).find(|&i| fem.used[i]) else {
        return Err("the mesh has no tetrahedron".into());
    };
    let fixed: Vec<Option<f64>> = (0..n)
        .map(|i| (!fem.used[i] || i == pin).then_some(0.0))
        .collect();
    let (phi, s) = sparse::solve(
        &fem.stiffness,
        &b,
        &fixed,
        None,
        super::TOLERANCE,
        super::iterations(n),
    );
    let mut stats = FieldStats::default();
    stats.add(s);
    let local = mesh
        .tets
        .iter()
        .enumerate()
        .map(|(k, t)| [0, 1, 2, 3].map(|a| phi[t[a]] + jump(k, a)))
        .collect();
    Ok((local, stats))
}

/// The three tetrahedra of a prism (`v[3]`, `v[4]`, `v[5]` across from
/// `v[0]`, `v[1]`, `v[2]`), every four-sided face cut by the diagonal
/// through its node of the smallest number.
fn prism(v: [usize; 6]) -> [[usize; 4]; 3] {
    const TURNS: [[usize; 6]; 6] = [
        [0, 1, 2, 3, 4, 5],
        [1, 2, 0, 4, 5, 3],
        [2, 0, 1, 5, 3, 4],
        [3, 5, 4, 0, 2, 1],
        [4, 3, 5, 1, 0, 2],
        [5, 4, 3, 2, 1, 0],
    ];
    let least = (0..6).min_by_key(|&i| v[i]).unwrap_or(0);
    let w = TURNS[least].map(|i| v[i]);
    if w[1].min(w[5]) < w[2].min(w[4]) {
        [
            [w[0], w[1], w[2], w[5]],
            [w[0], w[1], w[5], w[4]],
            [w[0], w[4], w[5], w[3]],
        ]
    } else {
        [
            [w[0], w[1], w[2], w[4]],
            [w[0], w[4], w[2], w[5]],
            [w[0], w[4], w[5], w[3]],
        ]
    }
}

struct Split {
    mesh: TetMesh,
    origin: Vec<(usize, usize, f64)>,
    cap_faces: usize,
    cap_area: f64,
}

/// Split the tetrahedra `cut` (number to the values of the four nodes: the
/// section is where they are zero, a node is above it when its value is
/// positive) and make the section's two sides boundary faces.
fn split(mesh: &TetMesh, cut: &HashMap<usize, [f64; 4]>) -> Result<Split, String> {
    let n = mesh.points.len();
    let mut points = mesh.points.clone();
    let mut origin: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 0.0)).collect();
    // 0: a node of the closed mesh, 1: on the section below, 2: above
    let mut side = vec![0u8; n];
    // the node of an edge on the section, below and above
    let mut on_edge: HashMap<(usize, usize), [usize; 2]> = HashMap::new();
    let mut tets = Vec::with_capacity(mesh.tets.len() + 5 * cut.len());
    for (k, t) in mesh.tets.iter().enumerate() {
        let Some(value) = cut.get(&k) else {
            tets.push(*t);
            continue;
        };
        let up: Vec<usize> = (0..4).filter(|&a| value[a] > 0.0).collect();
        let down: Vec<usize> = (0..4).filter(|&a| value[a] <= 0.0).collect();
        if up.is_empty() || down.is_empty() {
            return Err(format!("the section does not cross tetrahedron {k}"));
        }
        // the section's node on the edge from `lo` (below) to `hi` (above)
        let mut node = |lo: usize, hi: usize, copy: usize| -> usize {
            let key = (t[lo], t[hi]);
            if let Some(ids) = on_edge.get(&key) {
                return ids[copy];
            }
            let share = (-value[lo] / (value[hi] - value[lo])).clamp(CLEAR, 1.0 - CLEAR);
            let x = mesh.points[t[lo]] + (mesh.points[t[hi]] - mesh.points[t[lo]]) * share;
            let first = points.len();
            for s in [1u8, 2] {
                points.push(x);
                origin.push((t[lo], t[hi], share));
                side.push(s);
            }
            on_edge.insert(key, [first, first + 1]);
            first + copy
        };
        match (down.as_slice(), up.as_slice()) {
            (&[b0, b1, b2], &[a]) => {
                tets.push([t[a], node(b0, a, 1), node(b1, a, 1), node(b2, a, 1)]);
                tets.extend(prism([
                    t[b0],
                    t[b1],
                    t[b2],
                    node(b0, a, 0),
                    node(b1, a, 0),
                    node(b2, a, 0),
                ]));
            }
            (&[b], &[a0, a1, a2]) => {
                tets.push([t[b], node(b, a0, 0), node(b, a1, 0), node(b, a2, 0)]);
                tets.extend(prism([
                    t[a0],
                    t[a1],
                    t[a2],
                    node(b, a0, 1),
                    node(b, a1, 1),
                    node(b, a2, 1),
                ]));
            }
            (&[b0, b1], &[a0, a1]) => {
                tets.extend(prism([
                    t[a0],
                    node(b0, a0, 1),
                    node(b1, a0, 1),
                    t[a1],
                    node(b0, a1, 1),
                    node(b1, a1, 1),
                ]));
                tets.extend(prism([
                    t[b0],
                    node(b0, a0, 0),
                    node(b0, a1, 0),
                    t[b1],
                    node(b1, a0, 0),
                    node(b1, a1, 0),
                ]));
            }
            _ => return Err(format!("the section does not cross tetrahedron {k}")),
        }
    }
    // boundary faces: those of the closed mesh, cut where the section
    // meets them, and the two sides of the section
    let old: HashMap<[usize; 3], Role> = mesh
        .faces
        .iter()
        .map(|(f, r)| {
            let mut key = *f;
            key.sort_unstable();
            (key, *r)
        })
        .collect();
    let adjacent = neighbours(&tets);
    let mut faces = Vec::new();
    let mut caps: [Vec<[usize; 3]>; 2] = [Vec::new(), Vec::new()];
    for (k, t) in tets.iter().enumerate() {
        for a in 0..4 {
            if adjacent[k][a].is_some() {
                continue;
            }
            let face = face_key(t, a);
            if face.iter().all(|&v| side[v] == 1) {
                faces.push((face, Role::Outlet));
                caps[0].push(face);
                continue;
            }
            if face.iter().all(|&v| side[v] == 2) {
                faces.push((face, Role::Inlet));
                caps[1].push(face);
                continue;
            }
            // the nodes of the closed mesh the face lies between
            let mut span: Vec<usize> = face
                .iter()
                .flat_map(|&v| [origin[v].0, origin[v].1])
                .collect();
            span.sort_unstable();
            span.dedup();
            let role = <[usize; 3]>::try_from(span.as_slice())
                .ok()
                .and_then(|key| old.get(&key));
            match role {
                Some(&role) => faces.push((face, role)),
                None => {
                    return Err(
                        "the section leaves a face inside the mesh open; the mesh is not closed"
                            .into(),
                    );
                }
            }
        }
    }
    // each side of the section is one piece
    for cap in &caps {
        if cap.len() != caps[0].len() || !one_piece(cap) {
            return Err("the section is not one piece across the tube".into());
        }
    }
    let cap_area = caps[0]
        .iter()
        .map(|f| {
            0.5 * (points[f[1]] - points[f[0]])
                .cross(points[f[2]] - points[f[0]])
                .length()
        })
        .sum();
    Ok(Split {
        mesh: TetMesh {
            points,
            tets,
            faces,
        },
        origin,
        cap_faces: caps[0].len(),
        cap_area,
    })
}

/// Whether triangles hang together over their edges.
fn one_piece(faces: &[[usize; 3]]) -> bool {
    if faces.is_empty() {
        return false;
    }
    let mut at: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, f) in faces.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (f[i], f[(i + 1) % 3]);
            at.entry((a.min(b), a.max(b))).or_default().push(k);
        }
    }
    let mut seen = vec![false; faces.len()];
    seen[0] = true;
    let mut stack = vec![0];
    let mut reached = 1;
    while let Some(k) = stack.pop() {
        let f = faces[k];
        for i in 0..3 {
            let (a, b) = (f[i], f[(i + 1) % 3]);
            for &o in &at[&(a.min(b), a.max(b))] {
                if !seen[o] {
                    seen[o] = true;
                    reached += 1;
                    stack.push(o);
                }
            }
        }
    }
    reached == faces.len()
}

/// Cut a closed tube open at one section ([`Section`]). `mesh` has no
/// inlet and no outlet face. Refused when the mesh has no loop (a closed
/// chamber) with the reason.
pub fn cut_loop(mesh: &TetMesh, fem: &Fem, section: Section) -> Result<LoopCut, String> {
    if mesh
        .faces
        .iter()
        .any(|(_, r)| matches!(r, Role::Inlet | Role::Outlet))
    {
        return Err("the part has an opening; only a part without openings is cut open".into());
    }
    let adjacent = neighbours(&mesh.tets);
    // A function whose middle level crosses a loop in two sections: the
    // Fiedler vector for the spectral section, else the distance from a
    // seed node. One piece of that level that does not cut the mesh in
    // two is a section of the loop.
    let (f, mut stats) = match section {
        Section::Spectral => fiedler(mesh, fem, 40),
        Section::Harmonic | Section::Front => (
            front(mesh),
            FieldStats {
                iterations: 0,
                residual: 0.0,
                converged: true,
            },
        ),
    };
    let above: Vec<bool> = f.iter().map(|&v| v > 0.5).collect();
    let pieces = crossed_pieces(mesh, &adjacent, &above);
    let Some(seam) = pieces
        .iter()
        .find(|piece| is_section_of_a_loop(mesh, &crossing_edges(mesh, piece, &above)))
    else {
        return Err(
            "the part has no opening and is not a closed tube: no section of it leaves it in one piece"
                .into(),
        );
    };
    let done = |s: Split, split: usize, stats: FieldStats| LoopCut {
        mesh: s.mesh,
        origin: s.origin,
        split,
        cap_faces: s.cap_faces,
        cap_area: s.cap_area,
        stats,
    };
    match section {
        Section::Spectral | Section::Front => {
            let cut: HashMap<usize, [f64; 4]> = seam
                .iter()
                .map(|&k| (k, mesh.tets[k].map(|v| f[v] - 0.5)))
                .collect();
            Ok(done(split(mesh, &cut)?, cut.len(), stats))
        }
        Section::Harmonic => {
            let (local, s) = harmonic(mesh, fem, seam, &above)?;
            stats.iterations += s.iterations;
            stats.residual = stats.residual.max(s.residual);
            stats.converged &= s.converged;
            if !s.converged {
                return Err(format!(
                    "the potential round the loop did not converge (residual {:.1e})",
                    s.residual
                ));
            }
            // the tetrahedra a level crosses: their values span a whole
            // number above the level
            let crossed = |level: f64| -> HashMap<usize, [f64; 4]> {
                let mut cut = HashMap::new();
                for (k, u) in local.iter().enumerate() {
                    let w = u.map(|v| v - level);
                    let (lo, hi) = w
                        .iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
                            (a.min(v), b.max(v))
                        });
                    let whole = hi.ceil() - 1.0;
                    if lo <= whole {
                        cut.insert(k, w.map(|v| v - whole));
                    }
                }
                cut
            };
            // the level with the flattest section that is one piece: the
            // sweep's first and last stations lie in it, and a station at
            // an end of a sweep is put into its best plane
            let mut levels: Vec<(f64, f64)> = (0..LEVELS)
                .map(|j| {
                    let level = (j as f64 + 0.5) / LEVELS as f64;
                    (flatness(mesh, &crossed(level)), level)
                })
                .collect();
            levels.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
            let mut why = String::from("no level of the potential round the loop was tried");
            for (_, level) in levels {
                let cut = crossed(level);
                match split(mesh, &cut) {
                    Ok(s) => return Ok(done(s, cut.len(), stats)),
                    Err(e) => why = e,
                }
            }
            Err(why)
        }
    }
}

/// How far a section is from flat: the largest distance of its points
/// from their best plane over their largest distance from their centre.
fn flatness(mesh: &TetMesh, cut: &HashMap<usize, [f64; 4]>) -> f64 {
    let mut points = Vec::new();
    for (&k, value) in cut {
        let t = mesh.tets[k];
        for lo in 0..4 {
            for hi in 0..4 {
                if value[lo] <= 0.0 && value[hi] > 0.0 {
                    let share = -value[lo] / (value[hi] - value[lo]);
                    points.push(
                        mesh.points[t[lo]] + (mesh.points[t[hi]] - mesh.points[t[lo]]) * share,
                    );
                }
            }
        }
    }
    if points.len() < 3 {
        return f64::INFINITY;
    }
    let centre = points.iter().fold(Vec3::ZERO, |s, &p| s + p) / points.len() as f64;
    let reach = points
        .iter()
        .map(|&p| (p - centre).length())
        .fold(0.0, f64::max);
    let (_, off) = best_plane(&points);
    if reach > 0.0 {
        off / reach
    } else {
        f64::INFINITY
    }
}

/// The volume of a mesh.
pub fn volume(mesh: &TetMesh) -> f64 {
    mesh.tets
        .iter()
        .map(|t| {
            let p = t.map(|v| mesh.points[v]);
            ((p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0])) / 6.0).abs()
        })
        .sum()
}

/// The unit normal of the best plane through points and their largest
/// distance from it (for tests and the benchmark of the two sections).
pub fn best_plane(points: &[Vec3]) -> (Vec3, f64) {
    let n = points.len().max(1) as f64;
    let c = points.iter().fold(Vec3::ZERO, |s, &p| s + p) / n;
    // covariance, and its smallest eigenvector by inverse power steps of
    // the shifted matrix (trace - C has the plane's normal as its largest)
    let mut m = [[0.0f64; 3]; 3];
    for &p in points {
        let r = p - c;
        let r = [r.x, r.y, r.z];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += r[i] * r[j];
            }
        }
    }
    let trace = m[0][0] + m[1][1] + m[2][2];
    let mut v = [1.0, 1.0, 1.0];
    for _ in 0..200 {
        let mut w = [0.0; 3];
        for i in 0..3 {
            w[i] = trace * v[i] - (m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2]);
        }
        let len = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        if len.is_nan() || len <= 0.0 {
            break;
        }
        v = [w[0] / len, w[1] / len, w[2] / len];
    }
    let normal = Vec3::new(v[0], v[1], v[2]);
    let off = points
        .iter()
        .map(|&p| (p - c).dot(normal).abs())
        .fold(0.0, f64::max);
    (normal, off)
}

/// A structured mesh of a closed ring of square section, for tests and
/// the benchmark of the two sections: `around` cells round a circle of
/// radius `radius(angle)` to the section's centre, `across` cells over
/// the section's side `side(angle)`, lifted by `lift(angle)`; six
/// tetrahedra per cell, every boundary face a wall.
pub fn ring(
    around: usize,
    across: usize,
    radius: impl Fn(f64) -> f64,
    side: impl Fn(f64) -> f64,
    lift: impl Fn(f64) -> f64,
) -> TetMesh {
    let id = |i: usize, j: usize, k: usize| ((i % around) * (across + 1) + j) * (across + 1) + k;
    let mut points = Vec::new();
    for i in 0..around {
        let phi = std::f64::consts::TAU * i as f64 / around as f64;
        for j in 0..=across {
            for k in 0..=across {
                let (u, v) = (
                    (j as f64 / across as f64 - 0.5) * side(phi),
                    (k as f64 / across as f64 - 0.5) * side(phi),
                );
                let r = radius(phi) + u;
                points.push(Vec3::new(r * phi.cos(), r * phi.sin(), lift(phi) + v));
            }
        }
    }
    let mut tets = Vec::new();
    for i in 0..around {
        for j in 0..across {
            for k in 0..across {
                let c = [
                    id(i, j, k),
                    id(i + 1, j, k),
                    id(i + 1, j + 1, k),
                    id(i, j + 1, k),
                    id(i, j, k + 1),
                    id(i + 1, j, k + 1),
                    id(i + 1, j + 1, k + 1),
                    id(i, j + 1, k + 1),
                ];
                for t in [
                    [0, 1, 2, 6],
                    [0, 2, 3, 6],
                    [0, 3, 7, 6],
                    [0, 7, 4, 6],
                    [0, 4, 5, 6],
                    [0, 5, 1, 6],
                ] {
                    tets.push(t.map(|a| c[a]));
                }
            }
        }
    }
    let adjacent = neighbours(&tets);
    let mut faces = Vec::new();
    for (k, t) in tets.iter().enumerate() {
        for a in 0..4 {
            if adjacent[k][a].is_none() {
                faces.push((face_key(t, a), Role::Wall));
            }
        }
    }
    TetMesh {
        points,
        tets,
        faces,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::potential;

    fn torus() -> TetMesh {
        ring(48, 4, |_| 3.0, |_| 1.0, |_| 0.0)
    }

    fn cap_nodes(mesh: &TetMesh, role: Role) -> Vec<usize> {
        let mut nodes: Vec<usize> = mesh
            .faces
            .iter()
            .filter(|(_, r)| *r == role)
            .flat_map(|(f, _)| *f)
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        nodes
    }

    // Invariant: a closed ring is cut open at one section into an open
    // tube of the same volume, with an inlet and an outlet on the same
    // surface, and the potential from the one to the other runs one way
    // round the ring; the harmonic and the spectral section are flat, and
    // the potential is the angle round the ring. A section that cut the
    // ring in two (both pieces of a front or both nodal sections of the
    // Fiedler vector), a prism cut with a diagonal its neighbour does not
    // share (a face left open inside), or caps with the sides swapped (the
    // potential running both ways from the cut) break it. No other test
    // cuts a mesh.
    #[test]
    fn ring_is_cut_open_at_one_section() {
        let mesh = torus();
        let fem = Fem::new(&mesh).unwrap();
        for section in [Section::Harmonic, Section::Front, Section::Spectral] {
            let cut = cut_loop(&mesh, &fem, section).unwrap();
            assert!(cut.stats.converged, "{section:?}");
            // a front is no plane across the tube; the other two are
            let flat = section != Section::Front;
            // the section crosses one layer of cells, more or less
            assert!(
                cut.split >= 6 * 16 / 2 && (!flat || cut.split <= 2 * 6 * 16),
                "{}",
                cut.split
            );
            let (v0, v1) = (volume(&mesh), volume(&cut.mesh));
            assert!((v1 - v0).abs() < 1e-9 * v0, "{section:?}: {v0} {v1}");
            // both sides of the section: the same nodes in space, a flat
            // surface of the section's area
            let (inlet, outlet) = (
                cap_nodes(&cut.mesh, Role::Inlet),
                cap_nodes(&cut.mesh, Role::Outlet),
            );
            assert_eq!(inlet.len(), outlet.len());
            assert!(inlet.len() >= 25, "{}", inlet.len());
            let at = |nodes: &[usize]| -> Vec<Vec3> {
                nodes.iter().map(|&v| cut.mesh.points[v]).collect()
            };
            let (normal, off) = best_plane(&at(&inlet));
            assert!(
                !flat || off < 0.05,
                "{section:?}: the section is {off} off its plane"
            );
            assert!(
                if flat {
                    (cut.cap_area - 1.0).abs() < 0.05
                } else {
                    cut.cap_area > 1.0
                },
                "{section:?}: {}",
                cut.cap_area
            );
            for (a, b) in inlet.iter().zip(&outlet) {
                assert_eq!(cut.origin[*a], cut.origin[*b]);
                assert!((cut.mesh.points[*a] - cut.mesh.points[*b]).length() == 0.0);
            }
            // the plane holds the ring's axis: its normal has no z part
            // and is square to the radius
            let c = at(&inlet).iter().fold(Vec3::ZERO, |s, &p| s + p) / inlet.len() as f64;
            let radial = Vec3::new(c.x, c.y, 0.0) / c.x.hypot(c.y);
            assert!(
                !flat || (normal.z.abs() < 0.05 && normal.dot(radial).abs() < 0.05),
                "{normal:?}"
            );
            // the potential of the cut mesh is the angle from the section
            let cut_fem = Fem::new(&cut.mesh).unwrap();
            let (p, s) = potential(&cut.mesh, &cut_fem).unwrap();
            assert!(s.converged);
            let start = c.y.atan2(c.x);
            let mut turn: f64 = 0.0;
            let mut worst: f64 = 0.0;
            for (i, x) in cut.mesh.points.iter().enumerate() {
                let angle = (x.y.atan2(x.x) - start).rem_euclid(std::f64::consts::TAU)
                    / std::f64::consts::TAU;
                // near the section the angle is 0 or 1; away from it the
                // potential tells which way round the loop runs
                if (0.2..0.3).contains(&angle) {
                    turn += p[i] - 0.5;
                }
                let either = (p[i] - angle).abs().min((p[i] - (1.0 - angle)).abs());
                worst = worst.max(either);
            }
            assert!(
                !flat || worst < 0.02,
                "{section:?}: potential off the angle by {worst}"
            );
            assert!(
                turn.abs() > 1.0,
                "{section:?}: the potential does not run one way"
            );
        }
    }

    // Invariant: a closed part that is not a tube round a loop is refused
    // with the reason, and so is a part with an opening. A cut that took
    // the one nodal section of a closed box would hand the regions a mesh
    // in two pieces with an inlet on one and an outlet on the other.
    #[test]
    fn a_part_without_a_loop_is_refused() {
        let mut mesh = crate::fields::tests::box_mesh(3, 3);
        let fem = Fem::new(&mesh).unwrap();
        let e = cut_loop(&mesh, &fem, Section::Harmonic).unwrap_err();
        assert!(e.contains("has an opening"), "{e}");
        for f in &mut mesh.faces {
            f.1 = Role::Wall;
        }
        for section in [Section::Harmonic, Section::Front, Section::Spectral] {
            let e = cut_loop(&mesh, &fem, section).unwrap_err();
            assert!(e.contains("not a closed tube"), "{e}");
        }
    }

    // Invariant: the three tetrahedra of a prism fill it, and a four-sided
    // face is cut by the diagonal through its smallest node whichever way
    // round the prism is given, so two prisms that share the face cut it
    // alike. The ring test would report a wrong table only as "a face
    // inside the mesh open".
    #[test]
    fn prism_is_cut_by_the_diagonals_through_the_smallest_nodes() {
        let at = |v: usize| -> Vec3 {
            // nodes 10.. : a unit prism, numbered by the list below
            let base = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)];
            let i = v % 3;
            Vec3::new(base[i].0, base[i].1, (v / 3) as f64)
        };
        // every numbering of the six corners that keeps the prism
        let ids = [7usize, 3, 9, 4, 8, 1];
        let turns: [[usize; 6]; 6] = [
            [0, 1, 2, 3, 4, 5],
            [1, 2, 0, 4, 5, 3],
            [2, 0, 1, 5, 3, 4],
            [3, 5, 4, 0, 2, 1],
            [4, 3, 5, 1, 0, 2],
            [5, 4, 3, 2, 1, 0],
        ];
        let mut diagonals: Vec<Vec<(usize, usize)>> = Vec::new();
        for turn in turns {
            // corner c of the prism has the number ids[c]
            let tets = prism(turn.map(|c| ids[c]));
            let corner = |id: usize| ids.iter().position(|&x| x == id).unwrap();
            let mut total = 0.0;
            let mut edges = Vec::new();
            for t in tets {
                let p = t.map(|id| at(corner(id)));
                total += ((p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0])) / 6.0).abs();
                for a in 0..4 {
                    for b in a + 1..4 {
                        let (i, j) = (corner(t[a]), corner(t[b]));
                        // a diagonal joins two corners of different
                        // triangles that are not across from each other
                        if i / 3 != j / 3 && i % 3 != j % 3 {
                            edges.push((t[a].min(t[b]), t[a].max(t[b])));
                        }
                    }
                }
            }
            assert!((total - 0.5).abs() < 1e-12, "{total}");
            edges.sort_unstable();
            edges.dedup();
            assert_eq!(edges.len(), 3);
            diagonals.push(edges);
        }
        assert!(
            diagonals.iter().all(|d| *d == diagonals[0]),
            "{diagonals:?}"
        );
        // each through the smallest number of its face
        for (a, b) in &diagonals[0] {
            let corner = |id: usize| ids.iter().position(|&x| x == id).unwrap();
            let (i, j) = (corner(*a), corner(*b));
            let face = [ids[i], ids[j], ids[(i + 3) % 6], ids[(j + 3) % 6]];
            assert_eq!(*a, *face.iter().min().unwrap());
        }
    }
}
