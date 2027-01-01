//! The run report of `kofl mesh` (FE-10, FE-11, HEAL-10): one
//! human-readable TOML file per run, for the engineer and for MurmelCraft's
//! problem-zone view. On success: the surface's BLAKE3, per small feature
//! what was done, the cell size reached and the wall layers there, the
//! cells within two cell sizes of it (count, worst non-orthogonality and
//! skewness, faces over 70° and 80°), the places with poor faces away from
//! every feature, and per marked line whether the wall follows it (kept)
//! or how far the wall passes it (relaxed). On failure: the code, the
//! message, the last stage that finished and the nearest small feature and
//! line by number and place.

use mesh_io::handoff::HandoffMesh;
use serde::Serialize;
use serde_json::Value;
use std::collections::HashMap;

type P = [f64; 3];

/// A marked line with its points (by the surface file's number, or the
/// mesher's own proposal's).
#[derive(Clone, Debug)]
pub(crate) struct LinePoints {
    pub number: usize,
    pub keep: bool,
    pub points: Vec<P>,
}

pub(crate) fn lines_to_json(lines: &[LinePoints]) -> Value {
    Value::Array(
        lines
            .iter()
            .map(|l| serde_json::json!([l.number, l.keep, l.points]))
            .collect(),
    )
}

pub(crate) fn lines_from_json(v: &Value) -> Vec<LinePoints> {
    v.as_array().map_or(Vec::new(), |a| {
        a.iter()
            .filter_map(|e| {
                Some(LinePoints {
                    number: e.get(0)?.as_u64()? as usize,
                    keep: e.get(1)?.as_bool()?,
                    points: serde_json::from_value(e.get(2)?.clone()).ok()?,
                })
            })
            .collect()
    })
}

/// A small feature as the report names it.
#[derive(Clone, Debug, Serialize)]
pub(crate) struct Place {
    pub number: usize,
    pub kind: String,
    pub at: P,
    pub size: f64,
    pub cell: f64,
    /// relax, resolve, stop or cap
    pub action: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    pub by_hand: bool,
}

impl Place {
    pub(crate) fn of_stored(s: &crate::features::StoredSmall) -> Self {
        use mesh_features::Action;
        let (action, cell_size) = match s.feature.action {
            Action::Relax => ("relax", None),
            Action::Resolve { size } => ("resolve", Some(size)),
            Action::Stop => ("stop", None),
            Action::Cap => ("cap", None),
        };
        Self {
            number: s.number,
            kind: kind_name(s.feature.kind).into(),
            at: s.feature.location,
            size: s.feature.size,
            cell: s.feature.cell,
            action: action.into(),
            cell_size,
            by_hand: s.by_hand,
        }
    }

    /// From an entry of `scaffold.build.feature_lines.small_features`.
    pub(crate) fn of_report(v: &Value) -> Option<Self> {
        let p = v["location"].as_array()?;
        let at = [
            p.first()?.as_f64()?,
            p.get(1)?.as_f64()?,
            p.get(2)?.as_f64()?,
        ];
        let (action, cell_size) = match &v["action"] {
            Value::String(s) => (s.clone(), None),
            o => ("resolve".to_string(), o["resolve"].as_f64()),
        };
        Some(Self {
            number: v["number"].as_u64()? as usize,
            kind: v["kind"].as_str()?.replace(' ', "_"),
            at,
            size: v["size"].as_f64()?,
            cell: v["cell"].as_f64()?,
            action,
            cell_size,
            by_hand: v["action"]["set"] == "by hand",
        })
    }
}

fn kind_name(k: mesh_features::Kind) -> &'static str {
    use mesh_features::Kind;
    match k {
        Kind::ShortLine => "short_line",
        Kind::LooseSharpLine => "loose_sharp_line",
        Kind::NarrowFace => "narrow_face",
        Kind::ThinGap => "thin_gap",
        Kind::ThinWall => "thin_wall",
    }
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}
fn distance(a: P, b: P) -> f64 {
    norm(sub(a, b))
}

fn segment_distance(p: P, a: P, b: P) -> f64 {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    let t = if l2 > 0.0 {
        (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    distance(p, [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]])
}

/// Distance of `p` to the triangle `abc` (closest point, Ericson 2005).
fn triangle_distance(p: P, a: P, b: P, c: P) -> f64 {
    let n = cross(sub(b, a), sub(c, a));
    let nn = dot(n, n);
    if nn > 0.0 {
        let ap = sub(p, a);
        let h = dot(ap, n) / nn;
        let q = [p[0] - h * n[0], p[1] - h * n[1], p[2] - h * n[2]];
        let inside = [(a, b), (b, c), (c, a)]
            .iter()
            .all(|&(u, v)| dot(cross(sub(v, u), sub(q, u)), n) >= 0.0);
        if inside {
            return h.abs() * nn.sqrt();
        }
    }
    segment_distance(p, a, b)
        .min(segment_distance(p, b, c))
        .min(segment_distance(p, c, a))
}

/// The triangles of a surface in a uniform grid, for nearest queries.
struct Grid<'a> {
    points: &'a [P],
    triangles: &'a [[usize; 3]],
    cell: f64,
    cells: HashMap<[i64; 3], Vec<u32>>,
}

impl<'a> Grid<'a> {
    fn new(points: &'a [P], triangles: &'a [[usize; 3]]) -> Self {
        let mut total = 0.0;
        for t in triangles {
            total += distance(points[t[0]], points[t[1]]);
        }
        let cell = (2.0 * total / triangles.len().max(1) as f64).max(1e-12);
        let mut cells: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        for (i, t) in triangles.iter().enumerate() {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &v in t {
                for k in 0..3 {
                    lo[k] = lo[k].min(points[v][k]);
                    hi[k] = hi[k].max(points[v][k]);
                }
            }
            let (a, b) = (index(lo, cell), index(hi, cell));
            for x in a[0]..=b[0] {
                for y in a[1]..=b[1] {
                    for z in a[2]..=b[2] {
                        cells.entry([x, y, z]).or_default().push(i as u32);
                    }
                }
            }
        }
        Self {
            points,
            triangles,
            cell,
            cells,
        }
    }

    /// The smallest of `measure` over the triangles near `p`, searched in
    /// growing shells of cells up to `reach`; infinity when none is so near.
    fn nearest(&self, p: P, reach: f64, measure: impl Fn(&[usize; 3]) -> f64) -> f64 {
        let c = index(p, self.cell);
        let rings = (reach / self.cell).ceil().max(1.0) as i64 + 1;
        let mut best = f64::INFINITY;
        for r in 0..=rings {
            // every cell of ring r is at least (r - 1) cells away
            if best <= (r - 1).max(0) as f64 * self.cell {
                break;
            }
            for x in -r..=r {
                for y in -r..=r {
                    for z in -r..=r {
                        if x.abs().max(y.abs()).max(z.abs()) != r {
                            continue;
                        }
                        if let Some(list) = self.cells.get(&[c[0] + x, c[1] + y, c[2] + z]) {
                            for &t in list {
                                best = best.min(measure(&self.triangles[t as usize]));
                            }
                        }
                    }
                }
            }
        }
        best
    }

    fn to_surface(&self, p: P, reach: f64) -> f64 {
        self.nearest(p, reach, |t| {
            triangle_distance(p, self.points[t[0]], self.points[t[1]], self.points[t[2]])
        })
    }

    fn to_edges(&self, p: P, reach: f64) -> f64 {
        self.nearest(p, reach, |t| {
            let [a, b, c] = t.map(|v| self.points[v]);
            segment_distance(p, a, b)
                .min(segment_distance(p, b, c))
                .min(segment_distance(p, c, a))
        })
    }
}

fn index(p: P, cell: f64) -> [i64; 3] {
    p.map(|x| (x / cell).floor() as i64)
}

/// Per marked line: a kept line is followed when every point of it and
/// the middle of every segment lie within `follow` of a wall edge; a
/// relaxed line gets the largest distance of the wall from it. Distances
/// beyond `reach` are given as `reach` with `beyond` set.
pub(crate) fn line_check(
    lines: &[LinePoints],
    wall_points: &[P],
    wall_triangles: &[[usize; 3]],
    follow: f64,
    reach: f64,
) -> Value {
    let grid = Grid::new(wall_points, wall_triangles);
    let mut out = Vec::new();
    for line in lines {
        let mut samples: Vec<P> = line.points.clone();
        samples.extend(
            line.points
                .windows(2)
                .map(|w| [0, 1, 2].map(|k| 0.5 * (w[0][k] + w[1][k]))),
        );
        let worst = samples
            .iter()
            .map(|&p| {
                if line.keep {
                    grid.to_edges(p, reach)
                } else {
                    grid.to_surface(p, reach)
                }
            })
            .fold(0.0, f64::max);
        let length: f64 = line.points.windows(2).map(|w| distance(w[0], w[1])).sum();
        let mut entry = serde_json::json!({
            "number": line.number,
            "class": if line.keep { "keep" } else { "relax" },
            "length": length,
            "max_distance": worst.min(reach),
        });
        if worst > reach {
            entry["beyond"] = Value::Bool(true);
        }
        if line.keep {
            entry["follows"] = Value::Bool(worst <= follow);
        }
        out.push(entry);
    }
    Value::Array(out)
}

/// Quality of the interior faces: non-orthogonality (degrees) and
/// skewness (distance of the face centre from where the line between the
/// cell centres crosses the face plane, over the length of that line).
/// Several faces between the same two cells are one face to the solver
/// (FC-14): they are judged by the sum of their area vectors and count once.
pub(crate) struct FaceQuality {
    pub non_orthogonality: Vec<f64>,
    pub skewness: Vec<f64>,
    pub owner: Vec<usize>,
    pub neighbour: Vec<usize>,
    /// Centre and cbrt(volume) of every cell.
    pub centre: Vec<P>,
    pub size: Vec<f64>,
}

impl FaceQuality {
    pub(crate) fn of(mesh: &HandoffMesh) -> Self {
        let cells = mesh.cell_volumes();
        let centre: Vec<P> = cells.iter().map(|(_, c)| [c.x, c.y, c.z]).collect();
        let size: Vec<f64> = cells.iter().map(|(v, _)| v.max(0.0).cbrt()).collect();
        let n = mesh.neighbour.len();
        let mut q = Self {
            non_orthogonality: Vec::with_capacity(n),
            skewness: Vec::with_capacity(n),
            owner: Vec::with_capacity(n),
            neighbour: Vec::with_capacity(n),
            centre,
            size,
        };
        let mut rest: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut follows = vec![false; n];
        for faces in mesh.shared_by_several() {
            for &f in &faces[1..] {
                follows[f] = true;
            }
            rest.insert(faces[0], faces);
        }
        // area-weighted centre and normal of a face (fan from the mean of
        // its corners), the normal out of its owner
        let measure = |f: usize| {
            let ring: Vec<P> = mesh
                .face(f)
                .iter()
                .map(|&v| {
                    let p = mesh.points[v];
                    [p.x, p.y, p.z]
                })
                .collect();
            let mut mean = [0.0; 3];
            for p in &ring {
                for k in 0..3 {
                    mean[k] += p[k] / ring.len() as f64;
                }
            }
            let (mut normal, mut centre, mut area) = ([0.0; 3], [0.0; 3], 0.0);
            for k in 0..ring.len() {
                let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                let t = cross(sub(a, mean), sub(b, mean));
                let w = 0.5 * norm(t);
                for i in 0..3 {
                    normal[i] += 0.5 * t[i];
                    centre[i] += w * (mean[i] + a[i] + b[i]) / 3.0;
                }
                area += w;
            }
            let centre = if area > 0.0 {
                centre.map(|x| x / area)
            } else {
                mean
            };
            (normal, centre)
        };
        for f in (0..n).filter(|&f| !follows[f]) {
            let (mut normal, mut centre) = measure(f);
            if let Some(faces) = rest.get(&f) {
                let parts: Vec<(P, P)> = (faces.iter())
                    .map(|&g| {
                        let (s, c) = measure(g);
                        let turn = if mesh.owner[g] == mesh.owner[f] {
                            1.0
                        } else {
                            -1.0
                        };
                        (s.map(|x| turn * x), c)
                    })
                    .collect();
                normal = [0, 1, 2].map(|k| parts.iter().map(|p| p.0[k]).sum());
                let (mut sum, mut all) = ([0.0; 3], 0.0);
                for (s, c) in &parts {
                    let w = dot(*s, normal).max(0.0);
                    sum = [0, 1, 2].map(|k| sum[k] + w * c[k]);
                    all += w;
                }
                if all > 0.0 {
                    centre = sum.map(|x| x / all);
                }
            }
            let (o, m) = (mesh.owner[f], mesh.neighbour[f]);
            let d = sub(q.centre[m], q.centre[o]);
            let (ln, ld) = (norm(normal), norm(d));
            let (angle, skew) = if ln > 0.0 && ld > 0.0 {
                let c = (dot(normal, d) / (ln * ld)).clamp(-1.0, 1.0);
                let dn = dot(d, normal);
                let skew = if dn.abs() > 0.0 {
                    let t = dot(sub(centre, q.centre[o]), normal) / dn;
                    let hit = [0, 1, 2].map(|k| q.centre[o][k] + t * d[k]);
                    distance(hit, centre) / ld
                } else {
                    f64::INFINITY
                };
                (c.acos().to_degrees(), skew)
            } else {
                (90.0, f64::INFINITY)
            };
            q.non_orthogonality.push(angle);
            q.skewness.push(skew);
            q.owner.push(o);
            q.neighbour.push(m);
        }
        q
    }
}

#[derive(Serialize)]
struct Near {
    cells: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    worst_non_orthogonality_deg: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    worst_skewness: Option<f64>,
    faces_over_70_deg: usize,
    faces_over_80_deg: usize,
}

#[derive(Serialize)]
struct FeatureEntry {
    #[serde(flatten)]
    place: Place,
    /// Median cbrt(volume) of the core cells within the feature's size.
    #[serde(skip_serializing_if = "Option::is_none")]
    cell_size_reached: Option<f64>,
    /// Layers of the wall cells there (the most layer steps of a cell).
    wall_layers: usize,
    near: Near,
}

#[derive(Serialize)]
struct PoorPlace {
    at: P,
    worst_non_orthogonality_deg: f64,
    faces_over_70_deg: usize,
    faces_over_80_deg: usize,
}

#[derive(Serialize)]
struct Totals {
    cells: usize,
    interior_faces: usize,
    worst_non_orthogonality_deg: f64,
    worst_skewness: f64,
    faces_over_70_deg: usize,
    faces_over_80_deg: usize,
}

#[derive(Serialize)]
struct Success<'a> {
    format: &'static str,
    format_version: &'static str,
    outcome: &'static str,
    surface_blake3: &'a str,
    marks: &'a str,
    mesh: Totals,
    small_features: Vec<FeatureEntry>,
    poor_places: Vec<PoorPlace>,
    lines: Vec<toml::Value>,
}

/// Places with poor faces that lie farther than this many local cell
/// sizes from every small feature are listed apart.
const NEAR_CELLS: f64 = 2.0;
/// Most poor places listed.
const MOST_PLACES: usize = 20;

/// The report of a mesh that was built. `layers` holds the layer step of
/// every cell of `mesh` (0 in the core) or is empty when unknown.
#[allow(clippy::too_many_arguments)]
pub(crate) fn success(
    surface_blake3: &str,
    marks: &str,
    mesh: &HandoffMesh,
    layers: &[usize],
    places: Vec<Place>,
    lines: &[LinePoints],
    follow: f64,
    reach: f64,
) -> Result<String, String> {
    let q = FaceQuality::of(mesh);
    // the boundary of the mesh, its polygons as fans
    let points: Vec<P> = mesh.points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let mut triangles = Vec::new();
    for f in mesh.neighbour.len()..mesh.owner.len() {
        let ring = mesh.face(f);
        for k in 1..ring.len().saturating_sub(1) {
            triangles.push([ring[0], ring[k], ring[k + 1]]);
        }
    }
    let lines = if lines.is_empty() || triangles.is_empty() {
        Value::Array(Vec::new())
    } else {
        line_check(lines, &points, &triangles, follow, reach)
    };
    let cells = q.centre.len();
    let layer = |c: usize| {
        if layers.len() == cells { layers[c] } else { 0 }
    };
    let mut small = Vec::new();
    let mut near_any = vec![false; cells];
    for place in places {
        let radius = NEAR_CELLS * place.cell.max(place.size);
        let reach = place.size.max(place.cell);
        let mut inside = vec![false; cells];
        let mut sizes = Vec::new();
        let mut wall_layers = 0;
        let mut count = 0;
        for c in 0..cells {
            let d = distance(q.centre[c], place.at);
            if d <= radius {
                inside[c] = true;
                near_any[c] = true;
                count += 1;
            }
            if d <= reach {
                wall_layers = wall_layers.max(layer(c));
                if layer(c) == 0 {
                    sizes.push(q.size[c]);
                }
            }
        }
        let mut near = Near {
            cells: count,
            worst_non_orthogonality_deg: None,
            worst_skewness: None,
            faces_over_70_deg: 0,
            faces_over_80_deg: 0,
        };
        for f in 0..q.owner.len() {
            if !(inside[q.owner[f]] || inside[q.neighbour[f]]) {
                continue;
            }
            let a = q.non_orthogonality[f];
            near.worst_non_orthogonality_deg = Some(
                near.worst_non_orthogonality_deg
                    .map_or(a, |w: f64| w.max(a)),
            );
            if q.skewness[f].is_finite() {
                near.worst_skewness = Some(
                    near.worst_skewness
                        .map_or(q.skewness[f], |w: f64| w.max(q.skewness[f])),
                );
            }
            near.faces_over_70_deg += usize::from(a > 70.0);
            near.faces_over_80_deg += usize::from(a > 80.0);
        }
        sizes.sort_by(f64::total_cmp);
        small.push(FeatureEntry {
            place,
            cell_size_reached: sizes.get(sizes.len() / 2).copied(),
            wall_layers,
            near,
        });
    }
    // poor faces away from every feature, worst first, gathered into
    // places a few cells wide
    let mut poor: Vec<usize> = (0..q.owner.len())
        .filter(|&f| {
            q.non_orthogonality[f] > 70.0 && !near_any[q.owner[f]] && !near_any[q.neighbour[f]]
        })
        .collect();
    poor.sort_by(|&a, &b| q.non_orthogonality[b].total_cmp(&q.non_orthogonality[a]));
    let mut places: Vec<(PoorPlace, f64)> = Vec::new();
    for f in poor {
        let o = q.owner[f];
        let at = q.centre[o];
        let a = q.non_orthogonality[f];
        let full = places.len() >= MOST_PLACES;
        match places.iter_mut().find(|(p, r)| distance(p.at, at) <= *r) {
            Some((p, _)) => {
                p.faces_over_70_deg += 1;
                p.faces_over_80_deg += usize::from(a > 80.0);
            }
            None if !full => places.push((
                PoorPlace {
                    at,
                    worst_non_orthogonality_deg: a,
                    faces_over_70_deg: 1,
                    faces_over_80_deg: usize::from(a > 80.0),
                },
                4.0 * NEAR_CELLS * q.size[o],
            )),
            None => {}
        }
    }
    let worst = |v: &[f64]| {
        v.iter()
            .copied()
            .filter(|x| x.is_finite())
            .fold(0.0, f64::max)
    };
    let lines = match &lines {
        Value::Array(a) => a
            .iter()
            .filter_map(|v| toml::Value::try_from(v).ok())
            .collect(),
        _ => Vec::new(),
    };
    let report = Success {
        format: "koflcraft.run-report",
        format_version: "1.0",
        outcome: "meshed",
        surface_blake3,
        marks,
        mesh: Totals {
            cells,
            interior_faces: mesh.neighbour.len(),
            worst_non_orthogonality_deg: worst(&q.non_orthogonality),
            worst_skewness: worst(&q.skewness),
            faces_over_70_deg: q.non_orthogonality.iter().filter(|&&a| a > 70.0).count(),
            faces_over_80_deg: q.non_orthogonality.iter().filter(|&&a| a > 80.0).count(),
        },
        small_features: small,
        poor_places: places.into_iter().map(|(p, _)| p).collect(),
        lines,
    };
    toml::to_string_pretty(&report).map_err(|e| e.to_string())
}

#[derive(Serialize)]
struct Nearest<T: Serialize> {
    distance: f64,
    #[serde(flatten)]
    item: T,
}

#[derive(Serialize)]
struct NearLine {
    number: usize,
    class: &'static str,
    at: P,
}

#[derive(Serialize)]
struct Failure<'a> {
    format: &'static str,
    format_version: &'static str,
    outcome: &'static str,
    surface_blake3: &'a str,
    code: &'a str,
    message: &'a str,
    /// The last stage that finished before the failure.
    after_stage: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    at: Option<P>,
    #[serde(skip_serializing_if = "Option::is_none")]
    nearest_small_feature: Option<Nearest<Place>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    nearest_line: Option<Nearest<NearLine>>,
    small_features: Vec<Place>,
}

/// The first point "(x, y, z)" a message names.
pub(crate) fn place_in(message: &str) -> Option<P> {
    let mut rest = message;
    while let Some(open) = rest.find('(') {
        let tail = &rest[open + 1..];
        let Some(close) = tail.find(')') else { break };
        let parts: Vec<f64> = tail[..close]
            .split(',')
            .filter_map(|s| s.trim().parse().ok())
            .collect();
        if parts.len() == 3 && tail[..close].split(',').count() == 3 {
            return Some([parts[0], parts[1], parts[2]]);
        }
        rest = &tail[close..];
    }
    None
}

/// The report of a run that failed.
pub(crate) fn failure(
    surface_blake3: &str,
    code: &str,
    message: &str,
    after_stage: &str,
    places: Vec<Place>,
    lines: &[LinePoints],
) -> Result<String, String> {
    let at = place_in(message);
    // a message that names a small feature by number names the mesher's
    // own; the place is what both agree on
    let nearest_small_feature = at.and_then(|p| {
        places
            .iter()
            .map(|f| (distance(f.at, p), f))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(d, f)| Nearest {
                distance: d,
                item: f.clone(),
            })
    });
    let nearest_line = at.and_then(|p| {
        lines
            .iter()
            .flat_map(|l| l.points.iter().map(move |&q| (distance(q, p), l, q)))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(d, l, q)| Nearest {
                distance: d,
                item: NearLine {
                    number: l.number,
                    class: if l.keep { "keep" } else { "relax" },
                    at: q,
                },
            })
    });
    let report = Failure {
        format: "koflcraft.run-report",
        format_version: "1.0",
        outcome: "failed",
        surface_blake3,
        code,
        message,
        after_stage,
        at,
        nearest_small_feature,
        nearest_line,
        small_features: places,
    };
    toml::to_string_pretty(&report).map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_core::geometry::Vec3;
    use mesh_io::handoff::patches_from_names;

    #[test]
    fn a_message_names_its_place() {
        assert_eq!(
            place_in("the gap 1 of width 0.5 at (1.0, -2.5, 3) cannot be capped (Open)"),
            Some([1.0, -2.5, 3.0])
        );
        assert_eq!(place_in("no place (here)"), None);
    }

    /// Keep rule (SW-18). Invariant: the several faces between two cells
    /// are judged as the one face the solver takes them for (FC-14).
    /// Failure: on the T-junction the hex cut core was reported with 115
    /// degrees, 69 as the solver sees it. Other guard: none.
    #[test]
    fn faces_between_the_same_two_cells_are_one_face() {
        // two cells over each other in the unit cube, the face between them
        // stepped from z = 0.4 to z = 0.6 with a riser that leans back
        let step = [(0.0, 0.4), (0.5, 0.4), (0.4, 0.6), (1.0, 0.6)];
        let mut points = Vec::new();
        for y in [0.0, 1.0] {
            points.extend([Vec3::new(0.0, y, 0.0), Vec3::new(1.0, y, 0.0)]);
            points.extend(step.map(|(x, z)| Vec3::new(x, y, z)));
            points.extend([Vec3::new(0.0, y, 1.0), Vec3::new(1.0, y, 1.0)]);
        }
        let between = [2, 3, 4].map(|i| vec![i, i + 1, i + 9, i + 8]);
        let below = vec![
            vec![0, 1, 5, 4, 3, 2],
            vec![10, 11, 12, 13, 9, 8],
            vec![0, 8, 9, 1],
            vec![1, 9, 13, 5],
            vec![0, 2, 10, 8],
        ];
        let above = vec![
            vec![2, 3, 4, 5, 7, 6],
            vec![14, 15, 13, 12, 11, 10],
            vec![5, 13, 15, 7],
            vec![2, 6, 14, 10],
            vec![6, 7, 15, 14],
        ];
        let owner = [vec![0; 3 + below.len()], vec![1; above.len()]].concat();
        let rings = [between.to_vec(), below, above].concat();
        let mut offsets = vec![0];
        for r in &rings {
            offsets.push(offsets[offsets.len() - 1] + r.len());
        }
        let mesh = HandoffMesh::from_faces(
            points,
            offsets,
            rings.concat(),
            owner,
            vec![1; 3],
            vec![0; 10],
            vec![0; 2],
            vec!["fluid".into()],
            patches_from_names(&["side"]),
        )
        .unwrap();
        let q = FaceQuality::of(&mesh);
        assert_eq!(q.non_orthogonality.len(), 1);
        // (the riser alone has more than 90 degrees)
        assert!(q.non_orthogonality[0] < 30.0, "{:?}", q.non_orthogonality);
    }

    /// A kept line along an edge of a unit square of two triangles is
    /// followed; a line across the middle of a triangle is 0 from the
    /// surface but not on an edge.
    #[test]
    fn lines_on_edges_are_followed() {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let triangles = [[0, 1, 2], [0, 2, 3]];
        let lines = [
            LinePoints {
                number: 0,
                keep: true,
                points: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            },
            LinePoints {
                number: 1,
                keep: true,
                points: vec![[0.2, 0.6, 0.0], [0.3, 0.8, 0.0]],
            },
            LinePoints {
                number: 2,
                keep: false,
                points: vec![[0.5, 0.5, 0.1], [0.6, 0.5, 0.1]],
            },
        ];
        let v = line_check(&lines, &points, &triangles, 1e-6, 1.0);
        assert_eq!(v[0]["follows"], true, "{v}");
        assert_eq!(v[1]["follows"], false, "{v}");
        assert!((v[2]["max_distance"].as_f64().unwrap() - 0.1).abs() < 1e-12);
        assert!(v[2].get("follows").is_none());
    }
}
