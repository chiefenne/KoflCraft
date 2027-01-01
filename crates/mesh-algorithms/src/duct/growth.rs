//! A smooth field over the wall for the directions of the layers (BL-12):
//! how a sharp vertex's sideways motion spreads along the walls beside it.
//!
//! Along a sharp edge the layers move on the mitre, so they slide along
//! each of the two walls; one row beside the edge they move along the wall
//! normal and do not slide at all. In a concave corner the first rows
//! beside the edge therefore run into the mitre as soon as the layers are
//! higher than a wall edge is long. Here the slide of the mitres is spread
//! over the walls by one implicit step of the heat flow of a tangent vector
//! field, (M + r^2 L) s = 0 with the mitres' slide given (the vector heat
//! method's first step: Sharp, Soliman & Crane 2019, *The Vector Heat
//! Method*, ACM TOG 38(3)), with cotangent weights L, the area of a vertex
//! M and the reach r. The slide has no part along the wall normal, so the
//! layer heights stay what was asked, and away from concave edges the
//! direction is the exact wall normal. How high the layers may be comes
//! from the largest ball in front of the wall (`front::squeeze`).
//! Measured in research/smooth-layer-growth.md.

use super::*;

/// How the wall layers grew, for the evidence.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LayerGrowth {
    /// With the smooth field of this module, or along the wall normals
    /// and mitres only ([`Scaffold::plain_growth`]).
    pub smooth: bool,
    /// The first layers that keep their height where the stack is
    /// squeezed ([`mesh_layers::Stack`]; 0: every layer takes its share),
    /// the wall vertices whose first layer is thinner than asked all the
    /// same, and the least share of the first height.
    pub kept_first: usize,
    pub first_thinner: usize,
    pub least_first_share: f64,
    /// Wall vertices, and those with less than the full height.
    pub vertices: usize,
    pub squeezed: usize,
    /// Wall vertices whose direction leaves the wall normal because of a
    /// sharp edge near them.
    pub sliding: usize,
    /// Mean over the wall area of the share of the asked height.
    pub mean_share: f64,
    pub least_share: f64,
    /// Largest difference of the shares at the two ends of a wall edge.
    pub largest_step: f64,
}

pub(super) struct Wall<'a> {
    pub points: &'a [Vec3],
    pub triangles: &'a [[usize; 3]],
    pub patches: &'a [usize],
    /// The wall sectors at each vertex.
    pub normals: &'a [Vec<Vec3>],
}

/// The slide of every wall vertex, in layer heights. `source` marks the
/// sharp vertices with their mitres in `direction`; `fixed` vertices (caps)
/// take none. `reach` is r above.
pub(super) fn spread_slide(
    wall: &Wall,
    direction: &[Vec3],
    source: &[bool],
    fixed: &[bool],
    reach: f64,
) -> Vec<Vec3> {
    let n = wall.points.len();
    let mut slide = vec![Vec3::ZERO; n];
    let (weights, area) = weights(wall.points, wall.triangles, wall.patches);
    let normal: Vec<Option<Vec3>> = (0..n)
        .map(|v| match wall.normals[v].as_slice() {
            [one] if !fixed[v] && !source[v] => Some(*one / one.length()),
            _ => None,
        })
        .collect();
    let tangent = |v: Vec3, n: Vec3| v - n * v.dot(n);
    // the vertices the slide can reach, nearest first
    let mut far = vec![f64::INFINITY; n];
    let mut order: Vec<usize> = Vec::new();
    let mut heap = std::collections::BinaryHeap::new();
    // ascending distance, ties by number, so the order never depends on chance
    #[derive(PartialEq)]
    struct Near(f64, usize);
    impl Eq for Near {}
    impl PartialOrd for Near {
        fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(o))
        }
    }
    impl Ord for Near {
        fn cmp(&self, o: &Self) -> std::cmp::Ordering {
            o.0.total_cmp(&self.0).then(o.1.cmp(&self.1))
        }
    }
    for v in 0..n {
        if source[v] {
            far[v] = 0.0;
            heap.push(Near(0.0, v));
        }
    }
    while let Some(Near(d, v)) = heap.pop() {
        if d > far[v] {
            continue;
        }
        if normal[v].is_some() {
            order.push(v);
        }
        for &u in weights[v].keys() {
            let e = d + (wall.points[u] - wall.points[v]).length();
            if normal[u].is_some() && e < far[u] && e < REACHES * reach {
                far[u] = e;
                heap.push(Near(e, u));
            }
        }
    }
    for _ in 0..SLIDE_SWEEPS {
        let mut step = 0.0_f64;
        for &v in &order {
            let Some(up) = normal[v] else { continue };
            let mut sum = Vec3::ZERO;
            let mut total = area[v] / (reach * reach);
            for (&u, &w) in &weights[v] {
                if fixed[u] && !source[u] {
                    continue;
                }
                total += w;
                if source[u] {
                    let s = tangent(direction[u], up);
                    if s.dot(wall.points[v] - wall.points[u]) > 0.0 {
                        sum = sum + s * w;
                    }
                } else {
                    sum = sum + tangent(slide[u], up) * w;
                }
            }
            if total > 0.0 {
                let s = sum / total;
                step = step.max((s - slide[v]).length());
                slide[v] = s;
            }
        }
        if step < SLIDE_SETTLED {
            break;
        }
    }
    for s in &mut slide {
        if s.length() < SLIDE_LEAST {
            *s = Vec3::ZERO;
        }
    }
    slide
}

/// Distance from a sharp vertex, in reaches, past which nothing slides.
const REACHES: f64 = 5.0;
const SLIDE_SWEEPS: usize = 500;
const SLIDE_SETTLED: f64 = 1e-6;
/// A shorter slide than this (in layer heights) is none.
const SLIDE_LEAST: f64 = 1e-3;

/// The cotangent weight of every wall edge (none below zero) and the area
/// of every wall vertex.
fn weights(
    points: &[Vec3],
    triangles: &[[usize; 3]],
    patches: &[usize],
) -> (Vec<BTreeMap<usize, f64>>, Vec<f64>) {
    let mut weights: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); points.len()];
    let mut area = vec![0.0; points.len()];
    for (t, &patch) in triangles.iter().zip(patches) {
        if !is_wall(patch) {
            continue;
        }
        let p = t.map(|v| points[v]);
        let twice = (p[1] - p[0]).cross(p[2] - p[0]).length();
        if twice.is_nan() || twice <= 0.0 {
            continue;
        }
        for k in 0..3 {
            let (a, b, c) = (k, (k + 1) % 3, (k + 2) % 3);
            area[t[a]] += twice / 6.0;
            // half the cotangent of the angle at c weighs the edge a-b
            let w = 0.5 * (p[a] - p[c]).dot(p[b] - p[c]) / twice;
            *weights[t[a]].entry(t[b]).or_default() += w;
            *weights[t[b]].entry(t[a]).or_default() += w;
        }
    }
    for w in weights.iter_mut().flat_map(BTreeMap::values_mut) {
        *w = w.max(0.0);
    }
    (weights, area)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A flat strip in z = 0 beside a concave edge at x = 0: `nx` by `ny`
    /// squares of side `h`, each cut into two triangles.
    fn strip(nx: usize, ny: usize, h: f64) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let id = |i: usize, j: usize| j * (nx + 1) + i;
        let points = (0..=ny)
            .flat_map(|j| (0..=nx).map(move |i| Vec3::new(i as f64 * h, j as f64 * h, 0.0)))
            .collect();
        let mut triangles = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let q = [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)];
                triangles.push([q[0], q[1], q[2]]);
                triangles.push([q[0], q[2], q[3]]);
            }
        }
        (points, triangles)
    }

    fn slide_on_strip(mitre: Vec3, reach: f64) -> (Vec<Vec3>, Vec<Vec3>) {
        let (nx, ny, h) = (80, 4, 0.05);
        let (points, triangles) = strip(nx, ny, h);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let edge: Vec<bool> = points.iter().map(|p| p.x == 0.0).collect();
        let normals: Vec<Vec<Vec3>> = edge
            .iter()
            .map(|&e| {
                if e {
                    vec![up, Vec3::new(1.0, 0.0, 0.0)]
                } else {
                    vec![up]
                }
            })
            .collect();
        let direction: Vec<Vec3> = edge.iter().map(|&e| if e { mitre } else { up }).collect();
        let slide = spread_slide(
            &Wall {
                points: &points,
                triangles: &triangles,
                patches: &vec![WALL; triangles.len()],
                normals: &normals,
            },
            &direction,
            &edge,
            &vec![false; points.len()],
            reach,
        );
        (points, slide)
    }

    // Keep rule (BL-12). Invariant: beside a straight concave edge the
    // slide of the mitre (one layer height along the wall at 90 degrees)
    // falls off as exp(-x / reach), the exact solution of the step, and
    // stays in the wall, so the layer height is unchanged. Breaks with a
    // wrong weight, area or reach. No mesh test sees the profile.
    #[test]
    fn the_slide_beside_a_concave_edge_is_the_exact_exponential() {
        let reach = 0.5;
        let (points, slide) = slide_on_strip(Vec3::new(1.0, 0.0, 1.0), reach);
        for (p, s) in points.iter().zip(&slide) {
            if p.x == 0.0 || p.x > 3.0 * reach {
                continue;
            }
            let exact = (-p.x / reach).exp();
            assert!(
                (s.x - exact).abs() < 0.01,
                "at {}: {} not {exact}",
                p.x,
                s.x
            );
            assert!(s.y.abs() < 0.01 && s.z == 0.0, "{s:?}");
        }
    }

    // Keep rule (BL-12). Invariant: beside a convex edge, whose mitre leans
    // away from the wall, the directions stay the exact wall normals: there
    // the columns fan out and never meet, and turning them only costs
    // orthogonality (measured in research/smooth-layer-growth.md).
    #[test]
    fn nothing_slides_beside_a_convex_edge() {
        let (_, slide) = slide_on_strip(Vec3::new(-1.0, 0.0, 1.0), 0.5);
        assert!(slide.iter().all(|&s| s == Vec3::ZERO));
    }
}
