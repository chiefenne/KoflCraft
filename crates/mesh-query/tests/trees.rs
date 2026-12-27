//! The trees against testing everything: nearest point, rays, boxes.

mod common;
use common::{cube, icosphere, keyed, points, torus, turned};
use mesh_query::{Aabb, BoxTree, Bvh, Surface, SurfaceFaces, closest_on_triangle};

/// Invariant: the nearest point of a triangle is right in each of its
/// seven regions, and for a triangle without area.
#[test]
fn closest_point_on_a_triangle_by_regions() {
    let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    assert_eq!(closest_on_triangle([0.2, 0.2, 3.0], &t), [0.2, 0.2, 0.0]);
    assert_eq!(closest_on_triangle([-1.0, -1.0, 0.0], &t), [0.0, 0.0, 0.0]);
    assert_eq!(closest_on_triangle([2.0, -0.5, 1.0], &t), [1.0, 0.0, 0.0]);
    assert_eq!(closest_on_triangle([0.5, -1.0, 0.0], &t), [0.5, 0.0, 0.0]);
    assert_eq!(closest_on_triangle([-1.0, 0.5, 0.0], &t), [0.0, 0.5, 0.0]);
    let p = closest_on_triangle([1.0, 1.0, 0.0], &t);
    assert!((p[0] - 0.5).abs() < 1e-15 && (p[1] - 0.5).abs() < 1e-15);
    // degenerate (collinear) triangle
    let d = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    assert_eq!(closest_on_triangle([1.5, 1.0, 0.0], &d), [1.5, 0.0, 0.0]);
}

/// Invariant: the tree gives the nearest point that testing every triangle
/// gives, bit for bit, and of two triangles at one distance the face with
/// the smaller number wins.
#[test]
fn the_nearest_point_is_that_of_every_triangle() {
    let mut f =
        SurfaceFaces::of_triangles(points(500, 0.0, 1.0).into_iter().enumerate().map(|(i, c)| {
            std::array::from_fn(|v| {
                std::array::from_fn(|k| {
                    c[k] + 1e-4 * (keyed([1, i as u64, v as u64, k as u64]) % 500) as f64
                })
            })
        }));
    for (i, id) in f.global_id.iter_mut().enumerate() {
        *id = 1000 - i as u64;
    }
    // triangle 17 again, under a smaller number
    let twin = f.tris[17];
    f.tris.push(twin);
    f.tri_face.push(500);
    f.global_id.push(1);
    f.mesh_face.push(500);
    f.normal.push(f.normal[17]);
    let bvh = Bvh::build(f);
    assert!(bvh.n_nodes() > 1);
    for x in points(2000, -0.5, 1.5) {
        assert_eq!(bvh.closest(x), bvh.brute_force(x));
    }
    assert_eq!(bvh.closest(twin[0]).unwrap().global_id, 1);
}

/// Invariant: no ray from inside leaves a closed surface unseen, also when
/// it is aimed at a corner or an edge. A rounded ray test leaks there.
#[test]
fn rays_never_leak_through_a_closed_surface() {
    for tris in [turned(&cube()), turned(&icosphere([0.3, 0.1, 0.2], 0.8, 3))] {
        let s = Surface::new(&tris);
        let bvh = s.bvh();
        let mid: [f64; 3] = std::array::from_fn(|k| {
            s.vertices.iter().map(|v| v[k]).sum::<f64>() / s.vertices.len() as f64
        });
        let edges = tris
            .iter()
            .map(|t| std::array::from_fn(|k| 0.5 * (t[0][k] + t[1][k])));
        for x in s.vertices.iter().copied().chain(edges) {
            for shift in [0.0, 0.05, -0.11] {
                let o = mid.map(|v| v + shift);
                let d = std::array::from_fn(|k| x[k] - o[k]);
                let h = bvh.ray_first_hit(o, d).expect("the ray leaked");
                let e: f64 = (0..3).map(|k| (h.point[k] - x[k]).powi(2)).sum();
                assert!(e.sqrt() < 1e-9, "aimed at {x:?}, met {:?}", h.point);
                assert!(!h.entering && (h.t - 1.0).abs() < 1e-9);
            }
        }
    }
}

/// Invariant: the first triangle a segment meets is the one testing every
/// triangle gives, and what hides one end from the other is a hit before
/// the end.
#[test]
fn the_first_hit_is_that_of_every_triangle() {
    let s = Surface::new(&turned(&torus(1.0, 0.4, 24, 12)));
    let ends = points(6000, -1.6, 1.6);
    let mut found = 0;
    for pq in ends.as_chunks::<2>().0 {
        let hit = s.bvh().first_hit(pq[0], pq[1]);
        assert_eq!(hit, s.bvh().first_hit_brute_force(pq[0], pq[1]));
        assert_eq!(s.bvh().occluded(pq[0], pq[1]), hit.is_some());
        found += usize::from(hit.is_some());
    }
    assert!(found > 1000, "{found}");
}

/// Invariant: a segment that starts on a face never meets that face, and
/// one that ends on a face meets it at 1.
#[test]
fn a_start_on_the_wall_does_not_meet_it() {
    let s = Surface::new(&cube());
    for p in [[0.0, 0.5, 0.15], [0.0, 0.5, 0.5], [0.0, 0.0, 0.0]] {
        let h = s.bvh().first_hit(p, [1.0, p[1], p[2]]).unwrap();
        assert_eq!((h.t, h.point[0]), (1.0, 1.0), "{p:?}");
        assert!(!s.bvh().occluded(p, [1.0, p[1], p[2]]));
    }
}

/// Invariant: the box tree names the items whose boxes hold a point or
/// touch a box, no more and no fewer, and is the same tree for any number
/// of threads.
#[test]
fn the_box_tree_names_what_testing_every_box_names() {
    let boxes: Vec<Aabb> = points(40_000, 0.0, 1.0)
        .into_iter()
        .enumerate()
        .map(|(i, p)| {
            let h = 1e-4 * (keyed([2, i as u64, 0, 0]) % 200) as f64;
            Aabb {
                lo: p,
                hi: p.map(|v| v + h),
            }
        })
        .collect();
    let one = BoxTree::build(boxes.clone(), 1);
    let all = BoxTree::build(boxes.clone(), 8);
    assert_eq!(one.order, all.order);
    for p in points(300, -0.1, 1.1) {
        for h in [0.0, 0.03] {
            let b = Aabb {
                lo: p,
                hi: p.map(|v| v + h),
            };
            let mut got = Vec::new();
            all.for_each_overlap(&b, |i| got.push(i));
            got.sort_unstable();
            let want: Vec<usize> = (0..boxes.len())
                .filter(|&i| boxes[i].overlaps(&b))
                .collect();
            assert_eq!(got, want);
        }
    }
}

/// A tree fitted to moved triangles answers as one built on them, and a
/// ray goes past the triangle it is told to. Breaks if a box above a leaf
/// is not made again, or the skipped triangle still ends the ray.
#[test]
fn a_fitted_tree_answers_as_a_new_one() {
    let first = turned(&torus(1.0, 0.4, 48, 24));
    let moved: Vec<_> = first
        .iter()
        .map(|t| t.map(|p| [p[0] + 0.2 * (3.0 * p[1]).sin(), p[1], 1.3 * p[2]]))
        .collect();
    let mut fitted = Bvh::build(SurfaceFaces::of_triangles(first));
    fitted.refit(moved.iter().copied());
    let new = Bvh::build(SurfaceFaces::of_triangles(moved.iter().copied()));
    let at = points(400, -1.5, 1.5);
    for p in at.as_chunks::<2>().0 {
        assert_eq!(fitted.closest(p[0]), new.closest(p[0]));
        assert_eq!(fitted.first_hit(p[0], p[1]), new.first_hit(p[0], p[1]));
        let Some(h) = new.first_hit(p[0], p[1]) else {
            continue;
        };
        let next = new.first_hit_except(p[0], p[1], h.face);
        assert!(next.is_none_or(|n| n.face != h.face && n.t >= h.t));
        assert_eq!(new.first_hit_except(p[0], p[1], usize::MAX), Some(h));
    }
}
