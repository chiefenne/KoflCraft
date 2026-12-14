//! Section layouts as block topologies, and the layouts of the template
//! catalogue (BS-25).
//!
//! A [`Layout`] is a 2D drawing: nodes, four-sided patches, lines. To
//! measure one (the benchmark of `research/automatic-rough-blocking.md`,
//! ALG-16) it is turned into the block topology of a straight duct of that
//! section ([`extrude`]), which the grid builder, the smoothers and the
//! quality measure take like any other topology.
//!
//! The catalogue ([`catalogue`]) holds the three layouts an engineer picks
//! by the corners of a section: no sharp corner, the O-grid "butterfly"
//! (a core patch and four ring patches); four sharp corners, one patch;
//! three, the triangle split (three patches around the centroid,
//! `block::tri_center`). It has no entry for any other section.

use std::collections::HashMap;
use std::f64::consts::FRAC_PI_4;

use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeSpec, PatchSpec};
use mesh_core::geometry::Vec3;

use super::cross_field::{Layout, Line, Node, NodeKind, Outline, Singular};
use crate::planar::P2;

/// The patch names of an extruded layout.
pub const WALL: &str = "wall";
pub const START: &str = "start";
pub const FINISH: &str = "finish";

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn length(path: &[P2]) -> f64 {
    path.windows(2)
        .map(|w| ((w[1][0] - w[0][0]).powi(2) + (w[1][1] - w[0][1]).powi(2)).sqrt())
        .sum()
}

/// A layout from its nodes and patches (counter-clockwise): a patch side
/// with no patch across it runs along the wall between its two wall nodes,
/// every other side is a straight line.
pub fn from_quads(
    outline: &Outline,
    nodes: Vec<Node>,
    quads: Vec<[usize; 4]>,
) -> Result<Layout, String> {
    if quads.iter().flatten().any(|&n| n >= nodes.len()) {
        return Err("a patch names a node the layout does not have".into());
    }
    let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
    for quad in &quads {
        for k in 0..4 {
            *uses.entry(key(quad[k], quad[(k + 1) % 4])).or_default() += 1;
        }
    }
    let mut lines = Vec::new();
    let mut done: HashMap<(usize, usize), ()> = HashMap::new();
    for quad in &quads {
        for k in 0..4 {
            let (a, b) = (quad[k], quad[(k + 1) % 4]);
            if done.insert(key(a, b), ()).is_some() {
                continue;
            }
            match uses[&key(a, b)] {
                1 => {
                    let (NodeKind::Wall { arc: from, .. }, NodeKind::Wall { arc: to, .. }) =
                        (nodes[a].kind, nodes[b].kind)
                    else {
                        return Err("a patch side on the wall needs two wall nodes".into());
                    };
                    lines.push(Line {
                        nodes: [a, b],
                        points: outline.between(from, to),
                        on_wall: true,
                    });
                }
                2 => lines.push(Line {
                    nodes: [a, b],
                    points: vec![nodes[a].at, nodes[b].at],
                    on_wall: false,
                }),
                _ => return Err("more than two patches share a side".into()),
            }
        }
    }
    let singular = nodes
        .iter()
        .filter_map(|n| match n.kind {
            NodeKind::Singular(index) => Some(Singular { at: n.at, index }),
            _ => None,
        })
        .collect();
    Ok(Layout {
        nodes,
        quads,
        lines,
        singular,
    })
}

/// The arc length where the ray from `from` at `angle` first meets the
/// wall.
fn ray_hit(outline: &Outline, from: P2, angle: f64) -> Option<f64> {
    let d = [angle.cos(), angle.sin()];
    let n = outline.points.len();
    let mut best: Option<(f64, f64)> = None;
    for i in 0..n {
        let (a, b) = (outline.point(i), outline.point(i + 1));
        let e = [b[0] - a[0], b[1] - a[1]];
        let det = d[0] * e[1] - d[1] * e[0];
        if det.abs() < 1e-300 {
            continue;
        }
        let w = [a[0] - from[0], a[1] - from[1]];
        let t = (w[0] * e[1] - w[1] * e[0]) / det;
        let u = (w[0] * d[1] - w[1] * d[0]) / det;
        if t > 0.0 && (0.0..1.0).contains(&u) && best.is_none_or(|(s, _)| t < s) {
            best = Some((
                t,
                outline.arc[i] + u * (outline.arc[i + 1] - outline.arc[i]),
            ));
        }
    }
    best.map(|(_, arc)| arc)
}

/// The catalogue's layout of a section, by the number of its sharp
/// corners; `core_fraction` places the O-grid's core corners on the way
/// from the centroid to the wall.
pub fn catalogue(outline: &Outline, core_fraction: f64) -> Result<Layout, String> {
    let corners: Vec<usize> = (0..outline.points.len())
        .filter(|&i| outline.sharp[i])
        .collect();
    let wall = |arc: f64, corner: bool| Node {
        at: outline.at_arc(arc),
        kind: NodeKind::Wall { arc, corner },
    };
    let centre = outline.centroid();
    match corners.len() {
        0 => {
            if !(core_fraction > 0.0 && core_fraction < 1.0) {
                return Err("the core fraction of an O-grid lies between 0 and 1".into());
            }
            let mut nodes = Vec::new();
            for m in 0..4 {
                let arc = ray_hit(outline, centre, FRAC_PI_4 * (2 * m + 1) as f64)
                    .ok_or("the section's centroid is not inside it")?;
                nodes.push(wall(arc, false));
            }
            // the four wall nodes must follow each other round the wall
            let turns = (0..4)
                .filter(|&m| {
                    let (NodeKind::Wall { arc: a, .. }, NodeKind::Wall { arc: b, .. }) =
                        (nodes[m].kind, nodes[(m + 1) % 4].kind)
                    else {
                        return false;
                    };
                    b < a
                })
                .count();
            if turns != 1 {
                return Err("the section is not seen whole from its centroid: no O-grid".into());
            }
            for m in 0..4 {
                let w = nodes[m].at;
                nodes.push(Node {
                    at: [
                        centre[0] + core_fraction * (w[0] - centre[0]),
                        centre[1] + core_fraction * (w[1] - centre[1]),
                    ],
                    kind: NodeKind::Singular(1),
                });
            }
            let mut quads = vec![[4, 5, 6, 7]];
            for m in 0..4 {
                quads.push([m, (m + 1) % 4, 4 + (m + 1) % 4, 4 + m]);
            }
            from_quads(outline, nodes, quads)
        }
        4 => {
            let nodes = corners
                .iter()
                .map(|&c| wall(outline.arc[c], true))
                .collect();
            from_quads(outline, nodes, vec![[0, 1, 2, 3]])
        }
        3 => {
            let arcs: Vec<f64> = corners.iter().map(|&c| outline.arc[c]).collect();
            let mut nodes: Vec<Node> = arcs.iter().map(|&a| wall(a, true)).collect();
            for k in 0..3 {
                let (a, b) = (arcs[k], arcs[(k + 1) % 3]);
                let b = if b > a { b } else { b + outline.perimeter() };
                nodes.push(wall((0.5 * (a + b)).rem_euclid(outline.perimeter()), false));
            }
            nodes.push(Node {
                at: centre,
                kind: NodeKind::Singular(1),
            });
            // corner k, the middle of the side after it, the centre, the
            // middle of the side before it
            let quads = (0..3).map(|k| [k, 3 + k, 6, 3 + (k + 2) % 3]).collect();
            from_quads(outline, nodes, quads)
        }
        n => Err(format!(
            "the template catalogue has no layout for a section with {n} sharp corners"
        )),
    }
}

/// The block topology of a straight duct of the section, one block per
/// patch: `length` long along z with `layers` cells, about `cell` wide
/// cells in the section. Lines of the layout become spline edges; the
/// patches are [`WALL`], [`START`] (z = 0) and [`FINISH`].
pub fn extrude(
    layout: &Layout,
    cell: f64,
    length_z: f64,
    layers: usize,
) -> Result<BlockTopology, String> {
    let n = layout.nodes.len();
    if !(cell > 0.0 && length_z > 0.0) || layers == 0 {
        return Err("a duct needs a cell size, a length and layers".into());
    }
    let line_of: HashMap<(usize, usize), usize> = layout
        .lines
        .iter()
        .enumerate()
        .map(|(i, l)| (key(l.nodes[0], l.nodes[1]), i))
        .collect();
    // opposite sides of a patch carry the same count: classes of lines
    let mut class: Vec<usize> = (0..layout.lines.len()).collect();
    fn find(class: &mut [usize], mut i: usize) -> usize {
        while class[i] != i {
            class[i] = class[class[i]];
            i = class[i];
        }
        i
    }
    let mut sides = Vec::with_capacity(layout.quads.len());
    for quad in &layout.quads {
        let mut s = [0; 4];
        for k in 0..4 {
            s[k] = *line_of
                .get(&key(quad[k], quad[(k + 1) % 4]))
                .ok_or("a patch side is no line of the layout")?;
        }
        for (a, b) in [(s[0], s[2]), (s[1], s[3])] {
            let (ra, rb) = (find(&mut class, a), find(&mut class, b));
            class[ra] = rb;
        }
        sides.push(s);
    }
    let mut count = vec![2usize; layout.lines.len()];
    for (i, line) in layout.lines.iter().enumerate() {
        let r = find(&mut class, i);
        let cells = (length(&line.points) / cell).ceil() as usize;
        count[r] = count[r].max(cells);
    }
    let lift = |z: f64| move |p: &P2| Vec3::new(p[0], p[1], z);
    let mut vertices: Vec<Vec3> = layout
        .nodes
        .iter()
        .map(|node| lift(0.0)(&node.at))
        .collect();
    vertices.extend(layout.nodes.iter().map(|node| lift(length_z)(&node.at)));
    let mut blocks = Vec::new();
    let mut start = Vec::new();
    let mut finish = Vec::new();
    for (quad, s) in layout.quads.iter().zip(&sides) {
        let [a, b, c, d] = *quad;
        blocks.push(BlockSpec {
            vertices: [a, b, c, d, a + n, b + n, c + n, d + n],
            cells: [
                count[find(&mut class, s[0])],
                count[find(&mut class, s[1])],
                layers,
            ],
            domain: "fluid".into(),
        });
        start.push([a, b, c, d]);
        finish.push([a + n, b + n, c + n, d + n]);
    }
    let mut edges = Vec::new();
    let mut wall = Vec::new();
    for line in &layout.lines {
        let [a, b] = line.nodes;
        if line.on_wall {
            wall.push([a, b, b + n, a + n]);
        }
        let inner = &line.points[1..line.points.len() - 1];
        if inner.is_empty() {
            continue;
        }
        // a spline through at most sixteen points of the path
        let step = inner.len().div_ceil(16);
        let through: Vec<&P2> = inner.iter().skip(step / 2).step_by(step).collect();
        for (z, shift) in [(0.0, 0), (length_z, n)] {
            edges.push(EdgeSpec {
                vertices: [a + shift, b + shift],
                curve: Curve::Spline {
                    through: through.iter().map(|p| lift(z)(p)).collect(),
                },
                distribution: Distribution::Uniform,
            });
        }
    }
    let patch = |name: &str, faces: Vec<[usize; 4]>| PatchSpec {
        name: name.into(),
        faces,
    };
    Ok(BlockTopology {
        vertices,
        edges,
        blocks,
        patches: vec![
            patch(WALL, wall),
            patch(START, start),
            patch(FINISH, finish),
        ],
        surfaces: Vec::new(),
        junctions: Vec::new(),
        meshes: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    use super::*;
    use crate::block::cross_field::{Options, layout};
    use crate::block::quality3d::measure;
    use crate::block::variational::{VariationalOptions, smooth_variational};
    use crate::block::{check, grid};

    fn arc(centre: P2, radius: f64, from: f64, to: f64, pieces: usize) -> Vec<P2> {
        (0..=pieces)
            .map(|k| {
                let a = from + (to - from) * k as f64 / pieces as f64;
                [centre[0] + radius * a.cos(), centre[1] + radius * a.sin()]
            })
            .collect()
    }

    fn disc() -> (Vec<P2>, Vec<usize>) {
        let mut p = arc([0.0, 0.0], 1.0, 0.0, TAU, 240);
        p.pop();
        (p, vec![])
    }

    fn slot() -> (Vec<P2>, Vec<usize>) {
        let mut p = arc([2.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2, 60);
        p.extend(arc([-2.0, 0.0], 1.0, FRAC_PI_2, 3.0 * FRAC_PI_2, 60));
        (p, vec![])
    }

    fn half_disc() -> (Vec<P2>, Vec<usize>) {
        (arc([0.0, 0.0], 1.0, 0.0, PI, 120), vec![0, 120])
    }

    fn quarter_disc() -> (Vec<P2>, Vec<usize>) {
        let mut p = vec![[0.0, 0.0]];
        p.extend(arc([0.0, 0.0], 1.0, 0.0, FRAC_PI_2, 60));
        (p, vec![0, 1, 61])
    }

    fn options() -> Options {
        Options {
            wall_points: 120,
            ..Options::default()
        }
    }

    /// The layout as a straight duct, gridded and smoothed: blocks, folded
    /// corners and the smallest scaled Jacobian.
    fn graded(layout: &Layout, perimeter: f64) -> (usize, usize, f64) {
        let cell = perimeter / 48.0;
        let topology = extrude(layout, cell, 2.0 * cell, 2).unwrap();
        check(&topology).unwrap();
        let mut g = grid::build(&topology).unwrap();
        let wall = topology
            .patches
            .iter()
            .position(|p| p.name == WALL)
            .unwrap();
        let o = VariationalOptions {
            wall_patches: vec![wall],
            threads: 1,
            ..VariationalOptions::default()
        };
        smooth_variational(&mut g, &o).unwrap();
        let (q, _) = measure(&g);
        (
            topology.blocks.len(),
            q.folded_corners,
            q.min_scaled_jacobian,
        )
    }

    /// Keep (the outcome of the benchmark, ALG-16): where the catalogue has
    /// a template, the layout from the cross field has as many blocks and
    /// grids at least as well: on the disc and the quarter disc within 0.02
    /// of the template's smallest scaled Jacobian or above, on the slot far
    /// above (0.84 against 0.63, the O-grid template squeezed into a 3:1
    /// section), and nowhere a folded corner. A layout whose lines do not
    /// follow the section (singular points left at the mesh's pinned
    /// places, a core laid across the slot) lowers these numbers; the
    /// layout tests count patches only.
    #[test]
    fn cross_field_layouts_grid_at_least_as_well_as_the_catalogue() {
        for (name, (points, corners), gain) in [
            ("disc", disc(), -0.02),
            ("quarter disc", quarter_disc(), -0.02),
            ("slot", slot(), 0.15),
        ] {
            let outline = Outline::new(&points, &corners, 120).unwrap();
            let field = layout(&points, &corners, &options()).unwrap();
            let template = catalogue(&outline, 0.5).unwrap();
            let (blocks, folded, quality) = graded(&field, outline.perimeter());
            let (template_blocks, template_folded, template_quality) =
                graded(&template, outline.perimeter());
            assert_eq!(blocks, template_blocks, "{name}: blocks");
            assert_eq!((folded, template_folded), (0, 0), "{name}: folded corners");
            assert!(quality >= 0.8, "{name}: scaled Jacobian {quality}");
            assert!(
                quality >= template_quality + gain,
                "{name}: {quality} against the template's {template_quality}"
            );
        }
    }

    /// Keep: a section the catalogue has no template for (two sharp
    /// corners: a half disc) is refused by the catalogue with the reason,
    /// and the layout from the cross field grids it well: four blocks, no
    /// folded corner, smallest scaled Jacobian above 0.8. This is the gain
    /// of the cross field; the test above only covers template sections.
    #[test]
    fn a_section_without_a_template_grids_well() {
        let (points, corners) = half_disc();
        let outline = Outline::new(&points, &corners, 120).unwrap();
        let refused = catalogue(&outline, 0.5).unwrap_err();
        assert!(refused.contains("2 sharp corners"), "{refused}");
        let field = layout(&points, &corners, &options()).unwrap();
        let (blocks, folded, quality) = graded(&field, outline.perimeter());
        assert_eq!((blocks, folded), (4, 0));
        assert!(quality > 0.8, "{quality}");
    }

    /// Keep: the catalogue's layouts are the templates: the O-grid of a
    /// round section has its core corners at the core fraction of the way
    /// from the centroid to the wall, on the diagonals; a section with four
    /// corners is one patch, one with three the triangle split around its
    /// centroid with the lines to the middles of the sides. The benchmark
    /// compares against these; a wrong template would flatter the cross
    /// field.
    #[test]
    fn the_catalogue_holds_the_three_templates() {
        let (points, corners) = disc();
        let outline = Outline::new(&points, &corners, 120).unwrap();
        let ogrid = catalogue(&outline, 0.5).unwrap();
        assert_eq!((ogrid.quads.len(), ogrid.singular.len()), (5, 4));
        for s in &ogrid.singular {
            let r = s.at[0].hypot(s.at[1]);
            assert!((r - 0.5).abs() < 0.005, "core corner at {r}");
            assert!(
                (s.at[0].abs() - s.at[1].abs()).abs() < 0.005,
                "on a diagonal"
            );
        }
        assert!(catalogue(&outline, 1.0).is_err());

        let square = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]];
        let outline = Outline::new(&square, &[0, 1, 2, 3], 120).unwrap();
        let block = catalogue(&outline, 0.5).unwrap();
        assert_eq!(
            (block.quads.len(), block.nodes.len(), block.lines.len()),
            (1, 4, 4)
        );

        let triangle = [[0.0, 0.0], [3.0, 0.0], [0.0, 3.0]];
        let outline = Outline::new(&triangle, &[0, 1, 2], 120).unwrap();
        let split = catalogue(&outline, 0.5).unwrap();
        assert_eq!(
            (split.quads.len(), split.nodes.len(), split.lines.len()),
            (3, 7, 9)
        );
        let centre = split.singular[0].at;
        assert!((centre[0] - 1.0).abs() < 1e-9 && (centre[1] - 1.0).abs() < 1e-9);
        assert!(
            split
                .nodes
                .iter()
                .any(|n| (n.at[0] - 1.5).abs() < 1e-9 && n.at[1].abs() < 1e-9)
        );
    }

    /// Keep: the duct of a layout is a sound block topology: it passes the
    /// block check, opposite sides of a patch carry one count, the wall,
    /// start and finish patches hold every boundary face, and the grid
    /// fills the section: its volume is the section's area times the
    /// length, to the chord error of the splines. Counts that differ
    /// across a patch or a missing wall face fail the check; a wall edge
    /// drawn straight loses a tenth of a disc's volume.
    #[test]
    fn the_duct_of_a_layout_is_a_sound_block_topology() {
        let (points, corners) = disc();
        let outline = Outline::new(&points, &corners, 120).unwrap();
        let ogrid = catalogue(&outline, 0.5).unwrap();
        let topology = extrude(&ogrid, 0.1, 0.5, 3).unwrap();
        check(&topology).unwrap();
        assert_eq!(topology.blocks.len(), 5);
        let faces: Vec<usize> = topology.patches.iter().map(|p| p.faces.len()).collect();
        assert_eq!(faces, [4, 5, 5], "wall, start, finish");
        assert!(topology.blocks.iter().all(|b| b.cells[2] == 3));
        let g = grid::build(&topology).unwrap();
        let volume: f64 = g.volumes().iter().sum();
        assert!((volume - PI * 0.5).abs() < 0.005 * PI, "volume {volume}");
        assert!(extrude(&ogrid, 0.0, 0.5, 3).is_err());
    }
}
