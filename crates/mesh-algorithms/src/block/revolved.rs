//! Block topologies of bodies of revolution about the x axis, as a stack of
//! axial zones and radial bands: the generated test geometries of the
//! motion bundle (`docs/motion-bundle.md`, stage KE0), a cylinder with a
//! piston and a valve in a pipe.
//!
//! The cross-section is the pipe O-grid of [`super::templates`] with more
//! rings: band 0 is the disc about the axis (an H-core and four O-grid
//! blocks), band b ≥ 1 the ring between two radii (four blocks). Every
//! zone between two axial stations holds the bands that carry fluid there,
//! so a solid body (a valve head, a stem) is a band left out of a zone.
//! The local k axis of every block is the x axis, which makes every cell
//! of the transfinite grid a right prism along x.

use std::collections::BTreeMap;

use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeSpec, PatchSpec};
use mesh_core::geometry::Vec3;

use super::templates::{counts, positive};

/// The stack: radii, stations, cell counts and which bands hold fluid.
#[derive(Clone, Debug, PartialEq)]
pub struct RingStack {
    /// The outer radius of every band, rising. Band 0 is the disc.
    pub radii: Vec<f64>,
    /// Radial cells of every band (band 0: from the core to `radii[0]`).
    pub radial_cells: Vec<usize>,
    /// Cells along a side of the core: a quarter of the cells around.
    pub core_cells: usize,
    /// Radius of the core's corners over `radii[0]`.
    pub core_fraction: f64,
    /// The axial stations (x), rising.
    pub stations: Vec<f64>,
    /// Axial cells of every zone (zone z lies between station z and z + 1).
    pub axial_cells: Vec<usize>,
    /// `active[zone][band]`: whether the band holds fluid in the zone.
    pub active: Vec<Vec<bool>>,
}

/// A boundary face of the stack, for naming its patch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StackFace {
    /// The face of a band at the lower station of a zone.
    Low { zone: usize, band: usize },
    /// The face of a band at the upper station of a zone.
    High { zone: usize, band: usize },
    /// The inner cylinder of a ring (band ≥ 1) in a zone.
    Inner { zone: usize, band: usize },
    /// The outer cylinder of a band in a zone.
    Outer { zone: usize, band: usize },
}

/// The topology of a stack and where each block lies.
#[derive(Clone, Debug)]
pub struct StackTopology {
    pub topology: BlockTopology,
    /// The zone of every block.
    pub block_zone: Vec<usize>,
    /// The band of every block.
    pub block_band: Vec<usize>,
}

impl RingStack {
    fn check(&self) -> Result<(), String> {
        let (nb, nz) = (self.radii.len(), self.axial_cells.len());
        if nb == 0 || nz == 0 {
            return Err("a stack needs at least one band and one zone".into());
        }
        if self.radial_cells.len() != nb || self.stations.len() != nz + 1 || self.active.len() != nz
        {
            return Err("radii, cell counts, stations and active bands differ in length".into());
        }
        if self.active.iter().any(|a| a.len() != nb) {
            return Err("every zone needs one active flag per band".into());
        }
        if !(self.core_fraction > 0.1 && self.core_fraction < 0.9) {
            return Err("core_fraction must lie between 0.1 and 0.9".into());
        }
        positive(self.radii[0], "radius")?;
        if self
            .radii
            .windows(2)
            .any(|w| !(w[1] > w[0] && w[1].is_finite()))
        {
            return Err("radii must rise".into());
        }
        if self
            .stations
            .windows(2)
            .any(|w| !(w[1] > w[0] && w[0].is_finite() && w[1].is_finite()))
        {
            return Err("stations must rise".into());
        }
        counts(&self.radial_cells)?;
        counts(&self.axial_cells)?;
        counts(&[self.core_cells])?;
        if self.active.iter().any(|a| !a.contains(&true)) {
            return Err("every zone needs a band that holds fluid".into());
        }
        Ok(())
    }

    /// Cells around the axis.
    pub fn cells_around(&self) -> usize {
        4 * self.core_cells
    }

    /// Cells of a cross-section of band `b`.
    pub fn band_cells(&self, b: usize) -> usize {
        let ring = self.cells_around() * self.radial_cells[b];
        if b == 0 {
            self.core_cells * self.core_cells + ring
        } else {
            ring
        }
    }

    /// Cells of the whole stack.
    pub fn cell_count(&self) -> usize {
        self.active
            .iter()
            .zip(&self.axial_cells)
            .map(|(bands, &n)| {
                n * bands
                    .iter()
                    .enumerate()
                    .filter(|(_, on)| **on)
                    .map(|(b, _)| self.band_cells(b))
                    .sum::<usize>()
            })
            .sum()
    }

    /// The area of the polygon that the grid puts in place of the circle
    /// of radius `r`: the cells around the axis as chords.
    pub fn polygon_area(&self, r: f64) -> f64 {
        let n = self.cells_around() as f64;
        0.5 * n * r * r * (std::f64::consts::TAU / n).sin()
    }

    /// The fluid area of a cross-section of zone `z`, with the polygons in
    /// place of the circles: what the grid's cells add up to.
    pub fn zone_area(&self, z: usize) -> f64 {
        (0..self.radii.len())
            .filter(|&b| self.active[z][b])
            .map(|b| {
                let inner = if b == 0 {
                    0.0
                } else {
                    self.polygon_area(self.radii[b - 1])
                };
                self.polygon_area(self.radii[b]) - inner
            })
            .sum()
    }
}

/// The block topology of a stack. `patch_of` names the patch of every
/// boundary face; faces of one name form one patch, in the order of their
/// first face (zones from low to high x, bands from the axis outward, and
/// per band its low face, its high face, its inner and its outer cylinder).
pub fn ring_stack(
    spec: &RingStack,
    patch_of: &dyn Fn(StackFace) -> String,
) -> Result<StackTopology, String> {
    spec.check()?;
    let (nb, nz) = (spec.radii.len(), spec.axial_cells.len());
    let levels = nb + 1;
    // corner m of level l at station p; level 0 is the core, level l ≥ 1
    // the circle of radii[l - 1]
    let v = |p: usize, l: usize, m: usize| (p * levels + l) * 4 + m % 4;
    let radius = |l: usize| {
        if l == 0 {
            spec.core_fraction * spec.radii[0]
        } else {
            spec.radii[l - 1]
        }
    };
    let at = |p: usize, rad: f64, deg: f64| {
        let t = deg.to_radians();
        Vec3::new(spec.stations[p], rad * t.cos(), rad * t.sin())
    };
    let mut vertices = Vec::with_capacity((nz + 1) * levels * 4);
    for p in 0..=nz {
        for l in 0..levels {
            for m in 0..4 {
                vertices.push(at(p, radius(l), 45.0 + 90.0 * m as f64));
            }
        }
    }

    let mut blocks = Vec::new();
    let (mut block_zone, mut block_band) = (Vec::new(), Vec::new());
    // (station, level) pairs whose circle is an edge of a block
    let mut circles: Vec<(usize, usize)> = Vec::new();
    let mut patches: Vec<PatchSpec> = Vec::new();
    let mut add_face = |face: StackFace, quad: [usize; 4]| {
        let name = patch_of(face);
        match patches.iter_mut().find(|p| p.name == name) {
            Some(p) => p.faces.push(quad),
            None => patches.push(PatchSpec {
                name,
                faces: vec![quad],
            }),
        }
    };
    // the quads of band b in the plane of station p
    let cross_section = |p: usize, b: usize| -> Vec<[usize; 4]> {
        let mut quads = Vec::new();
        if b == 0 {
            quads.push([v(p, 0, 2), v(p, 0, 3), v(p, 0, 0), v(p, 0, 1)]);
        }
        for q in 0..4 {
            quads.push([
                v(p, b, q + 3),
                v(p, b + 1, q + 3),
                v(p, b + 1, q),
                v(p, b, q),
            ]);
        }
        quads
    };
    for z in 0..nz {
        let (p0, p1) = (z, z + 1);
        let axial = spec.axial_cells[z];
        for b in 0..nb {
            if !spec.active[z][b] {
                continue;
            }
            if b == 0 {
                // counter-clockwise in the cross-section from 225°, k along x
                blocks.push(BlockSpec {
                    vertices: [
                        v(p0, 0, 2),
                        v(p0, 0, 3),
                        v(p0, 0, 0),
                        v(p0, 0, 1),
                        v(p1, 0, 2),
                        v(p1, 0, 3),
                        v(p1, 0, 0),
                        v(p1, 0, 1),
                    ],
                    cells: [spec.core_cells, spec.core_cells, axial],
                    domain: "fluid".into(),
                });
                block_zone.push(z);
                block_band.push(b);
            }
            for q in 0..4 {
                let m1 = q + 3; // the corner at 90° q − 45°
                blocks.push(BlockSpec {
                    vertices: [
                        v(p0, b, m1),
                        v(p0, b + 1, m1),
                        v(p0, b + 1, q),
                        v(p0, b, q),
                        v(p1, b, m1),
                        v(p1, b + 1, m1),
                        v(p1, b + 1, q),
                        v(p1, b, q),
                    ],
                    cells: [spec.radial_cells[b], spec.core_cells, axial],
                    domain: "fluid".into(),
                });
                block_zone.push(z);
                block_band.push(b);
            }
            for p in [p0, p1] {
                for l in [b, b + 1] {
                    if l > 0 && !circles.contains(&(p, l)) {
                        circles.push((p, l));
                    }
                }
            }
            if z == 0 || !spec.active[z - 1][b] {
                for quad in cross_section(p0, b) {
                    add_face(StackFace::Low { zone: z, band: b }, quad);
                }
            }
            if z + 1 == nz || !spec.active[z + 1][b] {
                for quad in cross_section(p1, b) {
                    add_face(StackFace::High { zone: z, band: b }, quad);
                }
            }
            let cylinder = |l: usize| -> Vec<[usize; 4]> {
                (0..4)
                    .map(|q| [v(p0, l, q + 3), v(p0, l, q), v(p1, l, q), v(p1, l, q + 3)])
                    .collect()
            };
            if b > 0 && !spec.active[z][b - 1] {
                for quad in cylinder(b) {
                    add_face(StackFace::Inner { zone: z, band: b }, quad);
                }
            }
            if b + 1 == nb || !spec.active[z][b + 1] {
                for quad in cylinder(b + 1) {
                    add_face(StackFace::Outer { zone: z, band: b }, quad);
                }
            }
        }
    }
    circles.sort_unstable();
    let mut edges = Vec::with_capacity(4 * circles.len());
    for &(p, l) in &circles {
        for q in 0..4 {
            edges.push(EdgeSpec {
                vertices: [v(p, l, q + 3), v(p, l, q)],
                curve: Curve::Arc {
                    through: at(p, radius(l), 90.0 * q as f64),
                },
                distribution: Distribution::Uniform,
            });
        }
    }

    // keep the vertices the blocks use, in their order
    let mut used = vec![false; vertices.len()];
    for block in &blocks {
        for &i in &block.vertices {
            used[i] = true;
        }
    }
    let mut new_id: BTreeMap<usize, usize> = BTreeMap::new();
    let mut kept = Vec::new();
    for (i, vertex) in vertices.into_iter().enumerate() {
        if used[i] {
            new_id.insert(i, kept.len());
            kept.push(vertex);
        }
    }
    let renumber = |i: usize| new_id.get(&i).copied().unwrap_or(0);
    for block in &mut blocks {
        block.vertices = block.vertices.map(renumber);
    }
    for edge in &mut edges {
        edge.vertices = edge.vertices.map(renumber);
    }
    for patch in &mut patches {
        for face in &mut patch.faces {
            *face = face.map(renumber);
        }
    }
    Ok(StackTopology {
        topology: BlockTopology {
            vertices: kept,
            edges,
            blocks,
            patches,
            surfaces: Vec::new(),
            junctions: Vec::new(),
            meshes: Vec::new(),
        },
        block_zone,
        block_band,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::{build, check};

    fn valve() -> RingStack {
        RingStack {
            radii: vec![0.003, 0.012, 0.016, 0.025],
            radial_cells: vec![1, 3, 2, 3],
            core_cells: 2,
            core_fraction: 0.55,
            stations: vec![0.0, 0.03, 0.036, 0.04, 0.09],
            axial_cells: vec![3, 2, 1, 4],
            active: vec![
                vec![false, true, false, false],
                vec![false, true, true, true],
                vec![false, false, false, true],
                vec![true, true, true, true],
            ],
        }
    }

    fn name(face: StackFace) -> String {
        match face {
            StackFace::Low { zone: 0, .. } => "inlet",
            StackFace::High { zone: 3, .. } => "outlet",
            StackFace::Outer { band: 3, .. } => "pipe_wall",
            StackFace::Outer { zone: 0, .. } => "port_wall",
            StackFace::Low { zone: 1, .. } => "seat",
            StackFace::Inner { band: 1, .. } => "valve_stem",
            _ => "valve_head",
        }
        .to_string()
    }

    /// Invariant (MOT-10): the stack with bands left out (a stem, a valve
    /// head) is a valid block topology whose grid has exactly the cells
    /// the counts give and encloses the fluid volume of the polygons, zone
    /// by zone. A wrong boundary rule (a face between a fluid band and a
    /// solid one not made a patch), a wrong block orientation or a missing
    /// circle edge breaks the topology check, the count or the volume.
    #[test]
    fn a_valve_stack_grids_to_its_polygon_volume() {
        let spec = valve();
        let stack = ring_stack(&spec, &name).unwrap();
        let checked = check(&stack.topology)
            .map_err(|i| format!("{i:?}"))
            .unwrap();
        assert_eq!(checked.cells, spec.cell_count());
        assert_eq!(stack.block_zone.len(), stack.topology.blocks.len());
        // 4 ring blocks per active ring, 5 for the disc
        assert_eq!(stack.topology.blocks.len(), 4 + 12 + 4 + 5 + 12);
        let grid = build(&stack.topology)
            .map_err(|i| format!("{i:?}"))
            .unwrap();
        assert_eq!(grid.hexes.len(), spec.cell_count());
        let expected: f64 = (0..4)
            .map(|z| spec.zone_area(z) * (spec.stations[z + 1] - spec.stations[z]))
            .sum();
        let volume: f64 = grid.volumes().iter().sum();
        assert!(
            (volume / expected - 1.0).abs() < 1e-12,
            "{volume} {expected}"
        );
        assert!((grid.boundary_volume() / expected - 1.0).abs() < 1e-12);
        let mut names: Vec<&str> = stack
            .topology
            .patches
            .iter()
            .map(|p| p.name.as_str())
            .collect();
        names.sort_unstable();
        assert_eq!(
            names,
            [
                "inlet",
                "outlet",
                "pipe_wall",
                "port_wall",
                "seat",
                "valve_head",
                "valve_stem"
            ]
        );
        // the valve head: its top (bands 1, 2), its rim and its bottom (the disc and two rings)
        let head = stack
            .topology
            .patches
            .iter()
            .find(|p| p.name == "valve_head")
            .unwrap();
        assert_eq!(head.faces.len(), 8 + 4 + 13);
        // every block has its axis along +x
        for block in &stack.topology.blocks {
            let p = |s: usize| stack.topology.vertices[block.vertices[s]];
            for s in 0..4 {
                let d = p(s + 4) - p(s);
                assert!(d.x > 0.0 && d.y == 0.0 && d.z == 0.0);
            }
        }
    }

    /// Invariant: a stack that cannot be built is refused with the reason.
    /// Dropping a line of `RingStack::check` breaks it.
    #[test]
    fn broken_stacks_are_refused() {
        let good = valve();
        let cases: [fn(&mut RingStack); 6] = [
            |s| s.radii[2] = 0.011,
            |s| s.stations[1] = 0.05,
            |s| s.axial_cells[0] = 0,
            |s| s.active[2][3] = false,
            |s| s.core_fraction = 0.95,
            |s| s.radial_cells.truncate(3),
        ];
        for change in cases {
            let mut s = good.clone();
            change(&mut s);
            assert!(ring_stack(&s, &name).is_err());
        }
    }
}
