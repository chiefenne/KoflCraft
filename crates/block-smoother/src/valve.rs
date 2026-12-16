//! The block topology of a relief valve section (stage BV1 of the relief
//! valve block-mesh plan): a container with a roof, a vent in the middle
//! of the roof, a plate resting on the roof over the vent with a thin gap,
//! sealed on the seat lands, and the open air above.
//!
//! ```text
//!   Q0 ----------- Qp ------ Qc                      (open top)
//!   |    O_top      |  P_top  |
//!   Os ___          |         |
//!   |     ``-- O_side Ptp ---- Ptc                   (plate top)
//!   Og ___       Pp |##plate##|
//!   |     ``O_gap-  Pp-Ps--Pv--Pc                    (plate bottom)
//!   T0 ----------- L0-S0--V1--V2   G_out G_in G_v    (gap)
//!   ###### roof ########## V1  |  N                  (neck)
//!   R0 ------------------- R1--R2
//!   |       C_left         |C_mid|                   (container)
//!   F0 ------------------- F1--F2
//! ```
//!
//! The section is symmetric about the middle of the vent (x = `width`/2);
//! the right half mirrors the left. The plate's vertices (`plate`) move
//! with its lift; everything else stays.
//!
//! **Where the cells are small.** The four corners of the gap that the
//! flow turns around get cells of `corner` (m) in both directions: the two
//! inlet corners (the roof's corners at the vent, V1) and the two outlet
//! corners (the plate's lower corners, Pp). The `gap` cells across the gap
//! have `gap_cell` at both walls. From the corners the cells grow
//! geometrically, and the thin rows of the gap do not run along the whole
//! roof: left of the plate (O_gap, O_side) they fan out to `fan_gap` and
//! `fan_side` (m) at the far boundary, so the grid is fine only near the
//! corners (graded conforming blocks, maintainer card 2026-12-16).
//!
//! **Walls that slide.** The roof's top, the vent's side walls and the
//! plate's underside are sliding edges: the smoother moves their nodes
//! along them. The seal line (S0 to Ps, where the plate rests on the land
//! at x = `width`/2 − `seal`/2) is held, so its faces stay one straight
//! line where the TFI puts them; the four gap corners and every other
//! boundary node stay too.

use crate::topology::{EdgeSpec, P2, Patch, Spacing, Topology};

/// The geometry and the cells of a relief valve section (m). The default
/// is the 20 ft container of FoehnCraft's relief valve case: 6.0 m x 2.4 m
/// inside, a roof of 10 cm with a vent of 1.0 m, a plate of 1.4 m x 3 cm on
/// a gap of 3 mm sealed 1.2 m apart, open air up to 5.5 m.
#[derive(Clone, Debug, PartialEq)]
pub struct ValveSection {
    /// Width of the container (and of the section).
    pub width: f64,
    /// Inside height of the container.
    pub height: f64,
    /// Thickness of the roof.
    pub roof: f64,
    /// Width of the vent.
    pub vent: f64,
    /// Width and thickness of the plate.
    pub plate_width: f64,
    pub plate_thickness: f64,
    /// The gap between roof and plate at rest.
    pub gap: f64,
    /// Distance between the two seal lines.
    pub seal: f64,
    /// Height of the top of the section.
    pub top: f64,
    /// Heights above the roof at the far boundary where the gap's rows and
    /// the plate side's rows end (they fan out from the plate).
    pub fan_gap: f64,
    pub fan_side: f64,
    /// How far the vent's columns spread at the floor (the container's
    /// lower vertex under the vent edge moves out by this much) and the
    /// plate edge's columns at the top (m).
    pub fan_floor: f64,
    pub fan_top: f64,
    /// Cell length at the four gap corners, across the gap at its walls,
    /// at the roof's lower vent corners and at the plate's upper corners.
    pub corner: f64,
    pub gap_cell: f64,
    pub neck_corner: f64,
    pub plate_corner: f64,
    /// Cells: container left of the vent, half the vent, container height,
    /// neck, gap, one seat land (seal to vent, seal to plate edge), roof
    /// left of the plate, plate side, above the plate, half the plate top.
    pub cells_container: usize,
    pub cells_half_vent: usize,
    pub cells_height: usize,
    pub cells_neck: usize,
    pub cells_gap: usize,
    pub cells_land: usize,
    pub cells_outside: usize,
    pub cells_plate_side: usize,
    pub cells_above: usize,
    pub cells_half_plate: usize,
}

impl Default for ValveSection {
    fn default() -> Self {
        Self {
            width: 6.0,
            height: 2.4,
            roof: 0.1,
            vent: 1.0,
            plate_width: 1.4,
            plate_thickness: 0.03,
            gap: 0.003,
            seal: 1.2,
            top: 5.5,
            fan_gap: 0.3,
            fan_side: 0.5,
            fan_floor: 0.8,
            fan_top: 0.6,
            corner: 5e-4,
            gap_cell: 2.5e-4,
            neck_corner: 3e-3,
            plate_corner: 2e-3,
            cells_container: 30,
            cells_half_vent: 20,
            cells_height: 30,
            cells_neck: 16,
            cells_gap: 8,
            cells_land: 16,
            cells_outside: 40,
            cells_plate_side: 12,
            cells_above: 30,
            cells_half_plate: 20,
        }
    }
}

/// The topology of a valve section and the vertices that move with the
/// plate.
#[derive(Clone, Debug, PartialEq)]
pub struct ValveTopology {
    pub topology: Topology,
    /// Vertices of the plate (they move by its lift along y).
    pub plate: Vec<usize>,
    /// The two seal lines, as vertex pairs (the held edges).
    pub seals: Vec<[usize; 2]>,
}

// vertices of the left half
const F0: usize = 0;
const F1: usize = 1;
const F2: usize = 2;
const R0: usize = 3;
const R1: usize = 4;
const R2: usize = 5;
const V1: usize = 6;
const V2: usize = 7;
const S0: usize = 8;
const L0: usize = 9;
const T0: usize = 10;
const PV: usize = 11;
const PC: usize = 12;
const PS: usize = 13;
const PP: usize = 14;
const PTP: usize = 15;
const PTC: usize = 16;
const OG: usize = 17;
const OS: usize = 18;
const Q0: usize = 19;
const QP: usize = 20;
const QC: usize = 21;
/// Vertices on the middle line (shared by both halves).
const MIDDLE: [usize; 6] = [F2, R2, V2, PC, PTC, QC];

impl ValveSection {
    /// Checks that the parts fit inside each other.
    pub fn validate(&self) -> Result<(), String> {
        let pos = [
            ("width", self.width),
            ("height", self.height),
            ("roof", self.roof),
            ("vent", self.vent),
            ("plate_width", self.plate_width),
            ("plate_thickness", self.plate_thickness),
            ("gap", self.gap),
            ("seal", self.seal),
            ("fan_gap", self.fan_gap),
            ("fan_side", self.fan_side),
            ("fan_floor", self.fan_floor),
            ("fan_top", self.fan_top),
            ("corner", self.corner),
            ("gap_cell", self.gap_cell),
            ("neck_corner", self.neck_corner),
            ("plate_corner", self.plate_corner),
        ];
        for (k, v) in pos {
            if !(v > 0.0 && v.is_finite()) {
                return Err(format!("valve section: `{k}` must be positive, got {v}"));
            }
        }
        if !(self.vent < self.seal && self.seal < self.plate_width && self.plate_width < self.width)
        {
            return Err(format!(
                "valve section: need vent < seal < plate_width < width, got {} < {} < {} < {}",
                self.vent, self.seal, self.plate_width, self.width
            ));
        }
        let yt = self.height + self.roof + self.gap + self.plate_thickness;
        let xp = 0.5 * (self.width - self.plate_width);
        if self.fan_floor >= 0.5 * (self.width - self.vent) || self.fan_top >= xp {
            return Err(format!(
                "valve section: `fan_floor` must be below {} m and `fan_top` below {} m (the \
                 container's and the domain's corners)",
                0.5 * (self.width - self.vent),
                xp
            ));
        }
        if self.top <= yt + self.fan_gap + self.fan_side || self.fan_gap <= self.gap {
            return Err(format!(
                "valve section: the far ends of the fanned rows (roof + {} m and + {} m) must lie \
                 above the gap and below the top {} m",
                self.fan_gap,
                self.fan_gap + self.fan_side,
                self.top
            ));
        }
        let counts = [
            self.cells_container,
            self.cells_half_vent,
            self.cells_height,
            self.cells_neck,
            self.cells_gap,
            self.cells_land,
            self.cells_outside,
            self.cells_plate_side,
            self.cells_above,
            self.cells_half_plate,
        ];
        if counts.contains(&0) {
            return Err("valve section: every cell count must be at least 1".into());
        }
        Ok(())
    }

    /// The topology.
    pub fn topology(&self) -> Result<ValveTopology, String> {
        self.validate()?;
        let xc = 0.5 * self.width;
        let xv = xc - 0.5 * self.vent;
        let xs = xc - 0.5 * self.seal;
        let xp = xc - 0.5 * self.plate_width;
        let y0 = self.height;
        let yr = y0 + self.roof;
        let yb = yr + self.gap;
        let yt = yb + self.plate_thickness;
        let half: Vec<P2> = vec![
            [0.0, 0.0],                               // F0
            [xv - self.fan_floor, 0.0],               // F1
            [xc, 0.0],                                // F2
            [0.0, y0],                                // R0
            [xv, y0],                                 // R1
            [xc, y0],                                 // R2
            [xv, yr],                                 // V1
            [xc, yr],                                 // V2
            [xs, yr],                                 // S0
            [xp, yr],                                 // L0
            [0.0, yr],                                // T0
            [xv, yb],                                 // PV
            [xc, yb],                                 // PC
            [xs, yb],                                 // PS
            [xp, yb],                                 // PP
            [xp, yt],                                 // PTP
            [xc, yt],                                 // PTC
            [0.0, yr + self.fan_gap],                 // OG
            [0.0, yr + self.fan_gap + self.fan_side], // OS
            [0.0, self.top],                          // Q0
            [xp - self.fan_top, self.top],            // QP
            [xc, self.top],                           // QC
        ];
        let nh = half.len();
        // the mirror of every left vertex (middle ones are their own)
        let mut vertices = half.clone();
        let mut mirror = vec![0; nh];
        for v in 0..nh {
            if MIDDLE.contains(&v) {
                mirror[v] = v;
            } else {
                mirror[v] = vertices.len();
                vertices.push([2.0 * xc - half[v][0], half[v][1]]);
            }
        }
        let blocks_half: [[usize; 4]; 10] = [
            [F0, F1, R1, R0],   // C_left
            [F1, F2, R2, R1],   // C_mid
            [R1, R2, V2, V1],   // N, the neck
            [V1, V2, PC, PV],   // G_v, the gap over the vent
            [S0, V1, PV, PS],   // G_in, seal to vent
            [L0, S0, PS, PP],   // G_out, plate edge to seal
            [T0, L0, PP, OG],   // O_gap
            [OG, PP, PTP, OS],  // O_side
            [OS, PTP, QP, Q0],  // O_top
            [PTP, PTC, QC, QP], // P_top
        ];
        let mut blocks: Vec<[usize; 4]> = blocks_half.to_vec();
        for b in blocks_half {
            blocks.push([mirror[b[1]], mirror[b[0]], mirror[b[3]], mirror[b[2]]]);
        }
        let ends = |first: Option<f64>, last: Option<f64>| Spacing::Ends { first, last };
        let u = Spacing::Uniform;
        let c = Some(self.corner);
        let g = Some(self.gap_cell);
        let n = Some(self.neck_corner);
        let p = Some(self.plate_corner);
        let half_edges: Vec<(usize, usize, usize, Spacing)> = vec![
            (F0, F1, self.cells_container, u),
            (R0, R1, self.cells_container, ends(None, n)),
            (F0, R0, self.cells_height, u),
            (
                F1,
                R1,
                self.cells_height,
                ends(None, Some(2.0 * self.neck_corner)),
            ),
            (
                F2,
                R2,
                self.cells_height,
                ends(None, Some(8.0 * self.neck_corner)),
            ),
            (F1, F2, self.cells_half_vent, u),
            (R1, R2, self.cells_half_vent, ends(n, None)),
            (R1, V1, self.cells_neck, ends(n, c)),
            (R2, V2, self.cells_neck, ends(n, c)),
            (V1, V2, self.cells_half_vent, ends(c, None)),
            (PV, PC, self.cells_half_vent, ends(c, None)),
            (V1, PV, self.cells_gap, ends(g, g)),
            (V2, PC, self.cells_gap, ends(g, g)),
            (S0, V1, self.cells_land, ends(None, c)),
            (PS, PV, self.cells_land, ends(None, c)),
            (S0, PS, self.cells_gap, ends(g, g)),
            (L0, S0, self.cells_land, ends(c, None)),
            (PP, PS, self.cells_land, ends(c, None)),
            (L0, PP, self.cells_gap, ends(g, g)),
            (T0, L0, self.cells_outside, ends(None, c)),
            (OG, PP, self.cells_outside, ends(None, c)),
            (T0, OG, self.cells_gap, u),
            (PP, PTP, self.cells_plate_side, ends(c, None)),
            (OG, OS, self.cells_plate_side, u),
            (OS, PTP, self.cells_outside, ends(None, p)),
            (PTP, QP, self.cells_above, ends(p, None)),
            (PTC, QC, self.cells_above, ends(p, None)),
            (OS, Q0, self.cells_above, u),
            (Q0, QP, self.cells_outside, u),
            (PTP, PTC, self.cells_half_plate, ends(p, None)),
            (QP, QC, self.cells_half_plate, u),
        ];
        let mut edges = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for (a, b, cells, spacing) in half_edges {
            for (x, y) in [(a, b), (mirror[a], mirror[b])] {
                if seen.insert((x.min(y), x.max(y))) {
                    edges.push(EdgeSpec {
                        a: x,
                        b: y,
                        cells,
                        spacing,
                    });
                }
            }
        }
        let both = |list: &[[usize; 2]]| -> Vec<[usize; 2]> {
            let mut out = list.to_vec();
            for e in list {
                let m = [mirror[e[0]], mirror[e[1]]];
                if !out
                    .iter()
                    .any(|o| (o[0] == m[0] && o[1] == m[1]) || (o[0] == m[1] && o[1] == m[0]))
                {
                    out.push(m);
                }
            }
            out
        };
        let mirrored = |list: &[[usize; 2]]| -> Vec<[usize; 2]> {
            list.iter().map(|e| [mirror[e[0]], mirror[e[1]]]).collect()
        };
        let roof_top = [[T0, L0], [L0, S0], [S0, V1]];
        let vent_wall = [[R1, V1]];
        let plate_under = [[PP, PS], [PS, PV], [PV, PC]];
        let left_open = [[T0, OG], [OG, OS], [OS, Q0]];
        let patches = vec![
            Patch {
                name: "ymin".into(),
                edges: both(&[[F0, F1], [F1, F2]]),
            },
            Patch {
                name: "xmin".into(),
                edges: vec![[F0, R0]],
            },
            Patch {
                name: "xmax".into(),
                edges: mirrored(&[[F0, R0]]),
            },
            Patch {
                name: "roof".into(),
                edges: both(&[[R0, R1], [R1, V1], [T0, L0], [L0, S0], [S0, V1]]),
            },
            Patch {
                name: "plate".into(),
                edges: both(&[[PP, PS], [PS, PV], [PV, PC], [PP, PTP], [PTP, PTC]]),
            },
            Patch {
                name: "open_left".into(),
                edges: left_open.to_vec(),
            },
            Patch {
                name: "open_right".into(),
                edges: mirrored(&left_open),
            },
            Patch {
                name: "ymax".into(),
                edges: both(&[[Q0, QP], [QP, QC]]),
            },
        ];
        let mut sliding = both(&roof_top);
        sliding.extend(both(&vent_wall));
        sliding.extend(both(&plate_under));
        let seals = both(&[[S0, PS]]);
        let mut plate: Vec<usize> = [PV, PC, PS, PP, PTP, PTC]
            .iter()
            .flat_map(|&v| [v, mirror[v]])
            .collect();
        plate.sort_unstable();
        plate.dedup();
        Ok(ValveTopology {
            topology: Topology {
                vertices,
                blocks,
                edges,
                patches,
                sliding,
                held: seals.clone(),
            },
            plate,
            seals,
        })
    }
}

/// The vertices of `t` with the plate lifted by `lift` (m) along y.
pub fn lifted(t: &ValveTopology, lift: f64) -> Vec<P2> {
    let mut v = t.topology.vertices.clone();
    for &p in &t.plate {
        v[p][1] += lift;
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plane::{Options, min_corner_sine, smooth};
    use crate::topology::Grid;

    /// Invariant: the default section builds a valid grid of about 10k
    /// cells whose cells are fine (`corner`) at the four gap corners, the
    /// smoother keeps it unfolded from the seat to a lift of 15 cm with
    /// warm starts, the sliding walls keep their nodes on them and the seal
    /// line stays straight. A wrong mirror, a lost spacing law or a
    /// sliding node that leaves its wall breaks one of these.
    #[test]
    fn container_section_lifts_without_folding() {
        let s = ValveSection::default();
        let v = s.topology().unwrap();
        let g = Grid::build(&v.topology).unwrap();
        assert!(
            (9_000..11_000).contains(&g.quads.len()),
            "{}",
            g.quads.len()
        );
        let x0 = g.reference();
        assert!(min_corner_sine(&g, &x0) > 0.0);
        // the cells at the four gap corners
        let xc = 0.5 * s.width;
        let corners = [
            [xc - 0.5 * s.vent, s.height + s.roof],
            [xc + 0.5 * s.vent, s.height + s.roof],
            [xc - 0.5 * s.plate_width, s.height + s.roof + s.gap],
            [xc + 0.5 * s.plate_width, s.height + s.roof + s.gap],
        ];
        for c in corners {
            let k = x0
                .iter()
                .position(|p| (p[0] - c[0]).abs() < 1e-12 && (p[1] - c[1]).abs() < 1e-12)
                .expect("corner node");
            let shortest = g
                .quads
                .iter()
                .filter(|q| q.contains(&k))
                .flat_map(|q| (0..4).map(move |i| [q[i], q[(i + 1) % 4]]))
                .filter(|e| e[0] == k || e[1] == k)
                .map(|e| (x0[e[0]][0] - x0[e[1]][0]).hypot(x0[e[0]][1] - x0[e[1]][1]))
                .fold(f64::INFINITY, f64::min);
            assert!(
                shortest <= 1.01 * s.corner.max(s.gap_cell),
                "{c:?}: {shortest}"
            );
        }
        let opts = Options::default();
        let (mut x, r) = smooth(&g, &x0, &x0, &opts).unwrap();
        assert!(r.min_det_after > 0.0, "{r:?}");
        let mut t_prev = x0.clone();
        for lift in [0.005, 0.02, 0.05, 0.1, 0.15] {
            let target = g.tfi(&lifted(&v, lift));
            // the warm start: the last smoothed grid moved with the TFI
            let start: Vec<P2> = x
                .iter()
                .zip(target.iter().zip(&t_prev))
                .map(|(a, (t, p))| [a[0] + t[0] - p[0], a[1] + t[1] - p[1]])
                .collect();
            let (y, r) = smooth(&g, &target, &start, &opts).unwrap();
            assert!(
                r.min_det_after > 0.0 && min_corner_sine(&g, &y) > 0.05,
                "lift {lift}: {r:?}"
            );
            // sliding nodes on their walls, held seal nodes where the TFI puts them
            for f in &g.boundary {
                for &n in &f.nodes {
                    let a = target[f.nodes[0]];
                    let b = target[f.nodes[1]];
                    let d = [b[0] - a[0], b[1] - a[1]];
                    let off =
                        ((y[n][0] - a[0]) * d[1] - (y[n][1] - a[1]) * d[0]) / d[0].hypot(d[1]);
                    assert!(off.abs() < 1e-9, "lift {lift}: node {n} {off}");
                }
            }
            for (n, held) in g.on_held.iter().enumerate() {
                if *held {
                    assert_eq!(y[n], target[n]);
                }
            }
            x = y;
            t_prev = target;
        }
    }

    /// Invariant: parts that do not fit are refused with their keys.
    #[test]
    fn misfit_parts_are_refused() {
        let s = ValveSection {
            seal: 0.9,
            vent: 1.0,
            ..ValveSection::default()
        };
        assert!(s.topology().unwrap_err().contains("vent < seal"));
        let s = ValveSection {
            fan_gap: 0.001,
            ..ValveSection::default()
        };
        assert!(s.topology().is_err());
    }
}
