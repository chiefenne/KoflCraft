//! The lattice frame of a zone (PS-06, PS-07): an origin and a rotation that
//! carry world points into the lattice coordinates the generators use.
//! Cells round the lattice z axis are the phases' matter ([`crate::phase`]).

/// A rigid frame: `local = R (world - origin)`, the rows of `R` are the
/// lattice axes in world coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub origin: [f64; 3],
    pub axes: [[f64; 3]; 3],
}

impl Default for Frame {
    fn default() -> Self {
        Self {
            origin: [0.0; 3],
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    (n > 1e-12 && n.is_finite()).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

impl Frame {
    /// The lattice turned by `angle_deg` about `axis` (right hand), at
    /// `origin`. `None` when the axis has no length.
    pub fn rotated(origin: [f64; 3], axis: [f64; 3], angle_deg: f64) -> Option<Self> {
        let k = unit(axis)?;
        let (s, c) = angle_deg.to_radians().sin_cos();
        // Rodrigues' formula: the lattice axes are the turned world axes.
        let rot = |v: [f64; 3]| {
            let kxv = cross(k, v);
            let kv = dot(k, v);
            [
                v[0] * c + kxv[0] * s + k[0] * kv * (1.0 - c),
                v[1] * c + kxv[1] * s + k[1] * kv * (1.0 - c),
                v[2] * c + kxv[2] * s + k[2] * kv * (1.0 - c),
            ]
        };
        Some(Self {
            origin,
            axes: [
                rot([1.0, 0.0, 0.0]),
                rot([0.0, 1.0, 0.0]),
                rot([0.0, 0.0, 1.0]),
            ],
        })
    }

    /// The lattice z axis along `dir` (channels of a honeycomb run along
    /// it); x is the world axis least parallel to `dir`, made orthogonal.
    pub fn aligned_z(origin: [f64; 3], dir: [f64; 3]) -> Option<Self> {
        let z = unit(dir)?;
        let pick = if z[0].abs() <= z[1].abs() && z[0].abs() <= z[2].abs() {
            [1.0, 0.0, 0.0]
        } else if z[1].abs() <= z[2].abs() {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let d = dot(pick, z);
        let x = unit([pick[0] - d * z[0], pick[1] - d * z[1], pick[2] - d * z[2]])?;
        let y = cross(z, x);
        Some(Self {
            origin,
            axes: [x, y, z],
        })
    }

    /// World point to lattice coordinates.
    pub fn to_local(&self, p: [f64; 3]) -> [f64; 3] {
        let d = [
            p[0] - self.origin[0],
            p[1] - self.origin[1],
            p[2] - self.origin[2],
        ];
        [
            dot(self.axes[0], d),
            dot(self.axes[1], d),
            dot(self.axes[2], d),
        ]
    }

    /// Lattice coordinates to world point.
    pub fn to_world(&self, q: [f64; 3]) -> [f64; 3] {
        let a = self.axes;
        [
            self.origin[0] + a[0][0] * q[0] + a[1][0] * q[1] + a[2][0] * q[2],
            self.origin[1] + a[0][1] * q[0] + a[1][1] * q[1] + a[2][1] * q[2],
            self.origin[2] + a[0][2] * q[0] + a[1][2] * q[1] + a[2][2] * q[2],
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: a frame is rigid and the two maps undo each other;
    /// `align_z` puts the lattice z axis on the given direction, and a
    /// turn by 90° about z carries the lattice x axis to world y. A
    /// transposed matrix passes the round trip but fails the turn, so
    /// both are checked here (the generators never see world points
    /// otherwise in stage 1).
    #[test]
    fn frames_are_rigid_and_point_the_right_way() {
        let f = Frame::rotated([1.0, 2.0, 3.0], [0.3, -0.4, 0.8], 37.0).expect("axis");
        let p = [0.7, -1.1, 2.5];
        let back = f.to_world(f.to_local(p));
        for i in 0..3 {
            assert!((back[i] - p[i]).abs() < 1e-12);
        }
        let turn = Frame::rotated([0.0; 3], [0.0, 0.0, 1.0], 90.0).expect("axis");
        let w = turn.to_world([1.0, 0.0, 0.0]);
        assert!((w[0]).abs() < 1e-12 && (w[1] - 1.0).abs() < 1e-12, "{w:?}");
        let a = Frame::aligned_z([0.0; 3], [1.0, 1.0, 0.0]).expect("dir");
        let z = a.to_world([0.0, 0.0, 1.0]);
        let s = 0.5_f64.sqrt();
        assert!((z[0] - s).abs() < 1e-12 && (z[1] - s).abs() < 1e-12 && z[2].abs() < 1e-12);
        assert!(Frame::aligned_z([0.0; 3], [0.0; 3]).is_none());
    }
}
