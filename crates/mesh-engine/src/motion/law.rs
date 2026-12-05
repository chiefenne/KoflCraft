//! The motion laws of a motion bundle (`docs/motion-bundle.md`, section 5):
//! the scalar displacement `s(theta)` of a body along its axis. The file
//! form is [`MotionLaw`]; [`Law`] is the checked form that evaluates.
//!
//! Sources: the crank-slider relation is plane trigonometry (any engine
//! text, e.g. Heywood 1988, section 2.2, extended by the pin offset); the
//! periodic cubic spline is the standard one (de Boor 1978, chapter IV)
//! and the monotone slopes are those of Fritsch and Butland (1984, SIAM J.
//! Sci. Stat. Comput. 5, 300-304).

use serde::{Deserialize, Serialize};

/// How a table is interpolated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Interpolation {
    Linear,
    CubicPeriodic,
    MonotoneCubic,
}

/// A motion law as `motion.json` holds it.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MotionLaw {
    CrankSlider {
        stroke: f64,
        rod: f64,
        #[serde(default)]
        pin_offset: f64,
        #[serde(default)]
        tdc: f64,
    },
    Harmonic {
        amplitude: f64,
        #[serde(default)]
        phase: f64,
    },
    Table {
        theta: Vec<f64>,
        s: Vec<f64>,
        interpolation: Interpolation,
    },
}

/// A motion law as a `motion.build` configuration gives it. Only the
/// crank-slider differs from the file form [`MotionLaw`]: it takes the
/// crankshaft offset as well as the piston pin offset, and its `tdc` is top
/// dead centre itself, the angle where the piston stands highest.
/// [`MotionInput::to_file`] gives the law `motion.json` holds (format 0.2,
/// unchanged): one offset, pin less crank, and `tdc` the angle where the
/// crank is parallel to the cylinder axis.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MotionInput {
    CrankSlider {
        /// Twice the crank radius.
        stroke: f64,
        rod: f64,
        /// The piston pin's distance from the cylinder axis, positive on
        /// the side where the crank pin is a quarter turn after top dead
        /// centre.
        #[serde(default)]
        pin_offset: f64,
        /// The crankshaft's distance from the cylinder axis, positive on
        /// the same side.
        #[serde(default)]
        crank_offset: f64,
        /// The angle of top dead centre, degrees.
        #[serde(default)]
        tdc: f64,
    },
    Harmonic {
        amplitude: f64,
        #[serde(default)]
        phase: f64,
    },
    Table {
        theta: Vec<f64>,
        s: Vec<f64>,
        interpolation: Interpolation,
    },
}

impl MotionInput {
    /// The law as `motion.json` holds it. For the crank-slider the two
    /// offsets act as one, e = pin_offset − crank_offset (the crank-slider
    /// only sees where the pin runs beside the crankshaft), and the crank
    /// is parallel to the cylinder axis asin(e / (rod + r)) before top
    /// dead centre, where crank and rod stand in one line. With e = 0 the
    /// file law is the input law to the bit.
    pub fn to_file(&self) -> Result<MotionLaw, String> {
        Ok(match self {
            Self::CrankSlider {
                stroke,
                rod,
                pin_offset,
                crank_offset,
                tdc,
            } => {
                finite(*stroke, "stroke")?;
                finite(*rod, "rod")?;
                finite(*pin_offset, "pin_offset")?;
                finite(*crank_offset, "crank_offset")?;
                finite(*tdc, "tdc")?;
                let r = 0.5 * stroke;
                if r <= 0.0 {
                    return Err("stroke must be positive".into());
                }
                let e = pin_offset - crank_offset;
                if *rod <= r + e.abs() {
                    return Err(format!(
                        "rod must be longer than stroke / 2 + |pin_offset - crank_offset| = {:e}",
                        r + e.abs()
                    ));
                }
                MotionLaw::CrankSlider {
                    stroke: *stroke,
                    rod: *rod,
                    pin_offset: e,
                    tdc: tdc - (e / (rod + r)).asin().to_degrees(),
                }
            }
            Self::Harmonic { amplitude, phase } => MotionLaw::Harmonic {
                amplitude: *amplitude,
                phase: *phase,
            },
            Self::Table {
                theta,
                s,
                interpolation,
            } => MotionLaw::Table {
                theta: theta.clone(),
                s: s.clone(),
                interpolation: *interpolation,
            },
        })
    }
}

/// The number of angles of `bodies[].check`.
pub const CHECK_ANGLES: usize = 13;

enum Kind {
    CrankSlider {
        r: f64,
        rod: f64,
        e: f64,
        tdc: f64,
        /// `sqrt(rod² − e²)`: the rod's part of the pin height at `tdc`.
        reach: f64,
    },
    Harmonic {
        amplitude: f64,
        phase: f64,
    },
    Table {
        theta: Vec<f64>,
        s: Vec<f64>,
        /// Second derivatives (`cubic_periodic`) or slopes
        /// (`monotone_cubic`) at the knots; empty for `linear`.
        m: Vec<f64>,
        interpolation: Interpolation,
    },
}

/// A checked motion law with its period.
pub struct Law {
    kind: Kind,
    period: f64,
}

fn finite(value: f64, what: &str) -> Result<(), String> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(format!("{what} must be a finite number"))
    }
}

/// Solve the cyclic tridiagonal system `a[i] x[i-1] + b[i] x[i] + c[i]
/// x[i+1] = d[i]` (indices wrap) of at least three rows by the Thomas
/// algorithm with the Sherman-Morrison correction. The spline systems are
/// strictly diagonally dominant, so no pivoting is needed.
fn solve_cyclic(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Vec<f64> {
    let n = d.len();
    let gamma = -b[0];
    let mut diag = b.to_vec();
    diag[0] -= gamma;
    diag[n - 1] -= a[0] * c[n - 1] / gamma;
    let mut u = vec![0.0; n];
    u[0] = gamma;
    u[n - 1] = c[n - 1];
    let thomas = |rhs: &[f64]| {
        let mut cp = vec![0.0; n];
        let mut x = vec![0.0; n];
        cp[0] = c[0] / diag[0];
        x[0] = rhs[0] / diag[0];
        for i in 1..n {
            let m = diag[i] - a[i] * cp[i - 1];
            cp[i] = c[i] / m;
            x[i] = (rhs[i] - a[i] * x[i - 1]) / m;
        }
        for i in (0..n - 1).rev() {
            x[i] -= cp[i] * x[i + 1];
        }
        x
    };
    let y = thomas(d);
    let z = thomas(&u);
    let v_last = a[0] / gamma;
    let factor = (y[0] + v_last * y[n - 1]) / (1.0 + z[0] + v_last * z[n - 1]);
    y.iter().zip(&z).map(|(y, z)| y - factor * z).collect()
}

impl Law {
    /// Check a law for a cycle of `period` (in degrees) and prepare it.
    pub fn new(law: &MotionLaw, period: f64) -> Result<Self, String> {
        if !(period.is_finite() && period > 0.0) {
            return Err("the period must be a positive number".into());
        }
        let kind = match law {
            MotionLaw::CrankSlider {
                stroke,
                rod,
                pin_offset,
                tdc,
            } => {
                finite(*stroke, "stroke")?;
                finite(*rod, "rod")?;
                finite(*pin_offset, "pin_offset")?;
                finite(*tdc, "tdc")?;
                let r = 0.5 * stroke;
                if r.is_nan() || r <= 0.0 {
                    return Err("stroke must be positive".into());
                }
                if rod.is_nan() || *rod <= r + pin_offset.abs() {
                    return Err(format!(
                        "rod must be longer than stroke / 2 + |pin_offset| = {:e}",
                        r + pin_offset.abs()
                    ));
                }
                let turns = period / 360.0;
                if (turns - turns.round()).abs() > 1e-9 || turns.round() < 1.0 {
                    return Err(
                        "a crank_slider needs a period that is a multiple of 360 degrees".into(),
                    );
                }
                Kind::CrankSlider {
                    r,
                    rod: *rod,
                    e: *pin_offset,
                    tdc: *tdc,
                    reach: (rod * rod - pin_offset * pin_offset).sqrt(),
                }
            }
            MotionLaw::Harmonic { amplitude, phase } => {
                finite(*amplitude, "amplitude")?;
                finite(*phase, "phase")?;
                Kind::Harmonic {
                    amplitude: *amplitude,
                    phase: *phase,
                }
            }
            MotionLaw::Table {
                theta,
                s,
                interpolation,
            } => {
                if theta.len() != s.len() {
                    return Err(format!(
                        "a table has {} angles for {} values",
                        theta.len(),
                        s.len()
                    ));
                }
                if theta.iter().chain(s).any(|v| !v.is_finite()) {
                    return Err("a table holds a value that is not a finite number".into());
                }
                let (mut theta, mut s) = (theta.clone(), s.clone());
                // a table may repeat its first point one period later
                if let (Some(&first), Some(&last)) = (theta.first(), theta.last())
                    && theta.len() > 1
                    && (last - first - period).abs() <= 1e-12 * period
                {
                    if s.first() != s.last() {
                        return Err(
                            "a table that repeats its first angle one period later must repeat its value"
                                .into(),
                        );
                    }
                    theta.pop();
                    s.pop();
                }
                let least = if *interpolation == Interpolation::Linear {
                    2
                } else {
                    3
                };
                if theta.len() < least {
                    return Err(format!("this table needs at least {least} knots"));
                }
                if theta.windows(2).any(|w| w[1] <= w[0]) {
                    return Err("the angles of a table must rise strictly".into());
                }
                let n = theta.len();
                if theta[n - 1] - theta[0] >= period {
                    return Err("the angles of a table must lie inside one period".into());
                }
                let h: Vec<f64> = (0..n)
                    .map(|i| {
                        if i + 1 < n {
                            theta[i + 1] - theta[i]
                        } else {
                            theta[0] + period - theta[i]
                        }
                    })
                    .collect();
                let secant: Vec<f64> = (0..n).map(|i| (s[(i + 1) % n] - s[i]) / h[i]).collect();
                let before = |i: usize| (i + n - 1) % n;
                let m = match interpolation {
                    Interpolation::Linear => Vec::new(),
                    Interpolation::CubicPeriodic => {
                        let a: Vec<f64> = (0..n).map(|i| h[before(i)]).collect();
                        let b: Vec<f64> = (0..n).map(|i| 2.0 * (h[before(i)] + h[i])).collect();
                        let d: Vec<f64> = (0..n)
                            .map(|i| 6.0 * (secant[i] - secant[before(i)]))
                            .collect();
                        solve_cyclic(&a, &b, &h, &d)
                    }
                    Interpolation::MonotoneCubic => (0..n)
                        .map(|i| {
                            let (d0, d1) = (secant[before(i)], secant[i]);
                            if d0 * d1 <= 0.0 {
                                0.0
                            } else {
                                let w1 = 2.0 * h[i] + h[before(i)];
                                let w2 = h[i] + 2.0 * h[before(i)];
                                (w1 + w2) / (w1 / d0 + w2 / d1)
                            }
                        })
                        .collect(),
                };
                Kind::Table {
                    theta,
                    s,
                    m,
                    interpolation: *interpolation,
                }
            }
        };
        Ok(Self { kind, period })
    }

    /// The displacement at `theta` (degrees).
    pub fn s(&self, theta: f64) -> f64 {
        match &self.kind {
            Kind::CrankSlider {
                r,
                rod,
                e,
                tdc,
                reach,
            } => {
                // the crank's part and the rod's part are each a difference
                // of like terms, so both are 0 at `tdc` and the law is
                // exactly 0 there (the sum r + reach − r − reach is not)
                let phi = (theta - tdc).to_radians();
                let lateral = r * phi.sin() - e;
                r * (phi.cos() - 1.0) + ((rod * rod - lateral * lateral).sqrt() - reach)
            }
            Kind::Harmonic { amplitude, phase } => {
                let angle = std::f64::consts::TAU * (theta - phase) / self.period;
                -0.5 * amplitude * (1.0 - angle.cos())
            }
            Kind::Table {
                theta: knots,
                s,
                m,
                interpolation,
            } => {
                let n = knots.len();
                let mut offset = (theta - knots[0]).rem_euclid(self.period);
                if offset.is_nan() || offset >= self.period {
                    // rem_euclid can round up to the period itself
                    offset = 0.0;
                }
                // the interval i with knots[i] <= knots[0] + offset < knots[i + 1]
                let i = knots
                    .partition_point(|&k| k - knots[0] <= offset)
                    .clamp(1, n)
                    - 1;
                let j = (i + 1) % n;
                let h = if j == 0 {
                    knots[0] + self.period - knots[i]
                } else {
                    knots[j] - knots[i]
                };
                let u = offset - (knots[i] - knots[0]);
                match interpolation {
                    Interpolation::Linear => s[i] + u * (s[j] - s[i]) / h,
                    Interpolation::CubicPeriodic => {
                        s[i] + u * ((s[j] - s[i]) / h - h * (2.0 * m[i] + m[j]) / 6.0)
                            + u * u * m[i] / 2.0
                            + u * u * u * (m[j] - m[i]) / (6.0 * h)
                    }
                    Interpolation::MonotoneCubic => {
                        // The Hermite curve, written from the nearer knot:
                        // with `blend(x) = 3x² − 2x³` the value part is
                        // s_i + (s_j − s_i) blend(t), or the same from s_j.
                        // So a flat part (equal values, slopes 0) is flat
                        // to the last bit and each end is its knot value;
                        // the sum of basis functions times values is not.
                        let t = u / h;
                        let back = 1.0 - t;
                        let blend = |x: f64| x * x * (3.0 - 2.0 * x);
                        let value = if t <= 0.5 {
                            s[i] + (s[j] - s[i]) * blend(t)
                        } else {
                            s[j] - (s[j] - s[i]) * blend(back)
                        };
                        value + h * t * back * (m[i] * back - m[j] * t)
                    }
                }
            }
        }
    }

    /// The angles and values of `bodies[].check`: 13 angles over the period.
    pub fn check_values(&self) -> (Vec<f64>, Vec<f64>) {
        let theta: Vec<f64> = (0..CHECK_ANGLES)
            .map(|k| self.period * k as f64 / CHECK_ANGLES as f64)
            .collect();
        let s = theta.iter().map(|&t| self.s(t)).collect();
        (theta, s)
    }

    /// For a crank-slider, the law at top and at bottom dead centre, where
    /// crank and rod stand in one line: the pin is sqrt((rod ± r)² − e²)
    /// above the crankshaft there. Without an offset these are exactly 0
    /// and −stroke. None for the other laws.
    pub fn dead_centres(&self) -> Option<(f64, f64)> {
        let Kind::CrankSlider {
            r, rod, e, reach, ..
        } = &self.kind
        else {
            return None;
        };
        if *e == 0.0 {
            return Some((0.0, -2.0 * r));
        }
        let top = ((rod + r) * (rod + r) - e * e).sqrt();
        let bottom = ((rod - r) * (rod - r) - e * e).sqrt();
        Some((top - reach - r, bottom - reach - r))
    }

    /// The largest |s| over a fine scan of the period, for tolerances.
    pub fn largest(&self) -> f64 {
        (0..=720)
            .map(|k| self.s(self.period * k as f64 / 720.0).abs())
            .fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(interpolation: Interpolation) -> MotionLaw {
        MotionLaw::Table {
            theta: vec![0.0, 60.0, 120.0, 180.0, 240.0, 300.0],
            s: vec![0.001, 0.001, 0.004, 0.009, 0.004, 0.001],
            interpolation,
        }
    }

    /// Invariant (MOT-03): the crank-slider is exactly 0 at top dead
    /// centre (with a pin offset too) and −stroke at bottom dead centre,
    /// has the closed-form value at 90° to a few rounding steps, and
    /// shifts with `tdc`. A sign error, a missing square root or degrees
    /// taken as radians breaks one of the values; summing the pin height
    /// before subtracting it (r + reach − r − reach) breaks the exact 0.
    #[test]
    fn the_crank_slider_has_its_closed_form_values() {
        let law = |tdc: f64, e: f64| {
            Law::new(
                &MotionLaw::CrankSlider {
                    stroke: 0.086,
                    rod: 0.148,
                    pin_offset: e,
                    tdc,
                },
                720.0,
            )
            .unwrap()
        };
        let l = law(0.0, 0.0);
        assert_eq!(l.s(0.0), 0.0);
        assert_eq!(l.s(720.0), 0.0);
        assert!((l.s(180.0) + 0.086).abs() < 1e-16);
        // the closed form, summed in another order: equal to a few
        // rounding steps of 0.05 (7e-18 each), not to the bit
        let at90 = -(0.043 + 0.148 - (0.148f64 * 0.148 - 0.043 * 0.043).sqrt());
        assert!((l.s(90.0) - at90).abs() < 1e-16);
        assert!((l.s(450.0) - at90).abs() < 1e-15);
        assert!((law(10.0, 0.0).s(100.0) - at90).abs() < 1e-16);
        assert_eq!(law(10.0, 0.0).s(10.0), 0.0);
        // with an offset the pin is higher than at tdc a little before it
        let o = law(0.0, 0.004);
        assert_eq!(o.s(0.0), 0.0);
        assert!(o.s(2.0) > 0.0 && o.s(-2.0) < 0.0);
        for bad in [
            MotionLaw::CrankSlider {
                stroke: 0.086,
                rod: 0.04,
                pin_offset: 0.0,
                tdc: 0.0,
            },
            MotionLaw::CrankSlider {
                stroke: -0.086,
                rod: 0.148,
                pin_offset: 0.0,
                tdc: 0.0,
            },
        ] {
            assert!(Law::new(&bad, 360.0).is_err());
        }
        assert!(
            Law::new(
                &MotionLaw::CrankSlider {
                    stroke: 0.086,
                    rod: 0.148,
                    pin_offset: 0.0,
                    tdc: 0.0
                },
                300.0
            )
            .is_err()
        );
    }

    /// Invariant (MOT-24): the crankshaft offset and the pin offset act
    /// as one, pin less crank; the `tdc` of the input is top dead centre
    /// itself (the piston highest, crank and rod in one line), and the
    /// file law puts the crank parallel to the axis asin(e / (rod + r))
    /// before it. Bottom dead centre is 180° + asin(e / (rod − r)) after
    /// that, the travel sqrt((rod + r)² − e²) − sqrt((rod − r)² − e²), a
    /// little more than the stroke. Without an offset the file law is the
    /// input law to the bit. A sign error in the offset or in the shift of
    /// `tdc`, or the two offsets added, breaks it.
    #[test]
    fn crank_and_pin_offset_act_as_one_from_true_top_dead_centre() {
        let input = |pin: f64, crank: f64, tdc: f64| MotionInput::CrankSlider {
            stroke: 0.09,
            rod: 0.15,
            pin_offset: pin,
            crank_offset: crank,
            tdc,
        };
        assert_eq!(
            input(0.0, 0.0, 30.0).to_file().unwrap(),
            MotionLaw::CrankSlider {
                stroke: 0.09,
                rod: 0.15,
                pin_offset: 0.0,
                tdc: 30.0
            }
        );
        let file = input(0.004, -0.009, 0.0).to_file().unwrap();
        assert_eq!(file, input(0.013, 0.0, 0.0).to_file().unwrap());
        let MotionLaw::CrankSlider {
            pin_offset, tdc, ..
        } = file
        else {
            panic!("{file:?}");
        };
        assert_eq!(pin_offset, 0.013);
        assert!((tdc + 3.822553729274344).abs() < 1e-12, "{tdc}");
        let law = Law::new(&file, 360.0).unwrap();
        // closed forms summed in another order: equal to a few rounding
        // steps of the lengths (0.2 m: 4e-17 each), not to the bit
        let (top, bottom) = law.dead_centres().unwrap();
        assert!((top - 1.3057925182358154e-4).abs() < 4e-16, "{top}");
        assert!(
            (top - bottom - 0.09037405389119613).abs() < 4e-16,
            "{bottom}"
        );
        // the law is highest at 0 and lowest at bottom dead centre
        assert!((law.s(0.0) - top).abs() < 4e-16);
        assert!(law.s(0.5) < top && law.s(-0.5) < top && law.s(359.5) < top);
        let at = 183.28945875795236;
        assert!((law.s(at) - bottom).abs() < 4e-16);
        assert!(law.s(at + 0.5) > bottom && law.s(at - 0.5) > bottom);
        // without an offset: exactly 0 and minus the stroke
        let plain = Law::new(&input(0.0, 0.0, 0.0).to_file().unwrap(), 360.0).unwrap();
        assert_eq!(plain.dead_centres(), Some((0.0, -0.09)));
        let error = input(0.0, 0.11, 0.0).to_file().unwrap_err();
        assert!(error.contains("pin_offset - crank_offset"), "{error}");
        assert!(
            MotionInput::Harmonic {
                amplitude: 0.01,
                phase: 5.0
            }
            .to_file()
            .is_ok_and(|l| l
                == MotionLaw::Harmonic {
                    amplitude: 0.01,
                    phase: 5.0
                })
        );
    }

    /// Invariant (MOT-03): every table interpolation passes through its
    /// knots, repeats after one period and is continuous across the wrap;
    /// the periodic spline also has a continuous first and second
    /// derivative at every knot (the wrap included), and the monotone
    /// curve stays inside its neighbours, so the flat part stays flat to
    /// the last bit (a lift of exactly 0 stays exactly 0). A wrong wrap
    /// index, a wrong cyclic solve or a wrong basis function breaks one of
    /// these; summing basis functions times values (which add up to 1 only
    /// to rounding) breaks the exact flat part.
    #[test]
    fn tables_interpolate_periodically() {
        let period = 360.0;
        let knots = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0];
        let values = [0.001, 0.001, 0.004, 0.009, 0.004, 0.001];
        for interpolation in [
            Interpolation::Linear,
            Interpolation::CubicPeriodic,
            Interpolation::MonotoneCubic,
        ] {
            let law = Law::new(&table(interpolation), period).unwrap();
            for (k, v) in knots.iter().zip(values) {
                assert!((law.s(*k) - v).abs() < 1e-17, "{interpolation:?} {k}");
                assert!((law.s(k + period) - v).abs() < 1e-15);
                assert!((law.s(k - 2.0 * period) - v).abs() < 1e-15);
                // continuous at the knot
                assert!((law.s(k - 1e-9) - law.s(k + 1e-9)).abs() < 1e-10);
            }
            assert!((law.s(359.999_999_999) - 0.001).abs() < 1e-10);
        }
        let spline = Law::new(&table(Interpolation::CubicPeriodic), period).unwrap();
        let (h, e) = (1e-3, 1e-2);
        for k in knots {
            let d1 = |t: f64| (spline.s(t + h) - spline.s(t - h)) / (2.0 * h);
            let d2 = |t: f64| (spline.s(t + h) - 2.0 * spline.s(t) + spline.s(t - h)) / (h * h);
            assert!(
                (d1(k - e) - d1(k + e)).abs() < 2e-7,
                "first derivative at {k}"
            );
            assert!(
                (d2(k - e) - d2(k + e)).abs() < 2e-7,
                "second derivative at {k}"
            );
        }
        let monotone = Law::new(&table(Interpolation::MonotoneCubic), period).unwrap();
        for i in 0..=600 {
            let t = 300.0 + 120.0 * i as f64 / 600.0; // the flat part, across the wrap
            assert_eq!(monotone.s(t), 0.001, "{t}");
        }
        for i in 0..=100 {
            let v = monotone.s(60.0 + 60.0 * i as f64 / 100.0);
            assert!((0.001..=0.004).contains(&v));
        }
        // next to a knot, on either side, the curve is still inside
        for k in [60.0, 120.0, 180.0, 240.0, 300.0] {
            for side in [-1e-9, -1e-12, 1e-12, 1e-9] {
                let v = monotone.s(k + side);
                assert!((0.001..=0.009).contains(&v), "{k} {side}");
            }
        }
        // a valve that rests on a lift of 0: exactly 0 on the whole flat part
        let closing = Law::new(
            &MotionLaw::Table {
                theta: vec![0.0, 60.0, 120.0, 180.0, 240.0, 300.0],
                s: vec![0.0, 0.0, 0.004, 0.009, 0.004, 0.0],
                interpolation: Interpolation::MonotoneCubic,
            },
            period,
        )
        .unwrap();
        for i in 0..=600 {
            let t = 300.0 + 120.0 * i as f64 / 600.0;
            assert_eq!(closing.s(t), 0.0, "{t}");
        }
        for i in 1..600 {
            assert!(closing.s(60.0 + 240.0 * i as f64 / 600.0) > 0.0);
        }
        // the spline overshoots next to the flat part; that is its nature
        assert!((0..100).any(|i| spline.s(i as f64 * 0.6) < 0.001));
    }

    /// Invariant (MOT-03): a table may repeat its first point one period
    /// later and then is the same law; tables that cannot be a periodic
    /// function are refused. Dropping a check of `Law::new` breaks it.
    #[test]
    fn tables_are_checked() {
        let closed = MotionLaw::Table {
            theta: vec![0.0, 60.0, 120.0, 180.0, 240.0, 300.0, 360.0],
            s: vec![0.001, 0.001, 0.004, 0.009, 0.004, 0.001, 0.001],
            interpolation: Interpolation::CubicPeriodic,
        };
        let a = Law::new(&closed, 360.0).unwrap();
        let b = Law::new(&table(Interpolation::CubicPeriodic), 360.0).unwrap();
        for i in 0..72 {
            assert_eq!(a.s(5.0 * i as f64), b.s(5.0 * i as f64));
        }
        let bad = |theta: Vec<f64>, s: Vec<f64>, interpolation| {
            Law::new(
                &MotionLaw::Table {
                    theta,
                    s,
                    interpolation,
                },
                360.0,
            )
            .is_err()
        };
        assert!(bad(
            vec![0.0, 90.0],
            vec![0.0, 1.0],
            Interpolation::CubicPeriodic
        ));
        assert!(!bad(vec![0.0, 90.0], vec![0.0, 1.0], Interpolation::Linear));
        assert!(bad(
            vec![0.0, 90.0, 90.0],
            vec![0.0, 1.0, 2.0],
            Interpolation::Linear
        ));
        assert!(bad(
            vec![0.0, 90.0, 400.0],
            vec![0.0, 1.0, 2.0],
            Interpolation::Linear
        ));
        assert!(bad(
            vec![0.0, 90.0, 360.0],
            vec![0.0, 1.0, 2.0],
            Interpolation::Linear
        ));
        assert!(bad(
            vec![0.0, 90.0, 180.0],
            vec![0.0, 1.0],
            Interpolation::Linear
        ));
        assert!(bad(
            vec![0.0, 90.0, 180.0],
            vec![0.0, f64::NAN, 1.0],
            Interpolation::Linear
        ));
    }

    /// Invariant: the harmonic law is 0 at its phase and −amplitude half a
    /// period later, and the check values are 13 angles from 0.
    #[test]
    fn the_harmonic_law_and_the_check_values() {
        let law = Law::new(
            &MotionLaw::Harmonic {
                amplitude: 0.02,
                phase: 30.0,
            },
            360.0,
        )
        .unwrap();
        assert_eq!(law.s(30.0), 0.0);
        assert!((law.s(210.0) + 0.02).abs() < 1e-17);
        let (theta, s) = law.check_values();
        assert_eq!(theta.len(), CHECK_ANGLES);
        assert_eq!(theta[0], 0.0);
        assert!((theta[1] - 360.0 / 13.0).abs() < 1e-13);
        assert_eq!(s[3], law.s(theta[3]));
        assert!((law.largest() - 0.02).abs() < 1e-12);
    }
}
