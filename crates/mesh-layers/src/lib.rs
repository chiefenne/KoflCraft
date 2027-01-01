//! Rules of wall layers that do not depend on how a mesher builds them:
//! the heights of a stack, and how they give way where the whole stack
//! does not fit.
//!
//! The crate is shared by KoflCraft (the mesher, which grows its layers
//! from the wall outwards) and FoehnCraft (the solver, whose immersed
//! bodies get layers from a cut of the background mesh back to the wall),
//! so that a stack of the same settings has the same heights in both. It
//! depends on nothing but the standard library.
//!
//! - [`Stack`]: the heights of the layers, and the distance of every layer
//!   edge from the wall in a stack that keeps only a share of its height.

/// The layers of a wall, from the wall outwards.
///
/// Where a stack does not fit (a narrow gap, an inner corner) it keeps a
/// share s of its height, 0 < s <= 1. [`Stack::distance`] says where each
/// layer edge lies then:
///
/// - **Even squeeze** (`keep_first` 0): every layer gets the share s of its
///   height. The first cell at the wall gets thinner with the stack.
/// - **First layers kept** (`keep_first` m): the first m layers keep their
///   height and the layers outside them take the loss. Their heights move
///   from the asked ones towards the height of layer m, all by the same
///   part, until the stack fits; a stack of equal outer layers is the
///   least. Only a stack lower than that is squeezed evenly, from the
///   equal one. The distances change continuously with s, and at s = 1
///   they are the asked ones.
///
/// The even squeeze is the height scaling of Garimella & Shephard (2000).
/// The rule with kept layers is written here from first principles: the
/// simplest move of the outer heights that is linear, continuous and ends
/// at equal heights.
#[derive(Clone, Debug, PartialEq)]
pub struct Stack {
    /// Distance of each layer edge from the wall, `count + 1` numbers
    /// from 0.
    edges: Vec<f64>,
    /// The same with the layers beyond `keep` as high as layer `keep`.
    equal: Vec<f64>,
    keep: usize,
}

impl Stack {
    /// A stack of the layer heights `steps`, from the wall outwards, whose
    /// first `keep_first` layers keep their height in a squeeze.
    pub fn new(steps: &[f64], keep_first: usize) -> Self {
        let mut edges = Vec::with_capacity(steps.len() + 1);
        let mut sum = 0.0;
        edges.push(0.0);
        for &h in steps {
            sum += h;
            edges.push(sum);
        }
        let keep = keep_first.min(steps.len());
        let mut equal = edges.clone();
        if keep > 0 {
            let h = steps[keep - 1];
            let kept = edges[keep];
            for (outside, e) in equal.iter_mut().skip(keep + 1).enumerate() {
                *e = kept + (outside + 1) as f64 * h;
            }
        }
        // layers that do not grow beyond the kept ones: nothing to relax
        let keep = if keep > 0 && equal[steps.len()] < edges[steps.len()] {
            keep
        } else {
            0
        };
        Self { edges, equal, keep }
    }

    /// A stack of `count` layers from a first height and a growth ratio.
    pub fn geometric(first: f64, growth: f64, count: usize, keep_first: usize) -> Self {
        let steps: Vec<f64> = (0..count).map(|i| first * growth.powi(i as i32)).collect();
        Self::new(&steps, keep_first)
    }

    /// Number of layers.
    pub fn count(&self) -> usize {
        self.edges.len() - 1
    }

    /// Height of the whole stack as asked.
    pub fn total(&self) -> f64 {
        self.edges[self.count()]
    }

    /// The number of first layers that keep their height (0: none, also
    /// where the layers outside them are no higher than they are).
    pub fn kept(&self) -> usize {
        self.keep
    }

    /// Distance from the wall of the outer edge of layer `level` (0: the
    /// wall, `count`: the top) in a stack that keeps the share `share` of
    /// its height. The top lies at `share` times the total.
    pub fn distance(&self, level: usize, share: f64) -> f64 {
        let n = self.count();
        if self.keep == 0 || share >= 1.0 {
            return self.edges[level] * share;
        }
        let target = share * self.edges[n];
        let least = self.equal[n];
        if target >= least {
            // between the asked stack (t = 0) and the equal one (t = 1)
            let t = (self.edges[n] - target) / (self.edges[n] - least);
            self.edges[level] + t * (self.equal[level] - self.edges[level])
        } else {
            self.equal[level] * (target / least)
        }
    }

    /// Height of layer `layer` (1: at the wall) at the share `share`.
    pub fn height(&self, layer: usize, share: f64) -> f64 {
        self.distance(layer, share) - self.distance(layer - 1, share)
    }

    /// The least share at which the first kept layers still have their
    /// whole height (1 for an even squeeze: they never do below 1).
    pub fn least_kept_share(&self) -> f64 {
        if self.keep == 0 {
            1.0
        } else {
            self.equal[self.count()] / self.total()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0)
    }

    // Even squeeze. Invariant: every edge at its share, the rule both
    // programs had before.
    #[test]
    fn without_kept_layers_every_layer_takes_its_share() {
        let s = Stack::geometric(0.01, 1.3, 6, 0);
        for k in 0..=6 {
            assert!(close(s.distance(k, 0.4), 0.4 * s.distance(k, 1.0)));
        }
        assert_eq!(s.least_kept_share(), 1.0);
    }

    // The brief's fixture: 0.04, 0.06, 0.09 kept, 0.13 and 0.16 outside,
    // total 0.48. Invariant: the kept edges stay, the top is at the share.
    #[test]
    fn kept_layers_stay_and_the_top_is_at_the_share() {
        let s = Stack::new(&[0.04, 0.06, 0.09, 0.13, 0.16], 3);
        assert!(close(s.total(), 0.48));
        let share = 0.40 / 0.48;
        for (k, d) in [(1, 0.04), (2, 0.10), (3, 0.19)] {
            assert!(close(s.distance(k, share), d));
        }
        assert!(close(s.distance(5, share), 0.40));
        // outer heights move towards 0.09 by the same part: 0.13 - 4t/100
        // and 0.16 - 7t/100 with 11t/100 = 0.08
        let t = 0.08 / 0.11;
        assert!(close(s.height(4, share), 0.13 - 0.04 * t));
        assert!(close(s.height(5, share), 0.16 - 0.07 * t));
    }

    // Invariant: at the least share the outer layers are as high as the
    // last kept one; below it every layer shrinks by one factor.
    #[test]
    fn below_equal_heights_all_layers_shrink_together() {
        let s = Stack::new(&[0.04, 0.06, 0.09, 0.13, 0.16], 3);
        let least = s.least_kept_share();
        assert!(close(least, 0.37 / 0.48));
        assert!(close(s.height(4, least), 0.09));
        assert!(close(s.height(5, least), 0.09));
        let share = 0.5 * least;
        assert!(close(s.height(1, share), 0.02));
        assert!(close(s.height(5, share), 0.045));
        assert!(close(s.distance(5, share), share * 0.48));
    }

    // Invariant: the distances are continuous and never decrease with the
    // share, and the layers keep their order and a positive height.
    #[test]
    fn distances_are_monotone_in_share_and_level() {
        for keep in 0..=6 {
            let s = Stack::geometric(0.01, 1.3, 6, keep);
            let mut before: Vec<f64> = vec![0.0; 7];
            for i in 1..=1000 {
                let share = i as f64 / 1000.0;
                let mut below = -1.0;
                for (k, last) in before.iter_mut().enumerate() {
                    let d = s.distance(k, share);
                    assert!(d >= *last - 1e-15, "keep {keep} share {share} level {k}");
                    assert!(d - *last < 0.002 * s.total(), "a jump at share {share}");
                    assert!(d > below, "keep {keep} share {share} level {k}");
                    below = d;
                    *last = d;
                }
            }
            for (k, last) in before.iter().enumerate() {
                assert!(close(s.distance(k, 1.0), *last));
            }
        }
    }

    // Invariant: layers that do not grow have nothing to relax, so the
    // squeeze is the even one, and so it is when every layer is kept.
    #[test]
    fn equal_layers_and_all_kept_fall_back_to_the_even_squeeze() {
        assert_eq!(Stack::geometric(0.01, 1.0, 5, 2).kept(), 0);
        assert_eq!(Stack::geometric(0.01, 1.3, 5, 5).kept(), 0);
        assert_eq!(Stack::geometric(0.01, 1.3, 5, 9).kept(), 0);
        assert_eq!(Stack::geometric(0.01, 1.3, 5, 2).kept(), 2);
    }
}
