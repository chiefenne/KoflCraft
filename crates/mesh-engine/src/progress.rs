//! Progress lines of long steps, for a front end that shows them: `kofl`
//! on the command line prints them on standard error. A step that ends
//! within [`EVERY`] shows nothing, so short runs stay quiet. Nothing is
//! shown unless a front end sets a sink ([`set_sink`]); the MCP server and
//! the tests set none.

use std::sync::OnceLock;
use std::time::{Duration, Instant};

use mesh_algorithms::block::variational::SmootherStep;

type Sink = Box<dyn Fn(&str) + Send + Sync>;

static SINK: OnceLock<Sink> = OnceLock::new();

/// The time between two lines of one step, and before its first.
pub const EVERY: Duration = Duration::from_secs(30);

/// Send progress lines to `sink` for the rest of the process; the first
/// sink set stays.
pub fn set_sink(sink: impl Fn(&str) + Send + Sync + 'static) {
    let _ = SINK.set(Box::new(sink));
}

pub(crate) fn sink() -> Option<&'static (dyn Fn(&str) + Send + Sync)> {
    SINK.get().map(|s| s.as_ref())
}

/// The lines of one long step: one every `every`, the first after `every`.
pub(crate) struct Ticker<'a> {
    start: Instant,
    next: Duration,
    every: Duration,
    show: &'a (dyn Fn(&str) + Send + Sync),
}

impl<'a> Ticker<'a> {
    pub(crate) fn new(every: Duration, show: &'a (dyn Fn(&str) + Send + Sync)) -> Self {
        Self {
            start: Instant::now(),
            next: every,
            every,
            show,
        }
    }

    /// Show the line `line` makes from the time gone, if one is due.
    pub(crate) fn tick(&mut self, line: impl FnOnce(Duration) -> String) {
        let gone = self.start.elapsed();
        if gone >= self.next {
            (self.show)(&line(gone));
            self.next = gone + self.every;
        }
    }

    /// Whether a line was shown, and the time since the start.
    pub(crate) fn shown(&self) -> bool {
        self.next > self.every
    }

    pub(crate) fn gone(&self) -> Duration {
        self.start.elapsed()
    }
}

/// Minutes (or seconds under two minutes), as an engineer reads a clock.
pub(crate) fn clock(d: Duration) -> String {
    let s = d.as_secs_f64();
    if s < 120.0 {
        format!("{s:.0} s")
    } else {
        format!("{:.0} min", s / 60.0)
    }
}

/// The progress line of the variational smoother after `gone`, its steps
/// taking `per_step` each.
pub(crate) fn smoother_line(step: &SmootherStep, gone: Duration, per_step: Duration) -> String {
    let left = step.max_iterations.saturating_sub(step.iterations) as u32;
    let to_go = per_step.saturating_mul(left);
    format!(
        "progress: smoothing step {} of at most {} ({:.0} %), {} so far, at most {} to go, {}",
        step.iterations,
        step.max_iterations,
        100.0 * step.iterations as f64 / step.max_iterations.max(1) as f64,
        clock(gone),
        clock(to_go),
        if step.min_det > 0.0 {
            "no corner folded"
        } else {
            "corners still folded"
        }
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    // Keep (SW-18): short runs print nothing and long ones one line per
    // interval; a ticker that shows every step floods standard error with
    // thousands of lines, and no other test runs a step this long.
    #[test]
    fn a_ticker_is_quiet_until_its_first_interval_then_shows_one_line_per_interval() {
        let lines = Mutex::new(Vec::new());
        let show = |l: &str| lines.lock().unwrap().push(l.to_string());
        let mut t = Ticker::new(Duration::from_millis(40), &show);
        t.tick(|_| "early".into());
        assert!(!t.shown());
        std::thread::sleep(Duration::from_millis(50));
        t.tick(|_| "first".into());
        t.tick(|_| "too soon".into());
        std::thread::sleep(Duration::from_millis(50));
        t.tick(|g| format!("second after {} ms", g.as_millis() / 10 * 10));
        assert!(t.shown());
        let lines = lines.into_inner().unwrap();
        assert_eq!(lines.len(), 2, "{lines:?}");
        assert_eq!(lines[0], "first");
        assert!(lines[1].starts_with("second after"));
    }

    // Keep (SW-18): the line an engineer reads; a wrong time to go (from
    // the time so far instead of the step rate) or a missing fold state
    // fails here and nowhere else.
    #[test]
    fn the_smoother_line_says_how_far_how_long_and_whether_corners_are_folded() {
        let step = SmootherStep {
            iterations: 250,
            max_iterations: 1000,
            outer_steps: 2,
            min_det: 0.05,
        };
        assert_eq!(
            smoother_line(
                &step,
                Duration::from_secs(600),
                Duration::from_secs_f64(2.4)
            ),
            "progress: smoothing step 250 of at most 1000 (25 %), 10 min so far, at most 30 min to go, no corner folded"
        );
        let folded = SmootherStep {
            iterations: 3,
            min_det: -0.2,
            ..step
        };
        assert_eq!(
            smoother_line(&folded, Duration::from_secs(45), Duration::from_secs(15)),
            "progress: smoothing step 3 of at most 1000 (0 %), 45 s so far, at most 249 min to go, corners still folded"
        );
    }
}
