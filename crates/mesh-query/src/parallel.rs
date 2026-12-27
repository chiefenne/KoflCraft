//! A little threading on the standard library, so that the crate needs no
//! other: a parallel map and a two-way join. Neither decides anything: the
//! results are the same for any number of threads.

use std::sync::atomic::{AtomicUsize, Ordering};

/// The number of threads to use: `asked`, or for 0 what the machine has.
pub(crate) fn threads(asked: usize) -> usize {
    if asked > 0 {
        asked
    } else {
        std::thread::available_parallelism().map_or(1, usize::from)
    }
}

/// `f(0), …, f(n − 1)` in order, computed `grain` at a time on `threads`
/// threads (0: all). Fewer than two grains run on the calling thread.
pub fn map<R: Send>(n: usize, grain: usize, asked: usize, f: impl Fn(usize) -> R + Sync) -> Vec<R> {
    let workers = threads(asked).min(n / grain.max(1));
    if workers < 2 {
        return (0..n).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let work = || {
        let mut parts = Vec::new();
        loop {
            let start = next.fetch_add(grain, Ordering::Relaxed);
            if start >= n {
                return parts;
            }
            let part: Vec<R> = (start..(start + grain).min(n)).map(&f).collect();
            parts.push((start, part));
        }
    };
    let mut parts: Vec<(usize, Vec<R>)> = std::thread::scope(|scope| {
        let others: Vec<_> = (1..workers).map(|_| scope.spawn(work)).collect();
        let mut all = work();
        for o in others {
            match o.join() {
                Ok(p) => all.extend(p),
                Err(e) => std::panic::resume_unwind(e),
            }
        }
        all
    });
    parts.sort_unstable_by_key(|p| p.0);
    let mut out = Vec::with_capacity(n);
    for (_, p) in parts {
        out.extend(p);
    }
    out
}

/// Both results, the second on a thread of its own when `threads` is more
/// than one.
pub(crate) fn join<A: Send, B: Send>(
    threads: usize,
    a: impl FnOnce() -> A,
    b: impl FnOnce() -> B + Send,
) -> (A, B) {
    if threads < 2 {
        return (a(), b());
    }
    std::thread::scope(|scope| {
        let other = scope.spawn(b);
        let first = a();
        match other.join() {
            Ok(second) => (first, second),
            Err(e) => std::panic::resume_unwind(e),
        }
    })
}
