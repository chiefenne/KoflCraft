// the shared test fixtures name this crate by its name (test-fixtures/ducts.rs)
#[cfg(test)]
extern crate self as mesh_algorithms;

pub mod assembly_sweep;
pub mod assembly_wall;
pub mod block;
pub mod cap_mesh;
pub mod clipping;
pub mod delaunay;
pub mod duct;
pub mod exact_source;
pub mod fields;
pub mod hexcore;
pub mod hexcut;
pub mod mesh2d;
pub mod neighbours;
pub mod node_weights;
pub mod overlap;
pub mod planar;
pub mod predicates;
pub mod remesh;
pub mod revolved_surface;
pub mod scaffold;
pub mod shell_surface;
pub mod sizing;
pub mod tangle;
pub mod voronoi;

/// Progress lines on standard error when the environment variable
/// `KOFL_TRACE` is set (counts and lengths only, no coordinates).
pub fn trace_enabled() -> bool {
    std::env::var_os("KOFL_TRACE").is_some()
}

/// The memory the process holds now, for a trace line: ", 1.25 GB held",
/// or nothing where the system does not tell (it is read from
/// `/proc/self/status`, so on Linux only).
pub fn trace_memory() -> String {
    let held = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            let line = status.lines().find(|l| l.starts_with("VmRSS:"))?;
            line.split_whitespace().nth(1)?.parse::<f64>().ok()
        });
    match held {
        Some(kb) => format!(", {:.2} GB held", kb / 1_048_576.),
        None => String::new(),
    }
}

#[cfg(test)]
mod tests {
    /// Keep: a trace line of a stage ends with the memory the process
    /// holds, as ", 1.25 GB held", or with nothing where the system does
    /// not tell. The line is how a build that runs out of memory is
    /// found (the heat exchanger at default sizes, 2026-12-25); a wrong
    /// unit or a field read from the wrong line would mislead that search
    /// and no test of a mesh would notice.
    #[test]
    fn the_memory_of_a_trace_line_is_in_gigabytes_or_left_out() {
        // a block of 96 MB that is written to, so the process holds it
        let block = std::hint::black_box(vec![1u8; 96 << 20]);
        let text = super::trace_memory();
        if cfg!(target_os = "linux") {
            assert!(
                text.starts_with(", ") && text.ends_with(" GB held"),
                "{text}"
            );
        }
        if !text.is_empty() {
            let number = text.trim_start_matches(", ").trim_end_matches(" GB held");
            let held: f64 = number.parse().unwrap();
            assert!((0.08..64.0).contains(&held), "{text}");
        }
        assert_eq!(block.len(), 96 << 20);
    }
}
