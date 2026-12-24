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
