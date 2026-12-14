//! Writes the made-up broken shapes of `mesh_features::fixtures` as ASCII
//! STL files: `cargo run --example heal_fixtures -- <folder>`.

fn main() -> std::io::Result<()> {
    let folder = std::env::args().nth(1).unwrap_or_else(|| ".".into());
    std::fs::create_dir_all(&folder)?;
    for (name, (points, triangles)) in mesh_features::fixtures::all() {
        let s = mesh_features::fixtures::ascii_stl(name, &points, &triangles);
        std::fs::write(format!("{folder}/{name}.stl"), s)?;
    }
    Ok(())
}
