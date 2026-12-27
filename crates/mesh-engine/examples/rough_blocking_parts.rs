//! Writes the public test parts of the rough-blocking test kit
//! (tools/checks/rough_blocking.py) as bare STL files into a folder.
//!
//!     cargo run --release -p mesh-engine --example rough_blocking_parts -- DIR

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

fn main() {
    let dir = std::env::args().nth(1).unwrap_or_else(|| "parts".into());
    let parts: [(&str, ducts::Duct); 8] = [
        ("bent-pipe", ducts::bent_pipe()),
        ("stepped-chamber", ducts::stepped_chamber(false, 48)),
        ("bowl-sector", ducts::bowl_sector(0.0, 0.0)),
        ("vaned-passage", ducts::vaned_sector()),
        ("cambered-vane-passage", ducts::cambered_vaned_sector()),
        ("radial-wheel-passage", ducts::radial_vaned_sector()),
        ("swept-vane-passage", ducts::swept_vaned_sector(45.0)),
        ("swept-nose-passage", ducts::swept_nose_sector(65.0, 50.0)),
    ];
    if let Err(e) = std::fs::create_dir_all(&dir) {
        eprintln!("cannot make {dir}: {e}");
        std::process::exit(1);
    }
    for (name, duct) in parts {
        let path = format!("{dir}/{name}.stl");
        if let Err(e) = std::fs::write(&path, ducts::files(&duct).0) {
            eprintln!("cannot write {path}: {e}");
            std::process::exit(1);
        }
        println!("{path}");
    }
}
