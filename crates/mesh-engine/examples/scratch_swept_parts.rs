//! scratch (not committed): swept passages at the sweeps given
#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;
fn main() {
    let mut args = std::env::args().skip(1);
    let dir = args.next().unwrap();
    std::fs::create_dir_all(&dir).unwrap();
    for a in args {
        let s: f64 = a.parse().unwrap();
        let path = format!("{dir}/swept-{a}.stl");
        std::fs::write(&path, ducts::files(&ducts::swept_vaned_sector(s)).0).unwrap();
        println!("{path}");
    }
}
