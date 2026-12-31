fn main() {
    let a: Vec<String> = std::env::args().collect();
    let f: mesh_engine::block::TopologyFile =
        serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let g = mesh_algorithms::block::grid::build(&f.topology().unwrap()).unwrap();
    let w: usize = a[2].parse().unwrap();
    let c = f.blocks[w].cells;
    let at = |i: usize, j: usize, k: usize| {
        let p = g.points[g.block_corner(w, i, j, k)] * 1000.0;
        format!("({:.1} {:.1} {:.1})", p.x, p.y, p.z)
    };
    for k in [0, c[2] / 4, c[2] / 2, 3 * c[2] / 4, c[2]] {
        for i in [0, c[0] / 2, c[0]] {
            println!(
                "k {k} i {i}: {}",
                (0..=c[1])
                    .step_by((c[1] / 7).max(1))
                    .map(|j| at(i, j, k))
                    .collect::<Vec<_>>()
                    .join(" ")
            );
        }
    }
}
