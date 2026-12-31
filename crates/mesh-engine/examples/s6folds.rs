use mesh_algorithms::block::grid;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&a[1]).unwrap();
    let f: mesh_engine::block::TopologyFile = serde_json::from_str(&text).unwrap();
    let t = f.topology().unwrap();
    let g = match grid::build(&t) {
        Ok(g) => g,
        Err(e) => {
            println!("ERR {:?}", &e[..e.len().min(5)]);
            return;
        }
    };
    let nb = [
        [1, 3, 4],
        [2, 0, 5],
        [3, 1, 6],
        [0, 2, 7],
        [7, 5, 0],
        [4, 6, 1],
        [5, 7, 2],
        [6, 4, 3usize],
    ];
    let mut bad = vec![0usize; f.blocks.len()];
    let mut worst = vec![1f64; f.blocks.len()];
    let mut h = 0;
    let (mut total, mut blocks) = (0, 0);
    for b in 0..f.blocks.len() {
        let n: usize = f.blocks[b].cells.iter().product();
        for k in 0..n {
            let v = g.hexes[h + k];
            for c in 0..8 {
                let e = nb[c].map(|j| g.points[v[j]] - g.points[v[c]]);
                let q =
                    e[0].cross(e[1]).dot(e[2]) / (e[0].length() * e[1].length() * e[2].length());
                worst[b] = worst[b].min(q);
                if q <= 0.0 {
                    bad[b] += 1;
                }
            }
        }
        h += n;
        if bad[b] > 0 {
            total += bad[b];
            blocks += 1;
        }
    }
    println!(
        "nodes {} cells {} boundary {} folded corners {total} in {blocks} blocks",
        g.points.len(),
        g.hexes.len(),
        g.boundary.len()
    );
    let mut o: Vec<usize> = (0..bad.len()).filter(|b| bad[*b] > 0).collect();
    o.sort_by_key(|b| {
        std::cmp::Reverse(bad[*b] * 1000 / (8 * f.blocks[*b].cells.iter().product::<usize>()))
    });
    for b in o.iter().take(25) {
        println!(
            "block {b} {} cells {:?} folded {} of {} worst {:.3}",
            f.blocks[*b].domain,
            f.blocks[*b].cells,
            bad[*b],
            8 * f.blocks[*b].cells.iter().product::<usize>(),
            worst[*b]
        );
    }
    if let Some(want) = a.get(3) {
        for w in want.split(',') {
            let w: usize = w.parse().unwrap();
            let h: usize = (0..w)
                .map(|b| f.blocks[b].cells.iter().product::<usize>())
                .sum();
            let c = f.blocks[w].cells;
            let mut hist = [vec![0; c[0]], vec![0; c[1]], vec![0; c[2]]];
            for k in 0..c[0] * c[1] * c[2] {
                let v = g.hexes[h + k];
                let bad = (0..8)
                    .filter(|&c| {
                        let e = nb[c].map(|j| g.points[v[j]] - g.points[v[c]]);
                        e[0].cross(e[1]).dot(e[2]) <= 0.0
                    })
                    .count();
                hist[0][k % c[0]] += bad;
                hist[1][(k / c[0]) % c[1]] += bad;
                hist[2][k / c[0] / c[1]] += bad;
            }
            println!("block {w} {hist:?}");
        }
    }
    if let Some(p) = a.get(2) {
        std::fs::write(
            p,
            o.iter()
                .map(|b| format!("{b} {} {}\n", bad[*b], worst[*b]))
                .collect::<String>(),
        )
        .unwrap();
    }
}
