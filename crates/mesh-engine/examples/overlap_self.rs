//! Scratch: the overlap of a mesh with itself, without identity cells.
//! Every row must add up to its cell.
use mesh_algorithms::overlap::{Options, TetSoup, overlap};
use mesh_io::motion::read_mesh;

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let data = std::fs::read(&args[0]).map_err(|e| e.to_string())?;
    let mut mesh = read_mesh(&data).map_err(|e| e.to_string())?.mesh;
    // VALVE_MOVE=metres: move the valve of the chamber by its RBF weights first
    if let Some(d) = std::env::var("VALVE_MOVE")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
    {
        use mesh_engine::motion::{Body, LawCheck, MotionLaw, MovedMesh, WeightMethod};
        let body = Body {
            name: "valve".into(),
            patches: vec!["valve_head".into()],
            sliding_patches: vec!["valve_stem".into()],
            axis: [1.0, 0.0, 0.0],
            motion: MotionLaw::Harmonic {
                amplitude: 1e-3,
                phase: 0.0,
            },
            check: LawCheck {
                theta: Vec::new(),
                s: Vec::new(),
            },
        };
        let present: Vec<String> = mesh.patches.iter().map(|p| p.name.clone()).collect();
        let fixed: Vec<String> = ["head", "valve_seat", "port_wall", "port_roof", "piston"]
            .iter()
            .map(|s| s.to_string())
            .filter(|s| present.contains(s))
            .collect();
        let mut moved = MovedMesh::new(
            mesh,
            &[body],
            &["liner".to_string()],
            &fixed,
            &WeightMethod::default(),
        )
        .map_err(|e| e.message)?;
        let q = moved.quality(&[d], &mesh_engine::motion::Limits::default());
        println!("moved by {d}: {:?}", q.problem);
        mesh = moved.mesh().clone();
    }
    let faces = mesh.cell_faces();
    let rings: Vec<&[usize]> = (0..mesh.face_count()).map(|f| mesh.face(f)).collect();
    let old_soup = TetSoup::new(&mesh.points, &rings, &faces)?;
    // NEW=path: the rows are the cells of that mesh, the columns those of the first
    let new_mesh = match std::env::var("NEW") {
        Ok(path) => {
            let data = std::fs::read(&path).map_err(|e| e.to_string())?;
            Some(read_mesh(&data).map_err(|e| e.to_string())?.mesh)
        }
        Err(_) => None,
    };
    let soup = match &new_mesh {
        Some(m) => {
            let faces = m.cell_faces();
            let rings: Vec<&[usize]> = (0..m.face_count()).map(|f| m.face(f)).collect();
            TetSoup::new(&m.points, &rings, &faces)?
        }
        None => old_soup.clone(),
    };
    let rows: Vec<usize> = match args.get(1) {
        Some(list) => list.split(',').filter_map(|s| s.parse().ok()).collect(),
        None => (0..soup.cell_count()).collect(),
    };
    let active = vec![true; mesh.cell_count()];
    let options = Options {
        drop: -1.0,
        ..Options::default()
    };
    let (pairs, stats) = overlap(&soup, &old_soup, &rows, &active, options);
    println!(
        "inconsistent {} reversed {} flat {}",
        stats.inconsistent, soup.reversed, soup.flat
    );
    let mut bad = 0;
    for (r, p) in rows.iter().zip(&pairs) {
        let v = soup.volume(*r);
        let sum: f64 = p.iter().map(|q| q.volume).sum();
        let negative: Vec<(usize, f64)> = p
            .iter()
            .filter(|q| q.volume < -1e-12 * v)
            .map(|q| (q.cell, q.volume / v))
            .collect();
        let me = p.iter().find(|q| q.cell == *r).map_or(0.0, |q| q.volume);
        if ((sum - v) / v).abs() > 1e-9 || ((me - v) / v).abs() > 1e-9 {
            bad += 1;
            if bad <= 100000 {
                let c = soup.centroid(*r);
                println!(
                    "cell {r} at ({:.2}, {:.2}, {:.2}) mm: row {:+.3e}, itself {:+.3e}, pairs {}, negative {:?}",
                    c.x * 1e3,
                    c.y * 1e3,
                    c.z * 1e3,
                    (sum - v) / v,
                    (me - v) / v,
                    p.len(),
                    &negative[..negative.len().min(4)]
                );
            }
        }
    }
    println!("{bad} of {} rows do not add up", rows.len());
    Ok(())
}
