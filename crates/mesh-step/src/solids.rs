//! Solids built in code: models whose faces, contacts and volumes are
//! known exactly, for tests and examples of what works on a
//! [`StepBrep`] (the join of bodies in [`crate::assembly`], the wall
//! remesh of an assembly).

use std::collections::HashMap;

use crate::Vec3;
use crate::cad::{CadSurface, Frame, NurbsCurve};
use crate::step::{StepBody, StepBrep, StepEdge, StepFace};

fn line(a: Vec3, b: Vec3) -> Option<NurbsCurve> {
    NurbsCurve::new(1, vec![a, b], vec![1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0])
}

/// Add the block from `min` to `max` as a solid of its own: six plane
/// faces, twelve straight edges. Every plane has its normal along +x, +y
/// or +z, so the three low faces are of the other sense, as in CAD files.
/// Gives the number of the new body; `None`, with nothing added, when
/// `min` is not below `max` along every axis.
pub fn block(brep: &mut StepBrep, name: &str, min: [f64; 3], max: [f64; 3]) -> Option<usize> {
    if (0..3).any(|k| !(max[k] - min[k] > 0.0 && (max[k] - min[k]).is_finite())) {
        return None;
    }
    let body = brep.bodies.len();
    let corner = |i: usize| {
        let c = |k: usize| if i >> k & 1 == 0 { min[k] } else { max[k] };
        Vec3::new(c(0), c(1), c(2))
    };
    let mut edge: HashMap<(usize, usize), usize> = HashMap::new();
    for a in 0..8usize {
        for bit in [1usize, 2, 4] {
            if a & bit == 0 {
                edge.insert((a, a | bit), brep.edges.len());
                brep.edges.push(StepEdge {
                    curve: line(corner(a), corner(a | bit))?,
                    ends: [corner(a), corner(a | bit)],
                    faces: Vec::new(),
                });
            }
        }
    }
    let unit = |k: usize| Vec3::new(f64::from(k == 0), f64::from(k == 1), f64::from(k == 2));
    let mut faces = Vec::new();
    for k in 0..3usize {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        for high in [false, true] {
            let at = |x: usize, y: usize| (usize::from(high) << k) | (x << i) | (y << j);
            // counter-clockwise seen from +k; the low face is seen from −k
            let mut ring = [at(0, 0), at(1, 0), at(1, 1), at(0, 1)];
            if !high {
                ring.reverse();
            }
            let runs: Vec<(usize, bool)> = (0..4)
                .map(|n| {
                    let (c, d) = (ring[n], ring[(n + 1) % 4]);
                    (edge[&(c.min(d), c.max(d))], c < d)
                })
                .collect();
            let number = brep.faces.len();
            for &(e, _) in &runs {
                brep.edges[e].faces.push(number);
            }
            faces.push(number);
            brep.faces.push(StepFace {
                name: String::new(),
                body,
                surface: CadSurface::Plane {
                    frame: Frame::from_axes(corner(ring[0]), unit(k), unit(i))?,
                },
                same_sense: high,
                edges: runs.iter().map(|r| r.0).collect(),
                loops: vec![runs],
                color: None,
            });
        }
    }
    brep.bodies.push(StepBody {
        name: name.into(),
        part: name.into(),
        solid: true,
        faces: faces.clone(),
        shells: vec![faces],
        color: None,
        material: None,
        hidden: false,
    });
    Some(body)
}

/// A box or a flat sheet of [`step_file`]: its name, low corner and high
/// corner. A sheet has the same low and high value along one axis.
pub type Slab<'a> = (&'a str, [f64; 3], [f64; 3]);

/// The text of a STEP file (ISO 10303-21, lengths in metres) with a solid
/// for every box of `blocks` and a surface body (one flat face) for every
/// rectangle of `sheets`: small assemblies for tests and first trials, as a
/// CAD system would export them (bodies that touch share no entity).
pub fn step_file(blocks: &[Slab<'_>], sheets: &[Slab<'_>]) -> String {
    let mut lines: Vec<String> = Vec::new();
    let mut add = |text: String| -> usize {
        lines.push(text);
        lines.len()
    };
    let number = |v: f64| {
        let s = format!("{v:?}");
        if s.contains('.') || s.contains('e') {
            s.replace('e', "E")
        } else {
            format!("{s}.")
        }
    };
    let triple = |v: [f64; 3]| format!("({},{},{})", number(v[0]), number(v[1]), number(v[2]));
    let context = {
        let length = add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) )".into());
        let angle = add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )".into());
        let solid = add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )".into());
        let exact = add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{length},'distance_accuracy_value','confusion accuracy')"
        ));
        add(format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{exact})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid})) REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY') )"
        ))
    };
    // a flat face through `corners` (counter-clockwise seen against
    // `normal`), with the edges of `edge` reused between faces
    let face = |add: &mut dyn FnMut(String) -> usize,
                edge: &mut HashMap<(usize, usize), usize>,
                vertex: &[(usize, usize, Vec3)],
                corners: [usize; 4],
                normal: [f64; 3]| {
        let mut oriented = Vec::new();
        for (k, &a) in corners.iter().enumerate() {
            let b = corners[(k + 1) % 4];
            let (lo, hi) = (a.min(b), a.max(b));
            let curve = *edge.entry((lo, hi)).or_insert_with(|| {
                let d = vertex[hi].2 - vertex[lo].2;
                let len = d.length();
                let dir = add(format!(
                    "DIRECTION('',{})",
                    triple([d.x / len, d.y / len, d.z / len])
                ));
                let vector = add(format!("VECTOR('',#{dir},{})", number(len)));
                let line = add(format!("LINE('',#{},#{vector})", vertex[lo].0));
                add(format!(
                    "EDGE_CURVE('',#{},#{},#{line},.T.)",
                    vertex[lo].1, vertex[hi].1
                ))
            });
            oriented.push(add(format!(
                "ORIENTED_EDGE('',*,*,#{curve},.{}.)",
                if a < b { 'T' } else { 'F' }
            )));
        }
        let list: Vec<String> = oriented.iter().map(|e| format!("#{e}")).collect();
        let ring = add(format!("EDGE_LOOP('',({}))", list.join(",")));
        let bound = add(format!("FACE_OUTER_BOUND('',#{ring},.T.)"));
        let axis = add(format!("DIRECTION('',{})", triple(normal)));
        let along = vertex[corners[1]].2 - vertex[corners[0]].2;
        let len = along.length();
        let reference = add(format!(
            "DIRECTION('',{})",
            triple([along.x / len, along.y / len, along.z / len])
        ));
        let place = add(format!(
            "AXIS2_PLACEMENT_3D('',#{},#{axis},#{reference})",
            vertex[corners[0]].0
        ));
        let plane = add(format!("PLANE('',#{place})"));
        add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
    };
    let points = |add: &mut dyn FnMut(String) -> usize, at: &[Vec3]| -> Vec<(usize, usize, Vec3)> {
        at.iter()
            .map(|&p| {
                let point = add(format!("CARTESIAN_POINT('',{})", triple([p.x, p.y, p.z])));
                let vertex = add(format!("VERTEX_POINT('',#{point})"));
                (point, vertex, p)
            })
            .collect()
    };
    let mut items: Vec<usize> = Vec::new();
    for (name, min, max) in blocks {
        let at: Vec<Vec3> = (0..8usize)
            .map(|i| {
                let c = |k: usize| if i >> k & 1 == 0 { min[k] } else { max[k] };
                Vec3::new(c(0), c(1), c(2))
            })
            .collect();
        let vertex = points(&mut add, &at);
        let mut edge = HashMap::new();
        let faces: Vec<String> = [
            ([0, 4, 6, 2], [-1.0, 0.0, 0.0]),
            ([1, 3, 7, 5], [1.0, 0.0, 0.0]),
            ([0, 1, 5, 4], [0.0, -1.0, 0.0]),
            ([2, 6, 7, 3], [0.0, 1.0, 0.0]),
            ([0, 2, 3, 1], [0.0, 0.0, -1.0]),
            ([4, 5, 7, 6], [0.0, 0.0, 1.0]),
        ]
        .into_iter()
        .map(|(corners, normal)| {
            format!("#{}", face(&mut add, &mut edge, &vertex, corners, normal))
        })
        .collect();
        let shell = add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        items.push(add(format!("MANIFOLD_SOLID_BREP('{name}',#{shell})")));
    }
    let mut surface_items: Vec<usize> = Vec::new();
    for (name, min, max) in sheets {
        let flat = (0..3).find(|&k| min[k] == max[k]).unwrap_or(2);
        let (u, v) = ((flat + 1) % 3, (flat + 2) % 3);
        let at: Vec<Vec3> = [(0, 0), (1, 0), (1, 1), (0, 1)]
            .into_iter()
            .map(|(i, j)| {
                let mut c = *min;
                c[u] = if i == 0 { min[u] } else { max[u] };
                c[v] = if j == 0 { min[v] } else { max[v] };
                Vec3::new(c[0], c[1], c[2])
            })
            .collect();
        let vertex = points(&mut add, &at);
        let mut edge = HashMap::new();
        let mut normal = [0.0; 3];
        normal[flat] = 1.0;
        let f = face(&mut add, &mut edge, &vertex, [0, 1, 2, 3], normal);
        let shell = add(format!("OPEN_SHELL('',(#{f}))"));
        surface_items.push(add(format!(
            "SHELL_BASED_SURFACE_MODEL('{name}',(#{shell}))"
        )));
    }
    let list = |ids: &[usize]| {
        ids.iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    if !items.is_empty() {
        add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{context})",
            list(&items)
        ));
    }
    if !surface_items.is_empty() {
        add(format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',({}),#{context})",
            list(&surface_items)
        ));
    }
    let mut out = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('blocks'),'2;1');\nFILE_NAME('blocks','2026-12-23T00:00:00',(''),(''),'KoflCraft','KoflCraft','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    for (i, line) in lines.iter().enumerate() {
        out.push_str(&format!("#{} = {line};\n", i + 1));
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}
