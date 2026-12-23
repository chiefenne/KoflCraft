//! STEP files as they come: what a file says besides its faces, and files
//! that are damaged.

use std::fmt::Write as _;
use std::time::{Duration, Instant};

use mesh_step::cad::CadSurface;
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::read_step;
use mesh_step::tessellate::tessellate;

macro_rules! shape {
    ($name:literal) => {
        include_str!(concat!(
            "../../../test-fixtures/step-shapes/",
            $name,
            ".step"
        ))
    };
}

const SPHERE: &str = shape!("sphere");

/// `text` with more entities at the end of its data.
fn with(text: &str, entities: &str) -> String {
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{entities}\n{}", &text[..at], &text[at..])
}

/// The entities that give `item` the colour `rgb`, numbered from `n`.
fn painted(n: usize, kind: &str, item: &str, rgb: &str) -> String {
    let [a, b, c, d, e, f, g] = [1, 2, 3, 4, 5, 6, 7].map(|k| n + k);
    format!(
        "#{n} = {kind}('',(#{a}),{item});
#{a} = PRESENTATION_STYLE_ASSIGNMENT((#{b}));
#{b} = SURFACE_STYLE_USAGE(.BOTH.,#{c});
#{c} = SURFACE_SIDE_STYLE('',(#{d}));
#{d} = SURFACE_STYLE_FILL_AREA(#{e});
#{e} = FILL_AREA_STYLE('',(#{f}));
#{f} = FILL_AREA_STYLE_COLOUR('',#{g});
#{g} = COLOUR_RGB('',{rgb});
"
    )
}

/// Keep rule (FS-02, FS-16). Invariant: a body keeps the colour, the
/// material and the hidden flag its file gives it, a face its own colour,
/// and a solid lists its cavities as shells of their own. Breaks when a
/// style is looked up by the wrong entity, or a material property by its
/// kind instead of its name. No fixture written by a CAD program here has
/// any of these.
#[test]
fn colours_materials_hidden_bodies_and_cavities_are_read() {
    let plain = &read_step(SPHERE.as_bytes()).unwrap().bodies[0];
    assert_eq!(
        (plain.color, plain.material.as_deref(), plain.hidden),
        (None, None, false)
    );
    let mut more = painted(40, "STYLED_ITEM", "#15", "0.75,0.5,0.25");
    more += &painted(50, "OVER_RIDING_STYLED_ITEM", "#17,#40", "0.,1.,0.");
    more += "#60 = MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#40,#50),#27);
#61 = PROPERTY_DEFINITION('material property','',#5);
#62 = PROPERTY_DEFINITION_REPRESENTATION(#61,#63);
#63 = REPRESENTATION('material name',(#64),#27);
#64 = DESCRIPTIVE_REPRESENTATION_ITEM('1.4301','stainless steel');
#65 = INVISIBILITY((#40));";
    let b = read_step(with(SPHERE, &more).as_bytes()).unwrap();
    let body = &b.bodies[0];
    assert_eq!(body.color, Some([0.75, 0.5, 0.25]));
    assert_eq!(b.faces[0].color, Some([0.0, 1.0, 0.0]));
    assert_eq!(body.material.as_deref(), Some("1.4301"));
    assert!(body.hidden);
    let bubble = read_step(shape!("box_with_bubble").as_bytes()).unwrap();
    let shells: Vec<usize> = bubble.bodies[0].shells.iter().map(Vec::len).collect();
    assert_eq!(shells, [6, 1]);
}

/// Keep rule (FS-02). Invariant: a file that places its parts by mapped
/// items gives one body for every placement, where it puts it, and none for
/// the part itself. Breaks when the mapped items are not followed (one
/// sphere at the origin), when the part is added as well, or when origin
/// and target are taken for each other. The fixtures place their parts by
/// the product structure.
#[test]
fn parts_placed_by_mapped_items_are_read_where_they_are() {
    let assembly = SPHERE.replace(
        "#10 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#27);",
        "#10 = SHAPE_REPRESENTATION('',(#11,#70,#71),#27);
#72 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#27);
#73 = REPRESENTATION_MAP(#11,#72);
#70 = MAPPED_ITEM('left',#73,#74);
#71 = MAPPED_ITEM('right',#73,#75);
#74 = AXIS2_PLACEMENT_3D('',#76,#13,#14);
#75 = AXIS2_PLACEMENT_3D('',#77,#14,#13);
#76 = CARTESIAN_POINT('',(-20.,0.,0.));
#77 = CARTESIAN_POINT('',(20.,5.,0.));",
    );
    let b = read_step(assembly.as_bytes()).unwrap();
    let mut centres: Vec<[f64; 3]> = b
        .faces
        .iter()
        .map(|f| match f.surface {
            CadSurface::Sphere { frame, .. } => {
                let o = frame.origin;
                [o.x, o.y, o.z].map(|x| (x * 1e6).round() / 1e6)
            }
            _ => panic!("{}", f.surface.kind()),
        })
        .collect();
    centres.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert_eq!(centres, [[-0.02, 0.0, 0.0], [0.02, 0.005, 0.0]]);
}

/// Keep rule (FS-03, STP-08). Invariant: an assembly that uses every part
/// twice on each of 40 levels (2^40 spheres in 200 lines) is read up to a
/// limit, in seconds, and says that parts were left out. Breaks when the
/// limit counts levels only. No real file comes near it.
#[test]
fn an_assembly_that_doubles_on_every_level_ends() {
    let mut more = String::new();
    for k in 0..40 {
        let (n, child) = (100 + 10 * k, if k == 0 { 5 } else { 90 + 10 * k });
        write!(
            more,
            "#{n} = PRODUCT_DEFINITION('design','',#{},#9);
#{} = PRODUCT_DEFINITION_FORMATION('','',#{});
#{} = PRODUCT('level {k}','','',(#8));
#{} = NEXT_ASSEMBLY_USAGE_OCCURRENCE('a','','',#{n},#{child},$);
#{} = NEXT_ASSEMBLY_USAGE_OCCURRENCE('b','','',#{n},#{child},$);
",
            n + 1,
            n + 1,
            n + 2,
            n + 2,
            n + 3,
            n + 4,
        )
        .unwrap();
    }
    let start = Instant::now();
    let b = read_step(with(SPHERE, &more).as_bytes()).unwrap();
    assert!(b.skipped.iter().any(|s| s.contains("left out")));
    assert!(b.bodies.len() > 1000, "{}", b.bodies.len());
    assert!(start.elapsed() < Duration::from_secs(30));
}

/// Keep rule (FS-03, STP-08). Invariant: a file that was cut off anywhere
/// is refused with a message that says so. Breaks when the parser's
/// tolerance is trusted: it reads the entities it finds, and the model
/// lacks faces without a word.
#[test]
fn a_file_cut_off_anywhere_is_refused() {
    let text = shape!("corner_fillet");
    let end = text.rfind("END-ISO-10303-21").unwrap() + "END-ISO-10303-21".len();
    for at in (0..end).step_by(61) {
        let e = read_step(&text.as_bytes()[..at]).unwrap_err();
        let said = if at < 12 {
            "not a STEP file"
        } else {
            "cut off"
        };
        assert!(e.contains(said), "{at}: {e}");
    }
    // what may stand round a file
    let marked = format!("\u{feff}\r\n{text}\r\n");
    let (a, b) = (read_step(marked.as_bytes()), read_step(text.as_bytes()));
    assert_eq!(a.unwrap(), b.unwrap());
}

/// A small generator, the same numbers in every run (Marsaglia's xorshift).
struct Dice(u64);

impl Dice {
    fn roll(&mut self, below: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % below as u64) as usize
    }
}

/// `text` with one entity of it damaged.
fn damaged(text: &str, d: &mut Dice) -> String {
    let data = text.find("DATA;").unwrap() + 5;
    let mut lines: Vec<String> = text[data..].split(";\n").map(String::from).collect();
    let k = d.roll(lines.len().saturating_sub(3).max(1));
    let line = lines[k].clone();
    // the numbers of a line, as (start, end)
    let numbers: Vec<(usize, usize)> = {
        let bytes = line.as_bytes();
        let part = |c: u8| c.is_ascii_digit() || matches!(c, b'.' | b'-' | b'E' | b'+');
        let mut out = Vec::new();
        let mut i = 0;
        while i < bytes.len() {
            if part(bytes[i]) {
                let start = i;
                while i < bytes.len() && part(bytes[i]) {
                    i += 1;
                }
                out.push((start, i));
            } else {
                i += 1;
            }
        }
        out
    };
    let hit = |d: &mut Dice, with: String| {
        let mut out = line.clone();
        if !numbers.is_empty() {
            let (a, b) = numbers[d.roll(numbers.len())];
            out.replace_range(a..b, &with);
        }
        out
    };
    lines[k] = match d.roll(8) {
        // the entity is missing
        0 => String::new(),
        // a reference or a number is another one
        1 => {
            let other = d.roll(lines.len() + 5).to_string();
            hit(d, other)
        }
        2 => hit(d, "0.".into()),
        3 => hit(d, "1.E+300".into()),
        4 => hit(d, "-3.7".into()),
        5 => hit(d, "$".into()),
        // cut short
        6 => line[..line.len() / 2].to_string(),
        // a flag turned
        _ => line.replace(".T.", ".F."),
    };
    format!("{}{}", &text[..data], lines.join(";\n"))
}

/// Keep rule (FS-03, STP-08). Invariant: a file with one entity missing,
/// cut short or with another number in it is read or refused with a
/// message, and what is read is tessellated or refused face by face; never
/// a panic, never a minute of work. Breaks with any index, division or loop
/// that trusts the file. The other tests read sound files.
/// `STEP_DAMAGES=20000` tries more of them.
#[test]
fn damaged_files_are_read_or_refused_and_never_stop_the_program() {
    let count = std::env::var("STEP_DAMAGES")
        .ok()
        .and_then(|n| n.parse().ok())
        .unwrap_or(1000);
    let texts = [
        SPHERE,
        shape!("capsule"),
        shape!("cone_tip"),
        shape!("torus_holes"),
        shape!("box_with_bubble"),
        shape!("corner_fillet"),
        shape!("spindle"),
        shape!("sphere_dent"),
    ];
    std::thread::scope(|s| {
        for (part, texts) in texts.chunks(2).enumerate() {
            s.spawn(move || {
                let mut d = Dice(0x9e37_79b9_7f4a_7c15 ^ part as u64);
                for k in 0..count / 4 {
                    let seed = d.0;
                    let text = damaged(texts[k % 2], &mut d);
                    let start = Instant::now();
                    match read_step(text.as_bytes()) {
                        Err(e) => assert!(!e.is_empty()),
                        Ok(b) => {
                            let o = Resolution::from(Preset::Coarse).options(model_size(&b));
                            if let Ok(o) = o {
                                let t = tessellate(&b, &[], &o);
                                assert!(t.points.iter().all(|p| p.length().is_finite()));
                            }
                        }
                    }
                    let took = start.elapsed();
                    assert!(took < Duration::from_secs(20), "seed {seed:#x}: {took:?}");
                }
            });
        }
    });
}
