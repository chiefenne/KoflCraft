//! A light picture of a closed surface (SVG with an embedded palette PNG):
//! one view from above-front-right and three axis views, each triangle in
//! the colour of its group with a little shading, group borders outlined,
//! labels drawn as text, polylines drawn over the views (solid in view,
//! dashed where the surface hides them). Used for the plan of
//! `kofl mesh --mesher auto` (which region gets hexahedra, which
//! polyhedra) and for the proposed blocks of `--mesher block --plan` (the
//! block edges on the part), so an engineer sees it
//! in any browser in a moment; a picture of every triangle as an SVG
//! polygon was 7.9 MB on the Manifold and too slow to open.
//!
//! The PNG is written here (zlib with one fixed-Huffman deflate block,
//! runs as distance-1 matches, RFC 1950/1951, PNG specification), since a
//! picture of a few flat colours needs nothing more.

use std::fmt::Write as _;

use mesh_core::geometry::Vec3;

/// What a picture shows.
pub struct Scene<'a> {
    pub points: &'a [Vec3],
    pub triangles: &'a [[usize; 3]],
    /// The group (index into `colours`) of each triangle.
    pub group: &'a [usize],
    /// RGB of each group.
    pub colours: &'a [[u8; 3]],
    /// Text at a point (a region's number at its centre).
    pub labels: &'a [(String, Vec3)],
    pub title: &'a str,
    /// Lines under the views: a colour box (or none) and its text.
    pub legend: &'a [(Option<[u8; 3]>, String)],
    /// Polylines drawn over every view (the edges of a block topology).
    pub lines: &'a [Line],
}

/// A polyline over the views: drawn solid where it is in view, dashed and
/// faint where the surface hides it.
#[derive(Clone, Debug, PartialEq)]
pub struct Line {
    pub points: Vec<Vec3>,
    pub colour: [u8; 3],
    /// Stroke width in pixels.
    pub width: f64,
}

const SHADES: usize = 8;
const PANEL_W: usize = 440;
const PANEL_H: usize = 330;
const MARGIN: f64 = 14.0;
const OUTLINE: u8 = 1;

/// A view: screen right and up, and the direction towards the viewer.
struct View {
    name: &'static str,
    right: Vec3,
    up: Vec3,
    toward: Vec3,
}

fn unit(v: Vec3) -> Vec3 {
    v / v.length()
}

fn views() -> [View; 4] {
    let toward = unit(Vec3::new(1.0, -1.0, 0.8));
    let right = unit(Vec3::new(0.0, 0.0, 1.0).cross(toward));
    let up = toward.cross(right);
    let axis = |name, right: Vec3, up: Vec3| View {
        name,
        right,
        up,
        toward: right.cross(up),
    };
    [
        View {
            name: "view from front right above",
            right,
            up,
            toward,
        },
        axis(
            "from above (z)",
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ),
        axis(
            "from the front (y)",
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ),
        axis(
            "from the side (x)",
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ),
    ]
}

/// One rendered panel: palette indices and the screen map of a point.
struct Panel {
    pixels: Vec<u8>,
    /// The depth of the surface at each pixel, towards the viewer.
    depth: Vec<f64>,
    /// A depth the surface may lie in front of a line that is on it: the
    /// facets are flat and a block edge follows the curved wall.
    slack: f64,
    scale: f64,
    offset: (f64, f64),
    lo: (f64, f64),
}

impl Panel {
    fn screen(&self, v: &View, p: Vec3) -> (f64, f64) {
        (
            self.offset.0 + (p.dot(v.right) - self.lo.0) * self.scale,
            self.offset.1 - (p.dot(v.up) - self.lo.1) * self.scale,
        )
    }
}

fn render(scene: &Scene, v: &View) -> Panel {
    let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    for p in scene.points {
        let (x, y) = (p.dot(v.right), p.dot(v.up));
        lo = (lo.0.min(x), lo.1.min(y));
        hi = (hi.0.max(x), hi.1.max(y));
    }
    let (w, h) = ((hi.0 - lo.0).max(1e-300), (hi.1 - lo.1).max(1e-300));
    let scale = ((PANEL_W as f64 - 2.0 * MARGIN) / w).min((PANEL_H as f64 - 2.0 * MARGIN) / h);
    let offset = (
        (PANEL_W as f64 - w * scale) / 2.0,
        (PANEL_H as f64 + h * scale) / 2.0,
    );
    let panel = Panel {
        pixels: vec![0; PANEL_W * PANEL_H],
        depth: Vec::new(),
        slack: 0.0,
        scale,
        offset,
        lo,
    };
    let mut depth = vec![f64::NEG_INFINITY; PANEL_W * PANEL_H];
    let (mut near, mut far) = (f64::MIN, f64::MAX);
    for p in scene.points {
        let z = p.dot(v.toward);
        near = near.max(z);
        far = far.min(z);
    }
    let mut owner = vec![usize::MAX; PANEL_W * PANEL_H];
    let mut pixels = panel.pixels.clone();
    let light = unit(v.toward + v.up * 0.6 + v.right * 0.3);
    for (t, tri) in scene.triangles.iter().enumerate() {
        let p = tri.map(|i| scene.points[i]);
        let n = (p[1] - p[0]).cross(p[2] - p[0]);
        let len = n.length();
        if len == 0.0 {
            continue;
        }
        let lit = 0.35 + 0.65 * (n.dot(light) / len).abs();
        let shade = ((lit * SHADES as f64) as usize).min(SHADES - 1);
        let colour = 2 + (scene.group[t] % 30) * SHADES + shade;
        let s = p.map(|q| panel.screen(v, q));
        let z = p.map(|q| q.dot(v.toward));
        let area = (s[1].0 - s[0].0) * (s[2].1 - s[0].1) - (s[2].0 - s[0].0) * (s[1].1 - s[0].1);
        if area.abs() < 1e-12 {
            continue;
        }
        let x0 = s
            .iter()
            .map(|q| q.0)
            .fold(f64::MAX, f64::min)
            .floor()
            .max(0.0) as usize;
        let x1 = (s.iter().map(|q| q.0).fold(f64::MIN, f64::max).ceil() as usize).min(PANEL_W - 1);
        let y0 = s
            .iter()
            .map(|q| q.1)
            .fold(f64::MAX, f64::min)
            .floor()
            .max(0.0) as usize;
        let y1 = (s.iter().map(|q| q.1).fold(f64::MIN, f64::max).ceil() as usize).min(PANEL_H - 1);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
                let edge = |a: (f64, f64), b: (f64, f64)| {
                    ((b.0 - a.0) * (py - a.1) - (b.1 - a.1) * (px - a.0)) / area
                };
                let w0 = edge(s[1], s[2]);
                let w1 = edge(s[2], s[0]);
                let w2 = edge(s[0], s[1]);
                if w0 < 0.0 || w1 < 0.0 || w2 < 0.0 {
                    continue;
                }
                let d = w0 * z[0] + w1 * z[1] + w2 * z[2];
                let k = y * PANEL_W + x;
                if d > depth[k] {
                    depth[k] = d;
                    owner[k] = scene.group[t];
                    pixels[k] = colour as u8;
                }
            }
        }
    }
    // outline where the group changes (and along the silhouette)
    let mut out = pixels.clone();
    for y in 0..PANEL_H {
        for x in 0..PANEL_W {
            let k = y * PANEL_W + x;
            if owner[k] == usize::MAX {
                continue;
            }
            let differs = |xx: usize, yy: usize| owner[yy * PANEL_W + xx] != owner[k];
            if (x > 0 && differs(x - 1, y))
                || (x + 1 < PANEL_W && differs(x + 1, y))
                || (y > 0 && differs(x, y - 1))
                || (y + 1 < PANEL_H && differs(x, y + 1))
            {
                out[k] = OUTLINE;
            }
        }
    }
    Panel {
        pixels: out,
        depth,
        slack: 0.015 * (near - far).max(w).max(h),
        ..panel
    }
}

impl Panel {
    /// Whether the point `p` is in view: not behind the surface at its
    /// pixel or a pixel beside it.
    fn in_view(&self, v: &View, p: Vec3) -> bool {
        let (x, y) = self.screen(v, p);
        let z = p.dot(v.toward) + self.slack;
        let (x, y) = (x.floor() as i64, y.floor() as i64);
        for dy in -1..=1 {
            for dx in -1..=1 {
                let (xx, yy) = (x + dx, y + dy);
                if xx < 0 || yy < 0 || xx >= PANEL_W as i64 || yy >= PANEL_H as i64 {
                    return true;
                }
                if self.depth[yy as usize * PANEL_W + xx as usize] <= z {
                    return true;
                }
            }
        }
        false
    }

    /// The runs of a polyline in view and hidden, as screen points: each
    /// segment is sampled about every two pixels.
    fn runs(&self, v: &View, points: &[Vec3]) -> Vec<(bool, Vec<(f64, f64)>)> {
        let mut runs: Vec<(bool, Vec<(f64, f64)>)> = Vec::new();
        for pair in points.windows(2) {
            let (a, b) = (self.screen(v, pair[0]), self.screen(v, pair[1]));
            let pixels = ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
            let n = ((pixels / 2.0).ceil() as usize).clamp(1, 400);
            for k in 0..n {
                let (t0, t1) = (k as f64 / n as f64, (k + 1) as f64 / n as f64);
                let mid = pair[0] + (pair[1] - pair[0]) * (0.5 * (t0 + t1));
                let seen = self.in_view(v, mid);
                let at = |t: f64| (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
                match runs.last_mut() {
                    Some((s, run)) if *s == seen => run.push(at(t1)),
                    _ => runs.push((seen, vec![at(t0), at(t1)])),
                }
            }
        }
        runs
    }
}

/// Legend layout: the pitch of two entries, the pitch of the lines of one
/// wrapped entry, and the width a character of the legend is given (font
/// size 13; wider than the average of the common sans-serif faces, so a
/// line stays inside the picture with any of them).
const LEGEND_ENTRY: f64 = 22.0;
const LEGEND_LINE: f64 = 16.0;
const LEGEND_CHAR: f64 = 6.6;

/// `text` broken at spaces into lines of at most `room` characters; a
/// word longer than that keeps a line of its own.
fn wrap(text: &str, room: usize) -> Vec<String> {
    let mut lines = Vec::new();
    let mut line = String::new();
    let mut length = 0;
    for word in text.split(' ') {
        let n = word.chars().count();
        if length > 0 && length + 1 + n > room {
            lines.push(std::mem::take(&mut line));
            length = 0;
        }
        if length > 0 {
            line.push(' ');
            length += 1;
        }
        line.push_str(word);
        length += n;
    }
    lines.push(line);
    lines
}

/// The SVG of the scene.
pub fn svg(scene: &Scene) -> String {
    let views = views();
    let panels: Vec<Panel> = views.iter().map(|v| render(scene, v)).collect();
    let (width, height) = (2 * PANEL_W, 2 * PANEL_H);
    let mut image = vec![0u8; width * height];
    for (i, panel) in panels.iter().enumerate() {
        let (ox, oy) = ((i % 2) * PANEL_W, (i / 2) * PANEL_H);
        for y in 0..PANEL_H {
            let row = (oy + y) * width + ox;
            image[row..row + PANEL_W]
                .copy_from_slice(&panel.pixels[y * PANEL_W..(y + 1) * PANEL_W]);
        }
    }
    let mut palette = vec![[255u8, 255, 255], [60, 60, 60]];
    for g in 0..30 {
        let c = scene.colours.get(g).copied().unwrap_or([160, 160, 160]);
        for s in 0..SHADES {
            let f = (s as f64 + 0.5) / SHADES as f64;
            palette.push(c.map(|x| (x as f64 * (0.45 + 0.65 * f)).min(255.0) as u8));
        }
    }
    let png = png_indexed(width, height, &palette, &image);
    let top = 34.0;
    // SVG text does not wrap: a long legend line (a reason, a next step)
    // is broken at word boundaries to the picture's width
    let legend: Vec<(Option<[u8; 3]>, f64, Vec<String>)> = scene
        .legend
        .iter()
        .map(|(colour, text)| {
            let x = if colour.is_some() { 36.0 } else { 14.0 };
            let room = ((width as f64 - x - 14.0) / LEGEND_CHAR) as usize;
            (*colour, x, wrap(text, room))
        })
        .collect();
    let legend_h = legend
        .iter()
        .map(|(_, _, lines)| LEGEND_ENTRY + LEGEND_LINE * (lines.len() as f64 - 1.0))
        .sum::<f64>()
        + 16.0;
    let total_h = top + height as f64 + legend_h;
    let mut s = String::new();
    let _ = write!(
        s,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{total_h:.0}\" viewBox=\"0 0 {width} {total_h:.0}\" font-family=\"sans-serif\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n<text x=\"14\" y=\"22\" font-size=\"16\" font-weight=\"bold\">{}</text>\n<image x=\"0\" y=\"{top}\" width=\"{width}\" height=\"{height}\" href=\"data:image/png;base64,{}\"/>\n",
        escape(scene.title),
        base64(&png)
    );
    for (i, (panel, v)) in panels.iter().zip(&views).enumerate() {
        let (ox, oy) = (((i % 2) * PANEL_W) as f64, top + ((i / 2) * PANEL_H) as f64);
        let _ = writeln!(
            s,
            "<text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\" fill=\"#555555\">{}</text>",
            ox + 8.0,
            oy + 16.0,
            v.name
        );
        for line in scene.lines {
            for (seen, run) in panel.runs(v, &line.points) {
                let mut points = String::new();
                let mut last = (f64::NAN, f64::NAN);
                for (k, &(x, y)) in run.iter().enumerate() {
                    // a point per sample is more than a straight run needs
                    let end = k + 1 == run.len();
                    if !end && k > 0 && (x - last.0).abs() + (y - last.1).abs() < 6.0 {
                        continue;
                    }
                    last = (x, y);
                    let _ = write!(points, "{:.1},{:.1} ", ox + x, oy + y);
                }
                let _ = writeln!(
                    s,
                    "<polyline points=\"{}\" fill=\"none\" stroke=\"#{:02x}{:02x}{:02x}\" stroke-width=\"{}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"{}/>",
                    points.trim_end(),
                    line.colour[0],
                    line.colour[1],
                    line.colour[2],
                    line.width,
                    if seen {
                        ""
                    } else {
                        " stroke-dasharray=\"3 3\" stroke-opacity=\"0.45\""
                    }
                );
            }
        }
        for (text, at) in scene.labels {
            let (x, y) = panel.screen(v, *at);
            let _ = writeln!(
                s,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"15\" font-weight=\"bold\" text-anchor=\"middle\" dominant-baseline=\"middle\" fill=\"#000000\" stroke=\"#ffffff\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
                ox + x,
                oy + y,
                escape(text)
            );
        }
    }
    let mut y = top + height as f64 + 20.0;
    for (colour, x, lines) in &legend {
        if let Some(c) = colour {
            let _ = writeln!(
                s,
                "<rect x=\"14\" y=\"{:.0}\" width=\"14\" height=\"14\" fill=\"#{:02x}{:02x}{:02x}\" stroke=\"#3c3c3c\"/>",
                y - 11.0,
                c[0],
                c[1],
                c[2]
            );
        }
        for (k, line) in lines.iter().enumerate() {
            let _ = writeln!(
                s,
                "<text x=\"{x}\" y=\"{:.0}\" font-size=\"13\">{}</text>",
                y + LEGEND_LINE * k as f64,
                escape(line)
            );
        }
        y += LEGEND_ENTRY + LEGEND_LINE * (lines.len() as f64 - 1.0);
    }
    s.push_str("</svg>\n");
    s
}

/// The surface of a scene as a VTU of triangles with integer cell data
/// (for MurmelCraft or ParaView), e.g. `Region` and `Hexahedra` (1 where
/// the region is swept).
pub fn surface_vtu(
    points: &[Vec3],
    triangles: &[[usize; 3]],
    fields: &[(&str, &[usize])],
    out: &mut dyn std::io::Write,
) -> std::io::Result<()> {
    crate::vtu_points(points, triangles.len(), out)?;
    let flat: Vec<usize> = triangles.iter().flatten().copied().collect();
    crate::write_array(out, "connectivity", &flat)?;
    let offsets: Vec<usize> = (1..=triangles.len()).map(|k| 3 * k).collect();
    crate::write_array(out, "offsets", &offsets)?;
    crate::start_array(out, "UInt8", "types")?;
    crate::write_ids(out, &vec![5; triangles.len()], false)?;
    crate::end_array(out)?;
    writeln!(out, "      </Cells>\n      <CellData>")?;
    for (name, values) in fields {
        crate::write_array(out, name, values)?;
    }
    writeln!(out, "      </CellData>")?;
    crate::end_vtu(out)
}

fn escape(t: &str) -> String {
    t.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn base64(data: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let b = [
            chunk[0],
            chunk.get(1).copied().unwrap_or(0),
            chunk.get(2).copied().unwrap_or(0),
        ];
        let n = (u32::from(b[0]) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]);
        for k in 0..4 {
            if k <= chunk.len() {
                out.push(A[((n >> (18 - 6 * k)) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = 0xffff_ffffu32;
    for &b in data {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = if c & 1 != 0 {
                0xedb8_8320 ^ (c >> 1)
            } else {
                c >> 1
            };
        }
    }
    !c
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for &x in data {
        a = (a + u32::from(x)) % 65521;
        b = (b + a) % 65521;
    }
    (b << 16) | a
}

/// Bits written least significant first, as deflate packs them.
struct Bits {
    out: Vec<u8>,
    acc: u64,
    n: u32,
}

impl Bits {
    fn put(&mut self, value: u32, count: u32) {
        self.acc |= u64::from(value) << self.n;
        self.n += count;
        while self.n >= 8 {
            self.out.push(self.acc as u8);
            self.acc >>= 8;
            self.n -= 8;
        }
    }

    /// A Huffman code, which deflate stores most significant bit first.
    fn code(&mut self, code: u32, count: u32) {
        let mut r = 0;
        for i in 0..count {
            r |= ((code >> i) & 1) << (count - 1 - i);
        }
        self.put(r, count);
    }

    fn literal(&mut self, v: u32) {
        match v {
            0..=143 => self.code(0x30 + v, 8),
            144..=255 => self.code(0x190 + v - 144, 9),
            256..=279 => self.code(v - 256, 7),
            _ => self.code(0xc0 + v - 280, 8),
        }
    }

    fn finish(mut self) -> Vec<u8> {
        if self.n > 0 {
            self.out.push(self.acc as u8);
        }
        self.out
    }
}

/// Deflate (one fixed-Huffman block) with runs of a byte as distance-1
/// matches.
fn deflate(data: &[u8]) -> Vec<u8> {
    const BASE: [u32; 29] = [
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
        131, 163, 195, 227, 258,
    ];
    const EXTRA: [u32; 29] = [
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
    ];
    let mut bits = Bits {
        out: Vec::new(),
        acc: 0,
        n: 0,
    };
    bits.put(1, 1); // final block
    bits.put(1, 2); // fixed Huffman codes
    let mut i = 0;
    while i < data.len() {
        let mut run = 0;
        if i > 0 {
            while i + run < data.len() && run < 258 && data[i + run] == data[i - 1] {
                run += 1;
            }
        }
        if run >= 3 {
            let len = run as u32;
            let k = BASE.iter().rposition(|&b| b <= len).unwrap_or(0);
            bits.literal(257 + k as u32);
            bits.put(len - BASE[k], EXTRA[k]);
            bits.code(0, 5); // distance 1
            i += run;
        } else {
            bits.literal(u32::from(data[i]));
            i += 1;
        }
    }
    bits.literal(256);
    bits.finish()
}

fn chunk(png: &mut Vec<u8>, kind: &[u8; 4], body: &[u8]) {
    png.extend_from_slice(&(body.len() as u32).to_be_bytes());
    let start = png.len();
    png.extend_from_slice(kind);
    png.extend_from_slice(body);
    let crc = crc32(&png[start..]);
    png.extend_from_slice(&crc.to_be_bytes());
}

/// A PNG of palette indices (8 bits per pixel).
fn png_indexed(width: usize, height: usize, palette: &[[u8; 3]], pixels: &[u8]) -> Vec<u8> {
    let mut png = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut header = Vec::new();
    header.extend_from_slice(&(width as u32).to_be_bytes());
    header.extend_from_slice(&(height as u32).to_be_bytes());
    header.extend_from_slice(&[8, 3, 0, 0, 0]);
    chunk(&mut png, b"IHDR", &header);
    let plte: Vec<u8> = palette.iter().flatten().copied().collect();
    chunk(&mut png, b"PLTE", &plte);
    let mut raw = Vec::with_capacity((width + 1) * height);
    for row in pixels.chunks(width) {
        raw.push(0);
        raw.extend_from_slice(row);
    }
    let mut z = vec![0x78, 0x01];
    z.extend(deflate(&raw));
    z.extend_from_slice(&adler32(&raw).to_be_bytes());
    chunk(&mut png, b"IDAT", &z);
    chunk(&mut png, b"IEND", &[]);
    png
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep: the deflate stream, the checksums and the base64 are written
    /// here, so a reader must get the pixels back; a run longer than 258
    /// and runs across rows are the cases a run coder gets wrong.
    #[test]
    fn png_pixels_survive_the_encoder() {
        let (w, h) = (300, 4);
        let mut pixels = vec![0u8; w * h];
        for (k, p) in pixels.iter_mut().enumerate() {
            *p = if k % 300 < 280 { 3 } else { (k % 7) as u8 };
        }
        let png = png_indexed(w, h, &[[0, 0, 0]; 8], &pixels);
        assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
        // inflate the IDAT body by hand: fixed codes only
        let start = png.windows(4).position(|x| x == b"IDAT").unwrap();
        let len = u32::from_be_bytes(png[start - 4..start].try_into().unwrap()) as usize;
        let z = &png[start + 4..start + 4 + len];
        let raw = inflate_fixed(&z[2..z.len() - 4]);
        assert_eq!(raw.len(), (w + 1) * h);
        let back: Vec<u8> = raw.chunks(w + 1).flat_map(|r| r[1..].to_vec()).collect();
        assert_eq!(back, pixels);
        assert_eq!(
            u32::from_be_bytes(z[z.len() - 4..].try_into().unwrap()),
            adler32(&raw)
        );
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
        assert_eq!(base64(b"Man"), "TWFu");
        assert_eq!(base64(b"Ma"), "TWE=");
    }

    /// Keep: a legend line is read whole. SVG text does not wrap, so a long
    /// reason ("not blocked: ...") ran out of the picture at its right edge
    /// and was cut there. Each entry is broken at spaces into lines that
    /// fit the width, no word is lost, and the picture grows by the added
    /// lines. Writing an entry as one text element again breaks it; the
    /// other tests use short legends or none.
    #[test]
    fn a_long_legend_line_is_wrapped_inside_the_picture() {
        let points = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        let draw = |legend: &[(Option<[u8; 3]>, String)]| {
            svg(&Scene {
                points: &points,
                triangles: &[[0, 1, 2]],
                group: &[0],
                colours: &[[90, 140, 200]],
                labels: &[],
                title: "triangle",
                legend,
                lines: &[],
            })
        };
        let height = |svg: &str| -> f64 {
            let at = svg.find("height=\"").unwrap() + 8;
            svg[at..].split('"').next().unwrap().parse().unwrap()
        };
        let texts = |svg: &str| -> Vec<String> {
            svg.lines()
                .filter(|l| l.contains("font-size=\"13\""))
                .map(|l| {
                    let from = l.find('>').unwrap() + 1;
                    l[from..l.rfind("</text>").unwrap()].to_string()
                })
                .collect()
        };
        let words: Vec<String> = (0..80).map(|k| format!("word{k}")).collect();
        let long = words.join(" ");
        let short = draw(&[(Some([1, 2, 3]), "one line".to_string())]);
        assert_eq!(texts(&short), ["one line"]);
        let wrapped = draw(&[(Some([1, 2, 3]), long.clone()), (None, long.clone())]);
        let lines = texts(&wrapped);
        let room = (2.0 * PANEL_W as f64 - 14.0 - 14.0) / LEGEND_CHAR;
        assert!(lines.len() >= 8, "{} lines", lines.len());
        assert!(
            lines.iter().all(|l| l.chars().count() as f64 <= room),
            "a line is wider than the picture"
        );
        assert_eq!(lines.join(" "), format!("{long} {long}"), "no word is lost");
        let added = (lines.len() - 2) as f64 * LEGEND_LINE + LEGEND_ENTRY;
        assert!((height(&wrapped) - height(&short) - added).abs() < 1.0);
        // a word longer than a line keeps its own line
        assert_eq!(wrap("a bcdefgh i", 4), ["a", "bcdefgh", "i"]);
    }

    /// Keep: the block edges of a proposal are drawn over the part, and an
    /// engineer reads from the stroke which are on the near side: a line on
    /// a face in view is solid, a line inside the part or on a face turned
    /// away is dashed, and a line on the silhouette counts as in view.
    /// Dropping the depth test (every line solid) or its slack (lines on
    /// the surface flicker to dashed) breaks it; no other test draws lines.
    #[test]
    fn lines_are_solid_in_view_and_dashed_behind_the_surface() {
        let c = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let points = [
            c(0., 0., 0.),
            c(2., 0., 0.),
            c(2., 1., 0.),
            c(0., 1., 0.),
            c(0., 0., 1.),
            c(2., 0., 1.),
            c(2., 1., 1.),
            c(0., 1., 1.),
        ];
        let quads = [
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ];
        let triangles: Vec<[usize; 3]> = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        let draw = |line: Vec<Vec3>| {
            svg(&Scene {
                points: &points,
                triangles: &triangles,
                group: &vec![0; triangles.len()],
                colours: &[[90, 140, 200]],
                labels: &[],
                title: "box",
                legend: &[],
                lines: &[Line {
                    points: line,
                    colour: [20, 20, 20],
                    width: 1.2,
                }],
            })
        };
        let count = |svg: &str| {
            let all = svg.matches("<polyline").count();
            let dashed = svg.matches("stroke-dasharray").count();
            (all - dashed, dashed)
        };
        // on the top face: in view from front right above and from above,
        // on the silhouette from the front and from the side
        let top = draw(vec![c(0.5, 0.5, 1.0), c(1.5, 0.5, 1.0)]);
        assert_eq!(count(&top), (4, 0), "a line on the top face");
        // through the middle: hidden in all four views
        let middle = draw(vec![c(0.5, 0.5, 0.5), c(1.5, 0.5, 0.5)]);
        assert_eq!(count(&middle), (0, 4), "a line inside the box");
        // on the bottom face: hidden from above and from front right
        // above, on the silhouette from the front and the side
        let bottom = draw(vec![c(0.5, 0.5, 0.0), c(1.5, 0.5, 0.0)]);
        assert_eq!(count(&bottom), (2, 2), "a line on the bottom face");
        // from inside to outside the box: one run each way in every view
        // that sees the outer part
        let through = draw(vec![c(1.0, 0.5, 0.5), c(1.0, 0.5, 2.0)]);
        let (solid, dashed) = count(&through);
        assert!(solid >= 3 && dashed >= 3, "{solid} solid, {dashed} dashed");
    }

    /// A reader of fixed-Huffman deflate with distance-1 matches only.
    fn inflate_fixed(data: &[u8]) -> Vec<u8> {
        let mut pos = 0usize;
        let mut bit = |n: u32| -> u32 {
            let mut v = 0;
            for i in 0..n {
                let b = (data[pos / 8] >> (pos % 8)) & 1;
                v |= u32::from(b) << i;
                pos += 1;
            }
            v
        };
        assert_eq!(bit(1), 1);
        assert_eq!(bit(2), 1);
        let mut out: Vec<u8> = Vec::new();
        const BASE: [u32; 29] = [
            3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99,
            115, 131, 163, 195, 227, 258,
        ];
        const EXTRA: [u32; 29] = [
            0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
        ];
        loop {
            // read a fixed code most significant bit first
            let mut code = 0u32;
            let mut len = 0;
            let sym = loop {
                code = (code << 1) | bit(1);
                len += 1;
                match len {
                    7 if code <= 0x17 => break code + 256,
                    8 if (0x30..=0xbf).contains(&code) => break code - 0x30,
                    8 if (0xc0..=0xc7).contains(&code) => break code - 0xc0 + 280,
                    9 if (0x190..=0x1ff).contains(&code) => break code - 0x190 + 144,
                    _ => {}
                }
            };
            match sym {
                0..=255 => out.push(sym as u8),
                256 => break,
                _ => {
                    let k = (sym - 257) as usize;
                    let n = BASE[k] + bit(EXTRA[k]);
                    let mut d = 0;
                    for _ in 0..5 {
                        d = (d << 1) | bit(1);
                    }
                    assert_eq!(d, 0, "distance 1 only");
                    let last = *out.last().unwrap();
                    out.extend(std::iter::repeat_n(last, n as usize));
                }
            }
        }
        out
    }
}
