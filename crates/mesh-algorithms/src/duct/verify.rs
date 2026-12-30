use super::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Clone, Default)]
pub struct Measurements {
    pub volume: f64,
    /// Minimum, fifth percentile and median over core polyhedra.
    pub core_sphericity: Option<[f64; 3]>,
    pub minimum_volume: f64,
    pub minimum_wedge_jacobian: Option<f64>,
    /// Boundary area of every patch id, indexed by id - 1.
    pub areas: Vec<f64>,
    pub prism_core_faces: usize,
    pub port_layer_areas: [Vec<f64>; 2],
    pub minimum_tet_mean_ratio: f64,
    pub tetrahedra_below_mean_ratio_0_1: usize,
    pub normal_thickness_ranges: Vec<[f64; 2]>,
    pub minimum_kernel_clearance: f64,
    /// The solver rules, counted beside the strict checks.
    pub solver_rules: SolverRules,
    /// The cells merged across poor faces, when asked
    /// ([`super::Scaffold::merge_above`]).
    pub merge: Option<super::MergeStats>,
    /// With wall corners moved onto the exact wall ([`super::WallLift`]).
    pub wall_corners: Option<WallCorners>,
    /// How the wall layers grew (none without layers).
    pub growth: Option<super::LayerGrowth>,
}

/// What became of the wall corners that were to go onto the exact wall
/// ([`super::WallLift`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct WallCorners {
    /// Points of the mesh that lie off the flat surface triangles (every
    /// layer row moves with its wall corner).
    pub points_moved: usize,
    /// Surface edges and triangles whose corners were put back onto the
    /// flat triangles because a piece of a cell would have folded.
    pub put_back: usize,
    /// Why the mesh was built with every corner on the flat triangles
    /// after all, when the build with the moves failed.
    pub given_up: Option<String>,
}

/// Cells counted against the validity rules of production finite-volume
/// codes (OpenFOAM's mesh description and checkMesh, the STAR-CCM+ and
/// Fluent cell checks; research/robust-polyhedral-meshing): a cell is
/// usable when its shell is closed, its volume is positive, every face
/// pyramid on the cell centre is positive and every face points away from
/// the cell (owner-to-neighbour vector, or centre-to-face vector at the
/// boundary, at less than 90° to the face normal). Faces need not be flat:
/// a face's area vector, centre and pyramids come from the triangle fan on
/// its vertex mean, as in those codes. The shell of those fans must not
/// pass through itself either (a tangled cell, [`crate::tangle`]): none of
/// those codes tests it, a hand-over between two meshes needs it
/// (research/tangled-cells.md). Report only; the strict checks below still
/// decide.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SolverRules {
    pub cells: usize,
    /// Cells failing at least one rule.
    pub failing_cells: usize,
    /// Failing cells of the wall layers (layer > 0); the rest are core cells.
    pub failing_layer_cells: usize,
    /// Shell not closed: an edge not used by exactly two faces of the cell,
    /// or the face area vectors not summing to zero (1e-6 of their sum).
    pub open_cells: usize,
    pub nonpositive_volume: usize,
    /// Cells with a face pyramid of nonpositive volume.
    pub negative_pyramids: usize,
    /// Cells with a face at 90° or more (non-orthogonality).
    pub faces_turned_away: usize,
    /// Tangled cells: two triangles of the shell pass through each other
    /// ([`crate::tangle`]).
    pub tangled_cells: usize,
    /// Largest non-orthogonality over all faces, degrees.
    pub maximum_non_orthogonality: f64,
    /// Largest face warping, degrees: the angle between a triangle of a
    /// face's fan and the face's area vector (a graded quality measure, as
    /// the warpage angle of STAR-CCM+; no limit).
    pub maximum_warping: f64,
    /// The faces between two cells of the wall layers.
    pub layer_faces: LayerFaces,
}

/// Non-orthogonality of the faces between two layer cells: beside each
/// other in one row, where the layer directions of two wall places show,
/// and over each other in one stack.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LayerFaces {
    pub beside: Angles,
    pub over: Angles,
}

/// Angles in bins of one degree, so that parts of a mesh add up.
#[derive(Clone, Debug, PartialEq)]
pub struct Angles {
    bins: Vec<usize>,
    sum: f64,
    /// The largest, degrees.
    pub worst: f64,
}

impl Default for Angles {
    fn default() -> Self {
        Self {
            bins: vec![0; 181],
            sum: 0.0,
            worst: 0.0,
        }
    }
}

impl Angles {
    fn add(&mut self, degrees: f64) {
        self.bins[(degrees.clamp(0.0, 180.0)) as usize] += 1;
        self.sum += degrees;
        self.worst = self.worst.max(degrees);
    }

    fn join(&mut self, other: &Self) {
        for (a, b) in self.bins.iter_mut().zip(&other.bins) {
            *a += b;
        }
        self.sum += other.sum;
        self.worst = self.worst.max(other.worst);
    }

    pub fn count(&self) -> usize {
        self.bins.iter().sum()
    }

    pub fn mean(&self) -> f64 {
        self.sum / self.count().max(1) as f64
    }

    /// Angles of `degrees` (a whole number) and more.
    pub fn from(&self, degrees: usize) -> usize {
        self.bins.iter().skip(degrees).sum()
    }

    /// The upper end of the bin below which 99 of 100 angles lie.
    pub fn p99(&self) -> usize {
        let count = self.count();
        let mut seen = 0;
        for (k, n) in self.bins.iter().enumerate() {
            seen += n;
            if count > 0 && seen * 100 >= count * 99 {
                return k + 1;
            }
        }
        0
    }
}

/// Area vector and centre of a face as finite-volume codes take them:
/// triangles fanned from the vertex mean, centres weighted by area.
fn fv_face(p: &[Vec3], ring: &[usize]) -> (Vec3, Vec3) {
    let mean = ring.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / ring.len() as f64;
    if ring.len() == 3 {
        let [a, b, c] = [p[ring[0]], p[ring[1]], p[ring[2]]];
        return ((b - a).cross(c - a) * 0.5, mean);
    }
    let mut area = Vec3::ZERO;
    let mut moment = Vec3::ZERO;
    let mut weight = 0.0;
    for (i, &v) in ring.iter().enumerate() {
        let (a, b) = (p[v], p[ring[(i + 1) % ring.len()]]);
        let n = (a - mean).cross(b - mean) * 0.5;
        area = area + n;
        let w = n.length();
        moment = moment + (a + b + mean) * (w / 3.0);
        weight += w;
    }
    let centre = if weight > 0.0 { moment / weight } else { mean };
    (area, centre)
}

/// Counts the cells of a mesh against [`SolverRules`].
#[cfg(test)]
fn solver_rules(p: &[Vec3], cells: &[Cell]) -> SolverRules {
    match solver_rules_and_volumes(p, cells) {
        Ok((rules, _, _)) => rules,
        Err(e) => panic!("{e}"),
    }
}

/// Largest angle between a fan triangle of a face and its area vector.
fn warping(p: &[Vec3], ring: &[usize], area: Vec3) -> f64 {
    if ring.len() == 3 {
        return 0.0;
    }
    let mean = ring.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / ring.len() as f64;
    let mut worst = 0.0_f64;
    for (i, &v) in ring.iter().enumerate() {
        let n = (p[v] - mean).cross(p[ring[(i + 1) % ring.len()]] - mean);
        let cos = n.dot(area) / (n.length() * area.length());
        if cos.is_finite() {
            worst = worst.max(cos.clamp(-1.0, 1.0).acos().to_degrees());
        }
    }
    worst
}

/// A cell's shell as the solver sees it.
pub(super) struct Shell {
    pub open: bool,
    pub volume: f64,
    pub centre: Vec3,
    pub pyramids_ok: bool,
    /// Two triangles of the shell pass through each other
    /// ([`crate::tangle`]).
    pub tangled: bool,
}

impl Shell {
    /// Closed, positive volume, every face pyramid on the centre positive
    /// and not tangled (the solver rules that need no neighbour).
    pub fn valid(&self) -> bool {
        !self.open && self.volume > 0.0 && self.pyramids_ok && !self.tangled
    }
}

/// Face rings stored one after another, so the faces of a cell need no
/// allocation per face.
#[derive(Default)]
pub(super) struct Rings {
    flat: Vec<usize>,
    ends: Vec<usize>,
}

impl Rings {
    fn clear(&mut self) {
        self.flat.clear();
        self.ends.clear();
    }
    pub(super) fn push(&mut self, ring: &[usize]) {
        self.flat.extend_from_slice(ring);
        self.ends.push(self.flat.len());
    }
    fn len(&self) -> usize {
        self.ends.len()
    }
    fn get(&self, i: usize) -> &[usize] {
        let start = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.flat[start..self.ends[i]]
    }
    pub(super) fn iter(&self) -> impl Iterator<Item = &[usize]> + '_ {
        (0..self.len()).map(|i| self.get(i))
    }
    /// [`Rings::load`] with every node through `canon` (the welded twin of
    /// a node, see [`FaceTable::canon`]).
    fn load_mapped(&mut self, element: &Element, canon: Option<&[usize]>) {
        self.load(element);
        if let Some(c) = canon {
            for v in &mut self.flat {
                *v = c[*v];
            }
        }
    }

    /// The faces of an element, in the order of [`Element::faces`].
    fn load(&mut self, element: &Element) {
        self.clear();
        match *element {
            Element::Polyhedron(ref poly) => {
                self.flat.extend(poly.faces.corners());
                self.ends.extend(poly.faces.iter().scan(0, |end, r| {
                    *end += r.len();
                    Some(*end)
                }));
            }
            Element::Tet([a, b, c, d]) => {
                for ring in [[a, c, b], [a, b, d], [b, c, d], [c, a, d]] {
                    self.push(&ring);
                }
            }
            Element::Wedge([a, b, c, d, e, f]) => {
                self.push(&[a, c, b]);
                self.push(&[d, e, f]);
                self.push(&[a, b, e, d]);
                self.push(&[b, c, f, e]);
                self.push(&[c, a, d, f]);
            }
        }
    }
}

/// The shell of a cell given by its outward face rings.
pub(super) fn cell_shell(p: &[Vec3], rings: &[Vec<usize>]) -> Shell {
    let mut flat = Rings::default();
    rings.iter().for_each(|r| flat.push(r));
    let geometry: Vec<(Vec3, Vec3)> = flat.iter().map(|r| fv_face(p, r)).collect();
    shell(
        p,
        &flat,
        &geometry,
        &mut Vec::new(),
        &mut crate::tangle::Shell::default(),
    )
}

fn shell(
    p: &[Vec3],
    rings: &Rings,
    geometry: &[(Vec3, Vec3)],
    edges: &mut Vec<(usize, usize)>,
    fans: &mut crate::tangle::Shell,
) -> Shell {
    // closed shell: every edge twice, area vectors summing to zero
    edges.clear();
    for r in rings.iter() {
        for (i, &a) in r.iter().enumerate() {
            let b = r[(i + 1) % r.len()];
            edges.push((a.min(b), a.max(b)));
        }
    }
    edges.sort_unstable();
    let twice = edges.chunk_by(|x, y| x == y).all(|uses| uses.len() == 2);
    let sum = geometry.iter().fold(Vec3::ZERO, |s, g| s + g.0);
    let total: f64 = geometry.iter().map(|g| g.0.length()).sum();
    let open = !twice
        || sum.length().partial_cmp(&(1e-6 * total)) == Some(std::cmp::Ordering::Greater)
        || !total.is_finite();
    let (volume, centre) = fan_volume_centre(p, rings);
    let pyramids_ok = geometry.iter().all(|(area, c)| area.dot(*c - centre) > 0.0);
    // a shell that is open or turned inside out has no inside to cross
    let tangled = !open && volume > 0.0 && crate::tangle::tangled(fans, p, rings.iter(), centre);
    Shell {
        open,
        volume,
        centre,
        pyramids_ok,
        tangled,
    }
}

/// The union of rings that share their inner edges, as one ring (the
/// hand-off merges the faces between two cells this way); `None` when the
/// union is not one loop.
pub(super) fn merge_rings<R: AsRef<[usize]>>(rings: &[R]) -> Option<Vec<usize>> {
    if let [ring] = rings {
        return Some(ring.as_ref().to_vec());
    }
    // directed edges left after the shared ones cancel, with their counts
    let mut edges: Vec<((usize, usize), u32)> = Vec::new();
    for ring in rings {
        let ring = ring.as_ref();
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            if let Some(i) = edges.iter().position(|&(e, _)| e == (b, a)) {
                edges[i].1 -= 1;
                if edges[i].1 == 0 {
                    edges.swap_remove(i);
                }
            } else if let Some(i) = edges.iter().position(|&(e, _)| e == (a, b)) {
                edges[i].1 += 1;
            } else {
                edges.push(((a, b), 1));
            }
        }
    }
    if edges.iter().any(|&(_, n)| n != 1) {
        return None;
    }
    let mut next: Vec<(usize, usize)> = edges.into_iter().map(|(e, _)| e).collect();
    next.sort_unstable();
    if next.windows(2).any(|w| w[0].0 == w[1].0) {
        return None;
    }
    let follow = |at: usize| {
        next.binary_search_by_key(&at, |e| e.0)
            .ok()
            .map(|i| next[i].1)
    };
    let &(start, _) = next.first()?;
    let mut ring = vec![start];
    let mut at = follow(start)?;
    while at != start && ring.len() <= next.len() {
        ring.push(at);
        at = follow(at)?;
    }
    (ring.len() == next.len()).then_some(ring)
}

/// Volume and centroid of a closed shell as the hand-off and FoehnCraft
/// take them: tetrahedra on the first vertex, each face fanned from its
/// vertex mean.
fn fan_volume_centre(p: &[Vec3], rings: &Rings) -> (f64, Vec3) {
    let Some(origin) = rings.iter().next().and_then(|r| r.first()).map(|&v| p[v]) else {
        return (0.0, Vec3::ZERO);
    };
    let mut v6 = 0.0;
    let mut moment = Vec3::ZERO;
    for ring in rings.iter() {
        let c = ring.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / ring.len() as f64 - origin;
        for (k, &a) in ring.iter().enumerate() {
            let (pa, pb) = (p[a] - origin, p[ring[(k + 1) % ring.len()]] - origin);
            let t6 = c.dot(pa.cross(pb));
            v6 += t6;
            moment = moment + (c + pa + pb) * (t6 / 4.0);
        }
    }
    (v6 / 6.0, origin + moment / v6)
}

/// A face's vertex set, sorted: every cell that uses the face makes the
/// same key. Triangles and quadrilaterals need no allocation. The hash is
/// made from the vertices when a map asks (a key that kept it was 32 bytes
/// for 24, in tables with an entry for every face of the mesh).
#[derive(Clone, PartialEq, Eq)]
pub struct FaceKey {
    vertices: KeyVertices,
}

#[derive(Clone, PartialEq, Eq)]
enum KeyVertices {
    /// Up to four vertices, the unused places filled with `u32::MAX`.
    Small([u32; 4]),
    Large(Box<[usize]>),
}

impl std::hash::Hash for FaceKey {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        state.write_u64(self.code());
    }
}

fn mix(h: u64, v: u64) -> u64 {
    let x = (h ^ v).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    x ^ (x >> 29)
}

/// The splitmix64 finalizer: every bit of the hash depends on every vertex.
fn avalanche(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

impl FaceKey {
    pub fn new(ring: &[usize]) -> Self {
        let small = ring.len() <= 4 && ring.iter().all(|&v| v < u32::MAX as usize);
        if small {
            let mut vertices = [u32::MAX; 4];
            for (slot, &v) in vertices.iter_mut().zip(ring) {
                *slot = v as u32;
            }
            vertices[..ring.len()].sort_unstable();
            Self {
                vertices: KeyVertices::Small(vertices),
            }
        } else {
            let mut vertices = ring.to_vec();
            vertices.sort_unstable();
            Self {
                vertices: KeyVertices::Large(vertices.into_boxed_slice()),
            }
        }
    }

    /// The hash of the key: the number of vertices and every vertex.
    fn code(&self) -> u64 {
        let h = match &self.vertices {
            KeyVertices::Small(vertices) => {
                let count = vertices.iter().filter(|&&v| v != u32::MAX).count();
                vertices
                    .iter()
                    .fold(count as u64, |h, &v| mix(h, u64::from(v)))
            }
            KeyVertices::Large(vertices) => vertices
                .iter()
                .fold(vertices.len() as u64, |h, &v| mix(h, v as u64)),
        };
        avalanche(h)
    }
}

/// Hands the precomputed [`FaceKey`] hash to the map.
#[derive(Default)]
pub struct KeyHasher(u64);

impl std::hash::Hasher for KeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = mix(self.0, u64::from(b));
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = v;
    }
}

/// A map by face vertex set.
pub type KeyMap<V> = HashMap<FaceKey, V, std::hash::BuildHasherDefault<KeyHasher>>;
/// A set of face vertex sets.
pub type KeySet = std::collections::HashSet<FaceKey, std::hash::BuildHasherDefault<KeyHasher>>;

/// The cells that use one face, ascending (a cell that lists the face twice
/// appears twice): the order in which a pass over the cells meets them.
///
/// One or two cells are kept in place as 32 bit numbers, anything else in
/// a list of its own: 16 bytes for every face of the mesh in place of 24.
#[derive(Clone)]
enum Users {
    Few([u32; 2], u8),
    /// Behind one thin pointer: a list in place would be 24 bytes for
    /// every face, and only a faulty face or a cell number beyond 32 bits
    /// has one.
    #[allow(clippy::box_collection)]
    Many(Box<Vec<usize>>),
}

impl Users {
    fn of(cells: &[usize]) -> Self {
        let short = |c: usize| u32::try_from(c).ok();
        match *cells {
            [a] => short(a).map(|a| Users::Few([a, 0], 1)),
            [a, b] => short(a).zip(short(b)).map(|(a, b)| Users::Few([a, b], 2)),
            _ => None,
        }
        .unwrap_or_else(|| Users::Many(Box::new(cells.to_vec())))
    }
    fn one(cell: usize) -> Self {
        Self::of(&[cell])
    }
    fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        let (few, many): (&[u32], &[usize]) = match self {
            Users::Few(cells, n) => (&cells[..usize::from(*n)], &[]),
            Users::Many(cells) => (&[], cells),
        };
        few.iter().map(|&c| c as usize).chain(many.iter().copied())
    }
    fn insert(&mut self, cell: usize) {
        // the second cell of a face, as nearly every face gets one
        if let (Users::Few([first, second], n @ 1), Ok(short)) = (&mut *self, u32::try_from(cell)) {
            (*first, *second) = ((*first).min(short), (*first).max(short));
            *n = 2;
            return;
        }
        let mut cells: Vec<usize> = self.iter().collect();
        let at = cells.partition_point(|&c| c <= cell);
        cells.insert(at, cell);
        *self = Self::of(&cells);
    }
    /// Removes one use by `cell`; true when no cell uses the face any more.
    fn remove(&mut self, cell: usize) -> bool {
        let mut cells: Vec<usize> = self.iter().collect();
        if let Some(i) = cells.iter().position(|&c| c == cell) {
            cells.remove(i);
        }
        *self = Self::of(&cells);
        cells.is_empty()
    }
}

/// How the faces of a mesh are spread over hash maps (shards, by the hash
/// of a face): every thread fills the maps of its own share of the faces.
///
/// A hash map has a power of two of places and takes entries for seven
/// eighths of them. With one map per thread a table of 4.4 million faces
/// had 8.4 million places, half of them empty. So a thread has up to three
/// maps of four, two and one units of places, a unit being a power of two:
/// four to seven units in all, the fewest that hold its faces, and every
/// map gets the share of the faces that its places are of the whole.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Shards {
    /// The threads that fill the table.
    workers: usize,
    /// Units of places of one thread, 4 to 7.
    units: usize,
    /// Entries the places of one unit take before a map grows.
    room: usize,
}

impl Shards {
    /// For about `faces` faces, with room for a tenth more: the boundary
    /// faces (the count of faces is half the count of rings of the cells,
    /// and a boundary face has one ring), and the faces that splits add.
    fn for_faces(faces: usize) -> Self {
        Self::on_threads(faces, threads())
    }

    fn on_threads(faces: usize, threads: usize) -> Self {
        let workers = threads.max(1);
        let need = (faces + faces / 10 + 64).div_ceil(workers);
        let places = (need * 8).div_ceil(7);
        let unit = places.div_ceil(7).next_power_of_two().max(8);
        Self {
            workers,
            units: places.div_ceil(unit).clamp(4, 7),
            room: unit / 8 * 7,
        }
    }

    /// One map for a few faces: no thread is started for them.
    fn single() -> Self {
        Self {
            workers: 1,
            units: 4,
            room: 0,
        }
    }

    /// The maps of one thread.
    fn maps(&self) -> usize {
        self.units.count_ones() as usize
    }

    /// The entries map `slot` of a thread takes before it grows.
    fn room_of(&self, slot: usize) -> usize {
        let units = match slot {
            0 => 4,
            1 if self.units & 2 != 0 => 2,
            _ => 1,
        };
        units * self.room
    }

    /// The thread that holds `key` and which of its maps.
    fn place(&self, key: &FaceKey) -> (usize, usize) {
        let bits = (key.code() >> 32) as usize;
        let slot = match (bits / self.workers) % self.units {
            0..4 => 0,
            4..6 if self.units & 2 != 0 => 1,
            _ => self.maps() - 1,
        };
        (bits % self.workers, slot)
    }

    /// The map of `key` among all maps, those of the first thread first.
    fn of(&self, key: &FaceKey) -> usize {
        let (worker, slot) = self.place(key);
        worker * self.maps() + slot
    }

    /// Which of its maps thread `worker` keeps `key` in, if it is one of
    /// its own.
    fn mine(&self, key: &FaceKey, worker: usize) -> Option<usize> {
        let (holder, slot) = self.place(key);
        (holder == worker).then_some(slot)
    }
}

/// Cores used by the checks of the whole mesh.
fn threads() -> usize {
    // asked once: the answer is read from the system's files each time
    static THREADS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *THREADS.get_or_init(|| {
        std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .clamp(1, 64)
    })
}

/// Runs `f` on the chunks of `0..count` on all cores (a shared queue, so
/// costly cells anywhere in the range balance out); results in chunk order.
fn chunked<T: Send>(
    count: usize,
    chunk: usize,
    f: impl Fn(std::ops::Range<usize>) -> T + Sync,
) -> Result<Vec<T>, String> {
    let chunk = chunk.max(1);
    let chunks = count.div_ceil(chunk);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let workers = threads().min(chunks).max(1);
    if workers == 1 {
        // no thread for one chunk: the check of a single prism column
        // runs thousands of times per swept solid
        return Ok((0..chunks)
            .map(|k| f(k * chunk..((k + 1) * chunk).min(count)))
            .collect());
    }
    let (f, next) = (&f, &next);
    let results = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                scope.spawn(move || {
                    let mut done = Vec::new();
                    loop {
                        let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if k >= chunks {
                            break done;
                        }
                        let start = k * chunk;
                        done.push((k, f(start..(start + chunk).min(count))));
                    }
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join()).collect::<Vec<_>>()
    });
    let mut slots: Vec<Option<T>> = (0..chunks).map(|_| None).collect();
    for result in results {
        for (k, value) in result.map_err(|_| "a check worker panicked".to_string())? {
            slots[k] = Some(value);
        }
    }
    slots
        .into_iter()
        .map(|s| s.ok_or_else(|| "a check chunk is missing".to_string()))
        .collect()
}

/// Face `at` of an element (a polyhedron's own ring, no copy of the rest).
fn ring_of<'a>(element: &'a Element, at: usize, buffer: &'a mut Rings) -> &'a [usize] {
    match element {
        Element::Polyhedron(poly) => {
            buffer.clear();
            if let Some(face) = poly.faces.get(at) {
                buffer.flat.extend(face.iter());
            }
            &buffer.flat
        }
        _ => {
            buffer.load(element);
            buffer.get(at)
        }
    }
}

/// The number of faces of an element.
fn face_count(element: &Element) -> usize {
    match element {
        Element::Polyhedron(poly) => poly.faces.len(),
        Element::Tet(_) => 4,
        Element::Wedge(_) => 5,
    }
}

/// The faces of a mesh by vertex set, with the cells that use each one. The
/// map is split into shards by hash, built in parallel.
pub(super) struct FaceTable {
    shards: Vec<KeyMap<Users>>,
    shape: Shards,
    /// Nodes that are welded after the build (the two sides of a rotor
    /// interface) and their twin: the faces are keyed by the twins, so the
    /// pieces of an interface are faces between two cells, as exported.
    canon: Option<Vec<usize>>,
    /// Boundary faces a cell shares with one cell of a block that is added
    /// later (the prisms of a swept solid), with their patch: the hand-off
    /// joins those of one cell and one patch into one polygon, like the
    /// faces to one neighbour. A number from [`ONE_CELL`] on names one
    /// cell of the later block (not a patch, behind which several of
    /// them can lie): pieces with such a number that are not one polygon
    /// are two faces between two cells, which no hand-off takes.
    joined: KeyMap<usize>,
}

impl FaceTable {
    pub(super) fn canon(&self) -> Option<&[usize]> {
        self.canon.as_deref()
    }

    pub(super) fn new(cells: &[Cell]) -> Result<Self, String> {
        Self::new_mapped(cells, None)
    }

    pub(super) fn new_mapped(cells: &[Cell], canon: Option<Vec<usize>>) -> Result<Self, String> {
        let started = std::time::Instant::now();
        let rings: usize = cells.iter().map(|c| face_count(&c.element)).sum();
        // one shard for a few cells, see `chunked`
        let shape = if rings < CHECK_CHUNK {
            Shards::single()
        } else {
            Shards::for_faces(rings / 2)
        };
        // every worker reads the cells once and fills the maps of its shards
        let filled = chunked(shape.workers, 1, |worker| {
            let mut maps: Vec<KeyMap<Users>> = (0..shape.maps())
                .map(|slot| {
                    KeyMap::with_capacity_and_hasher(shape.room_of(slot), Default::default())
                })
                .collect();
            let mut buffer = Rings::default();
            for (id, cell) in cells.iter().enumerate() {
                buffer.load_mapped(&cell.element, canon.as_deref());
                for ring in buffer.iter() {
                    let key = FaceKey::new(ring);
                    if let Some(map) = shape
                        .mine(&key, worker.start)
                        .and_then(|at| maps.get_mut(at))
                    {
                        map.entry(key)
                            .and_modify(|u: &mut Users| u.insert(id))
                            .or_insert(Users::one(id));
                    }
                }
            }
            maps
        })?;
        // the maps of the first thread first, see `Shards::of`
        let shards: Vec<KeyMap<Users>> = filled.into_iter().flatten().collect();
        if shards.len() != shape.workers * shape.maps() {
            return Err("a shard of the face table is missing".into());
        }
        if crate::trace_enabled() && shards.len() > 1 {
            let (faces, room) = shards
                .iter()
                .fold((0, 0), |(f, r), m| (f + m.len(), r + m.capacity()));
            eprintln!(
                "kofl trace: face table: {faces} faces in {} maps with room for {room}, {:.2} s",
                shards.len(),
                started.elapsed().as_secs_f64()
            );
        }
        Ok(Self {
            shards,
            shape,
            canon,
            joined: KeyMap::default(),
        })
    }

    /// See [`FaceTable::joined`]: boundary face `ring` is shared with
    /// cell `name` of a later block, any number below [`ONE_CELL`] that
    /// tells those cells apart.
    pub(super) fn join_cell(&mut self, ring: &[usize], name: usize) -> Result<(), String> {
        if name >= ONE_CELL {
            return Err("a cell across a boundary face has no number".into());
        }
        self.join(ring, ONE_CELL + name);
        Ok(())
    }

    /// See [`FaceTable::joined`]: boundary face `ring` of `patch` is one.
    pub(super) fn join(&mut self, ring: &[usize], patch: usize) {
        let key = match &self.canon {
            Some(c) => FaceKey::new(&ring.iter().map(|&v| c[v]).collect::<Vec<_>>()),
            None => FaceKey::new(ring),
        };
        self.joined.insert(key, patch);
    }

    /// The patch of a boundary face that is joined with the others of its
    /// cell and patch.
    fn joined_patch(&self, ring: &[usize]) -> Option<usize> {
        if self.joined.is_empty() {
            return None;
        }
        self.joined.get(&FaceKey::new(ring)).copied()
    }

    fn users(&self, ring: &[usize]) -> impl Iterator<Item = usize> + '_ {
        let key = FaceKey::new(ring);
        self.shards
            .get(self.shape.of(&key))
            .and_then(|shard| shard.get(&key))
            .into_iter()
            .flat_map(Users::iter)
    }

    /// The first cell other than `id` that uses the face, as the hand-off
    /// pairs it.
    pub(super) fn other(&self, ring: &[usize], id: usize) -> Option<usize> {
        self.users(ring).find(|&c| c != id)
    }

    /// The cells that share a face with the cell, ascending, and itself not.
    fn neighbours(&self, id: usize, element: &Element, buffer: &mut Rings) -> Vec<usize> {
        buffer.load_mapped(element, self.canon());
        let mut out: Vec<usize> = buffer
            .iter()
            .flat_map(|r| self.users(r))
            .filter(|&c| c != id)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Adds (`add`) or removes the uses of every face of a cell; returns the
    /// other cells that use those faces.
    pub(super) fn update(&mut self, id: usize, element: &Element, add: bool) -> Vec<usize> {
        let mut buffer = Rings::default();
        buffer.load_mapped(element, self.canon.as_deref());
        let mut others = Vec::new();
        for ring in buffer.iter() {
            let key = FaceKey::new(ring);
            let Some(shard) = self.shards.get_mut(self.shape.of(&key)) else {
                continue;
            };
            if add {
                let users = shard
                    .entry(key)
                    .and_modify(|u| u.insert(id))
                    .or_insert(Users::one(id));
                others.extend(users.iter().filter(|&c| c != id));
            } else if let Some(users) = shard.get_mut(&key) {
                others.extend(users.iter().filter(|&c| c != id));
                if users.remove(id) {
                    shard.remove(&key);
                }
            }
        }
        others
    }
}

/// The cells of a later block count down from here in [`Exported`]: one
/// per patch of [`FaceTable::joined`].
const LATER: usize = usize::MAX;
/// The first number of [`FaceTable::joined`] that names one cell.
const ONE_CELL: usize = LATER / 4;

/// One cell as the solver sees it after the hand-off: the faces it shares
/// with one neighbour merged into one polygon. Buffers are reused from cell
/// to cell.
#[derive(Default)]
struct Exported {
    rings: Rings,
    tagged: Vec<(usize, usize)>,
    merged: Rings,
    /// Per merged face: the cell across, or none on the boundary.
    across: Vec<Option<usize>>,
    /// Per merged face: area vector and centre.
    geometry: Vec<(Vec3, Vec3)>,
    edges: Vec<(usize, usize)>,
    fans: crate::tangle::Shell,
}

/// The rules of one cell that need no neighbour, and its largest warping.
pub(super) struct Verdict {
    open: bool,
    volume: f64,
    pub(super) centre: Vec3,
    pyramids_ok: bool,
    tangled: bool,
    warping: f64,
}

impl Verdict {
    fn nonpositive(&self) -> bool {
        self.volume.is_nan() || self.volume <= 0.0
    }
    /// The first rule the cell fails, in words.
    pub(super) fn failure(&self) -> Option<&'static str> {
        if self.open {
            Some("open (or two faces to one neighbour that are not one polygon)")
        } else if self.nonpositive() {
            Some("volume")
        } else if !self.pyramids_ok {
            Some("a face pyramid on the centre")
        } else if self.tangled {
            Some("tangled")
        } else {
            None
        }
    }

    pub(super) fn bad(&self) -> bool {
        self.open || self.nonpositive() || !self.pyramids_ok || self.tangled
    }
}

impl Exported {
    fn evaluate(&mut self, p: &[Vec3], table: &FaceTable, id: usize, element: &Element) -> Verdict {
        self.rings.load_mapped(element, table.canon());
        self.tagged.clear();
        self.merged.clear();
        self.across.clear();
        self.geometry.clear();
        for (i, ring) in self.rings.iter().enumerate() {
            match (table.other(ring, id), table.joined_patch(ring)) {
                (Some(other), _) => self.tagged.push((other, i)),
                // a cell of a later block: no cell here has that number
                (None, Some(patch)) => self.tagged.push((LATER - patch, i)),
                (None, None) => {
                    self.merged.push(ring);
                    self.across.push(None);
                }
            }
        }
        // by neighbour, ascending; each neighbour's faces in cell order
        self.tagged.sort_unstable();
        let mut unmergeable = false;
        for group in self.tagged.chunk_by(|a, b| a.0 == b.0) {
            let later = group[0].0 > LATER / 2;
            let one_cell = later && LATER - group[0].0 >= ONE_CELL;
            let other = (!later).then_some(group[0].0);
            if let [(_, i)] = group {
                self.merged.push(self.rings.get(*i));
                self.across.push(other);
                continue;
            }
            let pieces: Vec<&[usize]> = group.iter().map(|&(_, i)| self.rings.get(i)).collect();
            match merge_rings(&pieces) {
                Some(ring) => {
                    self.merged.push(&ring);
                    self.across.push(other);
                }
                None => {
                    // the pieces to a later block that are not one polygon
                    // belong to two of its cells: they stay as they are,
                    // unless they are known to belong to one
                    unmergeable |= !later || one_cell;
                    for ring in pieces {
                        self.merged.push(ring);
                        self.across.push(other);
                    }
                }
            }
        }
        let mut worst = 0.0_f64;
        for ring in self.merged.iter() {
            let g = fv_face(p, ring);
            worst = worst.max(warping(p, ring, g.0));
            self.geometry.push(g);
        }
        let Shell {
            open,
            volume,
            centre,
            pyramids_ok,
            tangled,
        } = shell(
            p,
            &self.merged,
            &self.geometry,
            &mut self.edges,
            &mut self.fans,
        );
        Verdict {
            open: open || unmergeable,
            volume,
            centre,
            pyramids_ok,
            tangled,
            warping: worst,
        }
    }
}

/// The angle in degrees between the owner-to-neighbour (or centre-to-face)
/// vector and the face normal, and whether the face points back (90° or
/// more, or no angle at all).
pub(super) fn non_orthogonality(d: Vec3, area: Vec3) -> (f64, bool) {
    let cos = d.dot(area) / (d.length() * area.length());
    let degrees = if cos.is_finite() {
        cos.clamp(-1.0, 1.0).acos().to_degrees()
    } else {
        180.0
    };
    (degrees, cos.is_nan() || cos <= 0.0)
}

/// Cells per chunk of the parallel checks.
const CHECK_CHUNK: usize = 2048;
/// Cells per chunk of a re-check after splits (a few thousand cells).
const RECHECK_CHUNK: usize = 256;

/// The cells that fail the solver rules (see [`SolverRules`]).
pub(super) fn failing_cells(p: &[Vec3], cells: &[Cell]) -> Result<Vec<usize>, String> {
    Ok(solver_rules_and_volumes(p, cells)?
        .2
        .into_iter()
        .map(|(c, _)| c)
        .collect())
}

/// The cells of a block that fail the solver rules as the hand-off will
/// write them: `groups[i]` names the cell across boundary face `i` (a
/// cell of a neighbour that is not among `cells`), and the faces of one
/// cell with one such name are judged as the one polygon they become. A
/// cell whose faces to one cell across are not one polygon fails too.
pub(super) fn failing_cells_joined(
    p: &[Vec3],
    cells: &[Cell],
    boundary: &[BoundaryFace],
    groups: &[Option<usize>],
) -> Result<Vec<usize>, String> {
    let table = joined_table(cells, boundary, groups)?;
    Ok(solver_rules_on(p, cells, &table)?
        .2
        .into_iter()
        .map(|(c, _)| c)
        .collect())
}

/// The face table of a block whose boundary faces are joined per cell
/// across, see [`failing_cells_joined`].
fn joined_table(
    cells: &[Cell],
    boundary: &[BoundaryFace],
    groups: &[Option<usize>],
) -> Result<FaceTable, String> {
    let mut table = FaceTable::new(cells)?;
    for (face, group) in boundary.iter().zip(groups) {
        if let Some(g) = group {
            table.join_cell(&face.nodes, *g)?;
        }
    }
    Ok(table)
}

/// The solver rules and each cell's volume as the solver takes it (the sum
/// of its face pyramids), with the failing cells and the cells they share a
/// face with.
#[allow(clippy::type_complexity)]
fn solver_rules_and_volumes(
    p: &[Vec3],
    cells: &[Cell],
) -> Result<(SolverRules, Vec<f64>, Vec<(usize, Vec<usize>)>), String> {
    let table = FaceTable::new(cells)?;
    solver_rules_on(p, cells, &table)
}

#[allow(clippy::type_complexity)]
fn solver_rules_on(
    p: &[Vec3],
    cells: &[Cell],
    table: &FaceTable,
) -> Result<(SolverRules, Vec<f64>, Vec<(usize, Vec<usize>)>), String> {
    // Each cell as exported: the faces between two cells merged into one
    // polygon (the hand-off and FoehnCraft allow one face per pair).
    struct Part {
        bad: Vec<bool>,
        volumes: Vec<f64>,
        centres: Vec<Vec3>,
        counts: [usize; 4],
        warping: f64,
        // (owner, neighbour, owner's area vector) once per pair
        shared: Vec<(usize, usize, Vec3)>,
        boundary: Vec<(usize, Vec3, Vec3)>,
    }
    let parts = chunked(cells.len(), CHECK_CHUNK, |range| {
        let mut part = Part {
            bad: Vec::with_capacity(range.len()),
            volumes: Vec::with_capacity(range.len()),
            centres: Vec::with_capacity(range.len()),
            counts: [0; 4],
            warping: 0.0,
            shared: Vec::new(),
            boundary: Vec::new(),
        };
        let mut cell = Exported::default();
        for id in range {
            let verdict = cell.evaluate(p, table, id, &cells[id].element);
            part.warping = part.warping.max(verdict.warping);
            part.counts[0] += usize::from(verdict.open);
            part.counts[1] += usize::from(verdict.nonpositive());
            part.counts[2] += usize::from(!verdict.pyramids_ok);
            part.counts[3] += usize::from(verdict.tangled);
            part.bad.push(verdict.bad());
            part.volumes.push(verdict.volume);
            part.centres.push(verdict.centre);
            for (n, &(area, c)) in cell.across.iter().zip(&cell.geometry) {
                match *n {
                    Some(other) if other > id => part.shared.push((id, other, area)),
                    Some(_) => {}
                    None => part.boundary.push((id, area, c)),
                }
            }
        }
        part
    })?;
    let mut out = SolverRules {
        cells: cells.len(),
        ..SolverRules::default()
    };
    let mut bad = Vec::with_capacity(cells.len());
    let mut volumes = Vec::with_capacity(cells.len());
    let mut centres = Vec::with_capacity(cells.len());
    for part in &parts {
        out.maximum_warping = out.maximum_warping.max(part.warping);
        out.open_cells += part.counts[0];
        out.nonpositive_volume += part.counts[1];
        out.negative_pyramids += part.counts[2];
        out.tangled_cells += part.counts[3];
        bad.extend_from_slice(&part.bad);
        volumes.extend_from_slice(&part.volumes);
        centres.extend_from_slice(&part.centres);
    }
    let centres = &centres;
    let turned_parts = chunked(parts.len(), 1, |range| {
        let mut worst = 0.0_f64;
        let mut turned = Vec::new();
        let mut layer_faces = LayerFaces::default();
        for part in &parts[range] {
            for &(owner, neighbour, area) in &part.shared {
                let (degrees, back) = non_orthogonality(centres[neighbour] - centres[owner], area);
                worst = worst.max(degrees);
                match (cells[owner].layer, cells[neighbour].layer) {
                    (0, _) | (_, 0) => {}
                    (a, b) if a == b => layer_faces.beside.add(degrees),
                    _ => layer_faces.over.add(degrees),
                }
                if back {
                    turned.extend([owner, neighbour]);
                }
            }
            for &(owner, area, c) in &part.boundary {
                let (degrees, back) = non_orthogonality(c - centres[owner], area);
                worst = worst.max(degrees);
                if back {
                    turned.push(owner);
                }
            }
        }
        (worst, turned, layer_faces)
    })?;
    let mut turned = vec![false; cells.len()];
    for (worst, ids, layer_faces) in turned_parts {
        out.layer_faces.beside.join(&layer_faces.beside);
        out.layer_faces.over.join(&layer_faces.over);
        out.maximum_non_orthogonality = out.maximum_non_orthogonality.max(worst);
        for id in ids {
            turned[id] = true;
        }
    }
    out.faces_turned_away = turned.iter().filter(|&&t| t).count();
    let mut failing = Vec::new();
    let mut buffer = Rings::default();
    for (id, ((b, t), cell)) in bad.iter().zip(&turned).zip(cells).enumerate() {
        if *b || *t {
            out.failing_cells += 1;
            out.failing_layer_cells += usize::from(cell.layer > 0);
            failing.push((id, table.neighbours(id, &cell.element, &mut buffer)));
        }
    }
    Ok((out, volumes, failing))
}

/// A merged face: the cell across (none on the boundary), area vector and
/// centre.
pub(super) type MergedFace = (Option<usize>, Vec3, Vec3);

/// One cell as the solver sees it after the hand-off: its verdict and its
/// faces, those it shares with one neighbour merged into one polygon.
pub(super) fn exported_cell(
    p: &[Vec3],
    table: &FaceTable,
    cells: &[Cell],
    id: usize,
) -> (Verdict, Vec<MergedFace>) {
    let mut exported = Exported::default();
    let verdict = exported.evaluate(p, table, id, &cells[id].element);
    let faces = exported
        .across
        .iter()
        .zip(&exported.geometry)
        .map(|(&n, &(area, c))| (n, area, c))
        .collect();
    (verdict, faces)
}

/// The interior faces of a mesh as exported (once per cell pair) whose
/// non-orthogonality is above a limit, with every cell's centre.
pub(super) struct FaceScan {
    pub centres: Vec<Vec3>,
    /// (degrees, owner, neighbour, face centre), largest first.
    pub above: Vec<(f64, usize, usize, Vec3)>,
    /// Largest non-orthogonality of an interior face, degrees.
    pub worst: f64,
}

/// See [`FaceScan`]; on all cores.
pub(super) fn scan_faces(
    p: &[Vec3],
    cells: &[Cell],
    table: &FaceTable,
    above: f64,
) -> Result<FaceScan, String> {
    let parts = chunked(cells.len(), CHECK_CHUNK, |range| {
        let mut exported = Exported::default();
        let mut centres = Vec::with_capacity(range.len());
        let mut shared = Vec::new();
        for id in range {
            let verdict = exported.evaluate(p, table, id, &cells[id].element);
            centres.push(verdict.centre);
            for (n, &(area, c)) in exported.across.iter().zip(&exported.geometry) {
                if let Some(other) = *n
                    && other > id
                {
                    shared.push((id, other, area, c));
                }
            }
        }
        (centres, shared)
    })?;
    let mut centres = Vec::with_capacity(cells.len());
    let mut shared = Vec::new();
    for (c, s) in parts {
        centres.extend(c);
        shared.extend(s);
    }
    let mut worst = 0.0_f64;
    let mut out = Vec::new();
    for (a, b, area, c) in shared {
        let (degrees, _) = non_orthogonality(centres[b] - centres[a], area);
        worst = worst.max(degrees);
        if degrees > above {
            out.push((degrees, a, b, c));
        }
    }
    out.sort_unstable_by(|x, y| y.0.total_cmp(&x.0));
    Ok(FaceScan {
        centres,
        above: out,
        worst,
    })
}

/// The solver rules on the mesh as exported, kept up to date while cells
/// are split: after a change only the cells whose verdict can change are
/// checked again (those within two face neighbours of a changed cell), with
/// the same verdicts as a check of the whole mesh.
pub(super) struct ExportedCheck {
    table: FaceTable,
    /// The failing cells, each with the cells it shares a face with.
    failing: BTreeMap<usize, Vec<usize>>,
    /// Cells whose faces changed, and the cells that share those faces.
    touched: BTreeSet<usize>,
}

impl ExportedCheck {
    /// `canon`: see [`FaceTable::canon`].
    #[cfg(test)]
    pub(super) fn new(
        p: &[Vec3],
        cells: &[Cell],
        canon: Option<Vec<usize>>,
    ) -> Result<Self, String> {
        Self::new_joined(p, cells, canon, &[], &HashSet::new())
    }

    /// [`ExportedCheck::new`] where the boundary faces of the patches
    /// `joined` are shared with the cells of a block that is added later,
    /// each cell here with one cell there (see [`FaceTable::joined`]).
    pub(super) fn new_joined(
        p: &[Vec3],
        cells: &[Cell],
        canon: Option<Vec<usize>>,
        boundary: &[BoundaryFace],
        joined: &HashSet<usize>,
    ) -> Result<Self, String> {
        let mut table = FaceTable::new_mapped(cells, canon)?;
        for face in boundary.iter().filter(|f| joined.contains(&f.patch)) {
            table.join(&face.nodes, face.patch);
        }
        let (rules, _, failing) = solver_rules_on(p, cells, &table)?;
        if crate::trace_enabled() && rules.failing_cells > 0 {
            eprintln!(
                "kofl trace: first check: {} of {} cells fail ({} in layers; open {}, volume {}, pyramids {}, turned away {}, tangled {})",
                rules.failing_cells,
                rules.cells,
                rules.failing_layer_cells,
                rules.open_cells,
                rules.nonpositive_volume,
                rules.negative_pyramids,
                rules.faces_turned_away,
                rules.tangled_cells
            );
        }
        Ok(Self {
            table,
            failing: failing.into_iter().collect(),
            touched: BTreeSet::new(),
        })
    }

    pub(super) fn failing(&self) -> &BTreeMap<usize, Vec<usize>> {
        &self.failing
    }

    /// The face table of the mesh as it is now.
    pub(super) fn table(&self) -> &FaceTable {
        &self.table
    }

    /// One cell as exported now: see [`exported_cell`].
    pub(super) fn exported_cell(
        &self,
        p: &[Vec3],
        cells: &[Cell],
        id: usize,
    ) -> (Verdict, Vec<MergedFace>) {
        exported_cell(p, &self.table, cells, id)
    }

    /// The cells that share a face with cell `id` now, ascending.
    pub(super) fn neighbours_of(&self, cells: &[Cell], id: usize) -> Vec<usize> {
        self.table
            .neighbours(id, &cells[id].element, &mut Rings::default())
    }

    /// Call with the old element before cell `id` changes.
    pub(super) fn remove(&mut self, id: usize, element: &Element) {
        let others = self.table.update(id, element, false);
        self.touched.insert(id);
        self.touched.extend(others);
    }

    /// Call with the boundary faces a split added, see
    /// [`ExportedCheck::new_joined`].
    pub(super) fn join(&mut self, boundary: &[BoundaryFace], joined: &HashSet<usize>) {
        for face in boundary.iter().filter(|f| joined.contains(&f.patch)) {
            self.table.join(&face.nodes, face.patch);
        }
    }

    /// Call with the new element after cell `id` changed or was added.
    pub(super) fn insert(&mut self, id: usize, element: &Element) {
        let others = self.table.update(id, element, true);
        self.touched.insert(id);
        self.touched.extend(others);
    }

    /// Checks again every cell whose verdict the changes since the last call
    /// can have changed, on all cores.
    pub(super) fn recheck(&mut self, p: &[Vec3], cells: &[Cell]) -> Result<(), String> {
        let touched: Vec<usize> = std::mem::take(&mut self.touched).into_iter().collect();
        let table = &self.table;
        // the face neighbours of each cell of `ids`, in that order
        let around = |ids: &[usize]| -> Result<Vec<Vec<usize>>, String> {
            let parts = chunked(ids.len(), RECHECK_CHUNK, |range| {
                let mut buffer = Rings::default();
                ids[range]
                    .iter()
                    .map(|&s| table.neighbours(s, &cells[s].element, &mut buffer))
                    .collect::<Vec<_>>()
            })?;
            Ok(parts.into_iter().flatten().collect())
        };
        let mut dirty: BTreeSet<usize> = touched.iter().copied().collect();
        dirty.extend(around(&touched)?.into_iter().flatten());
        let dirty: Vec<usize> = dirty.into_iter().collect();
        let next = around(&dirty)?;
        let mut needed: BTreeSet<usize> = dirty.iter().copied().collect();
        needed.extend(next.iter().flatten().copied());
        let needed: Vec<usize> = needed.into_iter().collect();
        let parts = chunked(needed.len(), RECHECK_CHUNK, |range| {
            let mut exported = Exported::default();
            needed[range]
                .iter()
                .map(|&id| {
                    let v = exported.evaluate(p, table, id, &cells[id].element);
                    let faces: Vec<MergedFace> = exported
                        .across
                        .iter()
                        .zip(&exported.geometry)
                        .map(|(&n, &(area, c))| (n, area, c))
                        .collect();
                    (v, faces)
                })
                .collect::<Vec<_>>()
        })?;
        let verdicts: Vec<(Verdict, Vec<MergedFace>)> = parts.into_iter().flatten().collect();
        let verdict = |id: usize| needed.binary_search(&id).ok().map(|i| &verdicts[i]);
        for (&x, neighbours) in dirty.iter().zip(next) {
            let Some((own, faces)) = verdict(x) else {
                return Err(format!("cell {x} missing from the re-check"));
            };
            let mut fails = own.bad();
            for &(n, area, c) in faces {
                fails |= match n {
                    None => non_orthogonality(c - own.centre, area).1,
                    Some(y) if y > x => verdict(y).is_none_or(|(theirs, _)| {
                        non_orthogonality(theirs.centre - own.centre, area).1
                    }),
                    Some(_) => false,
                };
            }
            // faces whose owner is a neighbour with a lower id
            for &y in neighbours.iter().filter(|&&y| y < x) {
                fails |= verdict(y).is_none_or(|(theirs, their_faces)| {
                    their_faces.iter().any(|&(n, area, _)| {
                        n == Some(x) && non_orthogonality(own.centre - theirs.centre, area).1
                    })
                });
            }
            if fails {
                self.failing.insert(x, neighbours);
            } else {
                self.failing.remove(&x);
            }
        }
        Ok(())
    }
}

fn det(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    a.cross(b).dot(c)
}

/// At fixed height the linear-wedge determinant is affine over the reference
/// triangle. On each of its three vertical edges it is quadratic in height.
/// Integrate that polynomial exactly to obtain the physical wedge volume.
pub(super) fn wedge(p: [Vec3; 6]) -> (f64, f64, [f64; 2]) {
    let [a, b, c, d, e, f] = p;
    let (u, v) = (b - a, c - a);
    let (du, dv) = ((e - d) - u, (f - d) - v);
    let normal = u.cross(v) / u.cross(v).length();
    let mut minimum = f64::INFINITY;
    let mut volume = 0.0;
    let mut thickness = [f64::INFINITY, f64::NEG_INFINITY];
    for w in [d - a, e - b, f - c] {
        let (q, l, h) = (det(du, dv, w), det(du, v, w) + det(u, dv, w), det(u, v, w));
        minimum = minimum.min(h).min(q + l + h);
        if q > 0.0 {
            let t = -l / (2.0 * q);
            if (0.0..1.0).contains(&t) {
                minimum = minimum.min((q * t + l) * t + h);
            }
        }
        volume += (h + l * 0.5 + q / 3.0) / 6.0;
        thickness[0] = thickness[0].min(w.dot(normal));
        thickness[1] = thickness[1].max(w.dot(normal));
    }
    (minimum, volume, thickness)
}

fn same_ring(a: &[usize], b: &[usize], reverse: bool) -> bool {
    let n = a.len();
    b.len() == n
        && a.iter().position(|v| *v == b[0]).is_some_and(|start| {
            (0..n).all(|i| a[(start + if reverse { n - i } else { i }) % n] == b[i])
        })
}
/// A face counts as planar when its corners are within this share of its
/// size of the fitted plane. Such a face is fanned from its vertex mean, as
/// FoehnCraft does with every face, so the checked volume is the solver's.
/// The core welds points up to 1e-10 of the model size apart, which moves a
/// corner of a small face by more than 1e-10 of that face's size.
const PLANAR_SHARE: f64 = 1e-7;

/// Two-point Gauss rule on [0, 1].
const GAUSS: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];

/// A face integrated from `origin`: (six times the cone volume, area), and
/// whether every part of it is seen strictly from the front.
///
/// Planar polygons are fanned from their vertex mean, as FoehnCraft does. A
/// quadrilateral that is not planar is the bilinear patch of a layer prism
/// side (as in a linear wedge); its cone volume is integrated exactly by the
/// 2×2 Gauss rule (the integrand has degree two per parameter).
pub(super) fn face_integral(
    points: &[Vec3],
    face: &[usize],
    origin: Vec3,
) -> Result<(f64, f64, bool), &'static str> {
    let (newell, centre) = super::convex::ring_plane(points, face);
    let norm = newell.length();
    if norm.is_nan() || norm <= 0.0 {
        return Err("degenerate polyhedron face");
    }
    let unit = super::convex::fitted_normal(points, face, newell, centre);
    let diameter = face
        .iter()
        .map(|&v| (points[v] - centre).length())
        .fold(0.0, f64::max);
    let coordinate_scale = centre.max_abs_component().max(diameter);
    // a triangle is planar; on a sliver its Newell normal is too inaccurate
    // for the offset test
    let planar = face.len() == 3
        || face.iter().all(|&v| {
            (points[v] - centre).dot(unit).abs()
                <= PLANAR_SHARE * diameter + 256.0 * f64::EPSILON * coordinate_scale
        });
    if !planar {
        if face.len() != 4 {
            return Err("nonplanar polyhedron face");
        }
        let [p0, p1, p2, p3] = [0, 1, 2, 3].map(|i| points[face[i]]);
        let mut v6 = 0.0;
        let mut area = 0.0;
        let mut front = true;
        let at = |u: f64, v: f64| {
            let x = p0 * ((1. - u) * (1. - v))
                + p1 * (u * (1. - v))
                + p2 * (u * v)
                + p3 * ((1. - u) * v);
            let xu = (p1 - p0) * (1. - v) + (p2 - p3) * v;
            let xv = (p3 - p0) * (1. - u) + (p2 - p1) * u;
            (x, xu.cross(xv))
        };
        for &u in &GAUSS {
            for &v in &GAUSS {
                let (x, n) = at(u, v);
                // 2 = 6 / 3 for the cone, 1/4 for the Gauss weights
                v6 += 0.5 * (x - origin).dot(n);
                area += 0.25 * n.length();
                front &= (x - origin).dot(n) > 0.0;
            }
        }
        for (u, v) in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] {
            let (x, n) = at(u, v);
            front &= (x - origin).dot(n) > 0.0;
        }
        return Ok((v6, area, front));
    }
    let mut v6 = 0.0;
    let mut area = 0.0;
    let mut front = true;
    for k in 0..face.len() {
        let (a, b) = (points[face[k]], points[face[(k + 1) % face.len()]]);
        let cross = (a - centre).cross(b - centre);
        let signed = cross.dot(centre - origin);
        front &= signed > 0.0 && cross.dot(newell) > 0.0;
        v6 += signed;
        area += 0.5 * cross.length();
    }
    Ok((v6, area, front))
}

/// Integrate the oriented shell from its certified interior point. The expected
/// volume is computed independently from the source tetrahedron partitions.
/// Every edge used twice in opposite directions, Euler characteristic 2.
fn shell_closed(poly: &Polyhedron) -> Result<(), &'static str> {
    let mut edges = HashMap::<(usize, usize), (usize, i32)>::new();
    for face in poly.faces.iter() {
        for (a, b) in face.iter().zip(face.iter().cycle().skip(1)) {
            let e = edges.entry((a.min(b), a.max(b))).or_default();
            e.0 += 1;
            e.1 += if a < b { 1 } else { -1 };
        }
    }
    if edges.values().any(|&use_count| use_count != (2, 0))
        || poly.nodes.len() + poly.faces.len() != edges.len() + 2
    {
        return Err("open or nonmanifold polyhedron shell");
    }
    Ok(())
}

fn poly_volume(poly: &Polyhedron, points: &[Vec3]) -> Result<(f64, f64), &'static str> {
    let mut volume = 0.0;
    let mut area = 0.0;
    let mut ring = Vec::new();
    for face in poly.faces.iter() {
        let (v6, a, front) = face_integral(points, face.read_into(&mut ring), poly.interior)?;
        if !v6.is_finite() || !front {
            return Err("inverted face or invalid polyhedron kernel");
        }
        volume += v6 / 6.0;
        area += a;
    }
    shell_closed(poly)?;
    if !volume.is_finite() || (volume / poly.expected_volume - 1.0).abs() > 1e-8 {
        return Err("polyhedron shell volume differs from its source partition");
    }
    Ok((
        volume,
        (36. * std::f64::consts::PI).cbrt() * volume.cbrt().powi(2) / area,
    ))
}

/// Relative area and volume tolerance of a build with a curved patch
/// without layers (see [`check_with_interface_count`]): about (t / R)^2
/// for a layer stack of height t sliding on a patch of radius R. Such a
/// patch is the cut of an opening slab ([`super::opening_slab`]), inside
/// the domain; the finished mesh is checked against the STL again.
const CURVED_SLIP_TOLERANCE: f64 = 1e-3;

/// Whether two edge-adjacent facets of one patch without layers turn
/// against each other (the patch is curved).
fn curved_slip(surface: &ClosedSurface, patches: &[usize]) -> bool {
    let facets = surface.facets();
    let mut by_edge = std::collections::HashMap::new();
    for (f, facet) in facets.iter().enumerate() {
        if !super::is_slip(patches[f]) {
            continue;
        }
        let [a, b, c] = facet.triangle.vertices;
        for e in [(a, b), (b, c), (c, a)] {
            by_edge.insert(e, f);
        }
    }
    by_edge.iter().any(|(&(a, b), &f)| {
        by_edge.get(&(b, a)).is_some_and(|&g| {
            patches[g] == patches[f]
                && facets[f].plane.normal().dot(facets[g].plane.normal())
                    < 1.0 - super::front::PORT_NORMAL_SLACK
        })
    })
}

/// Area of a boundary face from its vector area. For a planar face this is
/// the area also when the face is not convex, where a sum of unsigned fan
/// triangles counts a notch twice.
fn boundary_area(p: &[Vec3], nodes: &[usize]) -> f64 {
    let a = p[nodes[0]];
    nodes[1..]
        .windows(2)
        .fold(Vec3::ZERO, |s, w| s + (p[w[0]] - a).cross(p[w[1]] - a))
        .length()
        * 0.5
}

/// Pairs every face: each boundary face with its owner and the same winding,
/// each interior face with exactly one other cell and the opposite winding.
/// Returns the number of faces between a layer cell and a core cell. The
/// faces are split into shards by hash, one thread each.
fn pair_faces(cells: &[Cell], boundary: &[BoundaryFace]) -> Result<usize, String> {
    // sized for every face up front: growing the maps cost more than the
    // lookups on a million-cell mesh
    let faces: usize = cells.iter().map(|c| face_count(&c.element)).sum();
    let shape = Shards::for_faces(faces / 2);
    let results = chunked(shape.workers, 1, |range| -> Result<usize, String> {
        let worker = range.start;
        // the faces of one shard: the boundary faces not met yet, the faces
        // met once so far with their (cell, face index, layer), and the
        // faces met as often as they may be
        struct Part<'a> {
            exterior: KeyMap<&'a BoundaryFace>,
            pending: KeyMap<(usize, usize, usize)>,
            complete: KeySet,
        }
        let mut parts: Vec<Part> = (0..shape.maps())
            .map(|slot| shape.room_of(slot))
            .map(|room| Part {
                exterior: KeyMap::default(),
                pending: KeyMap::with_capacity_and_hasher(room / 2, Default::default()),
                complete: KeySet::with_capacity_and_hasher(room, Default::default()),
            })
            .collect();
        for face in boundary {
            let k = FaceKey::new(&face.nodes);
            if let Some(part) = shape.mine(&k, worker).and_then(|at| parts.get_mut(at))
                && part.exterior.insert(k, face).is_some()
            {
                return Err("duplicate outer boundary face".into());
            }
        }
        let (mut rings, mut earlier) = (Rings::default(), Rings::default());
        let mut prism_core_faces = 0;
        for (id, cell) in cells.iter().enumerate() {
            rings.load(&cell.element);
            for (index, ring) in rings.iter().enumerate() {
                let k = FaceKey::new(ring);
                let Some(part) = shape.mine(&k, worker).and_then(|at| parts.get_mut(at)) else {
                    continue;
                };
                if part.complete.contains(&k) {
                    return Err("too many incidences on one face".into());
                }
                if let Some(face) = part.exterior.remove(&k) {
                    part.complete.insert(k);
                    if id != face.owner || !same_ring(&face.nodes, ring, false) {
                        return Err("incorrect boundary owner or winding".into());
                    }
                } else if let Some((previous, at, other_layer)) = part.pending.remove(&k) {
                    if (other_layer == 0) != (cell.layer == 0) {
                        prism_core_faces += 1;
                    }
                    part.complete.insert(k);
                    if !same_ring(
                        ring_of(&cells[previous].element, at, &mut earlier),
                        ring,
                        true,
                    ) {
                        return Err("interior face has inconsistent winding".into());
                    }
                } else {
                    part.pending.insert(k, (id, index, cell.layer));
                }
            }
        }
        if parts
            .iter()
            .any(|part| !part.pending.is_empty() || !part.exterior.is_empty())
        {
            return Err("unpaired interior or missing exterior face".into());
        }
        Ok(prism_core_faces)
    })?;
    results.into_iter().sum()
}

/// What corners moved onto the exact wall add to the volume inside the
/// surface and to the area of every patch (by id less one).
pub(super) struct SurfaceChange {
    pub volume: f64,
    pub areas: Vec<f64>,
}

pub(super) fn check_with_interface_count(
    surface: &ClosedSurface,
    patches: &[usize],
    p: &[Vec3],
    cells: &[Cell],
    boundary: &[BoundaryFace],
    layers: usize,
    expected_interfaces: usize,
) -> Result<Measurements, String> {
    check_welded(
        surface,
        patches,
        p,
        cells,
        boundary,
        layers,
        expected_interfaces,
        (None, &HashSet::new()),
        None,
    )
}

/// [`check_with_interface_count`] with the solver rules taken on the mesh
/// as exported when sides are welded after the build (`canon`, see
/// [`FaceTable::canon`]): a face on a welded side is a face between two
/// cells, not a boundary face. `joined`: see [`ExportedCheck::new_joined`].
#[allow(clippy::too_many_arguments)]
pub(super) fn check_welded(
    surface: &ClosedSurface,
    patches: &[usize],
    p: &[Vec3],
    cells: &[Cell],
    boundary: &[BoundaryFace],
    layers: usize,
    expected_interfaces: usize,
    (canon, joined): (Option<Vec<usize>>, &HashSet<usize>),
    change: Option<&SurfaceChange>,
) -> Result<Measurements, String> {
    let started = std::time::Instant::now();
    // The faces a cell shares with a block that is added later are joined
    // into one polygon for the rules, and a joined face on a curved side
    // gives the cell a little less volume, which the cell of the block
    // across gains. The volume that is compared with the surface is that
    // of the cells with those faces as they are.
    let unjoined: Option<f64> = if joined.is_empty() {
        None
    } else {
        let table = FaceTable::new_mapped(cells, canon.clone())?;
        Some(solver_rules_on(p, cells, &table)?.1.iter().sum())
    };
    let (solver_rules, solver_volumes, _) = if canon.is_some() || !joined.is_empty() {
        let mut table = FaceTable::new_mapped(cells, canon)?;
        for face in boundary.iter().filter(|f| joined.contains(&f.patch)) {
            table.join(&face.nodes, face.patch);
        }
        solver_rules_on(p, cells, &table)?
    } else {
        solver_rules_and_volumes(p, cells)?
    };
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: solver rules ({:.2} s): {} of {} cells fail ({} in layers; open {}, volume {}, pyramids {}, turned away {}, tangled {}), max non-orthogonality {:.2}°",
            started.elapsed().as_secs_f64(),
            solver_rules.failing_cells,
            solver_rules.cells,
            solver_rules.failing_layer_cells,
            solver_rules.open_cells,
            solver_rules.nonpositive_volume,
            solver_rules.negative_pyramids,
            solver_rules.faces_turned_away,
            solver_rules.tangled_cells,
            solver_rules.maximum_non_orthogonality
        );
    }
    if solver_rules.failing_cells > 0 {
        // Name the likely cause in plain words when layer cells fail.
        let hint = if solver_rules.failing_layer_cells > 0 {
            "; wall layer collision or fold: thinner or fewer layers help"
        } else {
            ""
        };
        return Err(format!(
            "{} of {} cells fail the solver rules ({} in layers; open {}, volume {}, pyramids {}, turned away {}, tangled {}){hint}",
            solver_rules.failing_cells,
            solver_rules.cells,
            solver_rules.failing_layer_cells,
            solver_rules.open_cells,
            solver_rules.nonpositive_volume,
            solver_rules.negative_pyramids,
            solver_rules.faces_turned_away,
            solver_rules.tangled_cells
        ));
    }
    let ruled = std::time::Instant::now();
    let ids = patches.iter().copied().max().unwrap_or(0).max(super::WALL);
    let mut areas = vec![0.; ids];
    let mut port_layer_areas = [vec![0.; layers + 1], vec![0.; layers + 1]];
    for face in boundary {
        let area = boundary_area(p, &face.nodes);
        *areas
            .get_mut(face.patch.wrapping_sub(1))
            .ok_or("boundary face with an unknown patch")? += area;
        if face.patch <= 2 {
            port_layer_areas[face.patch - 1][cells[face.owner].layer] += area;
        }
    }
    let mut expected = vec![0.; ids];
    let scale = surface.bounds().extent().max_abs_component();
    for (facet, &patch) in surface.facets().iter().zip(patches) {
        expected[patch - 1] += facet.normalized_area * scale * scale;
    }
    if let Some(c) = change {
        for (e, a) in expected.iter_mut().zip(&c.areas) {
            *e += a;
        }
    }
    // Where a patch without layers is curved (the cut of an opening slab),
    // the vertices that slide on it move along its tangent plane, and the
    // border vertices between it and a planar one along a chord of their
    // curved border: the patches without layers and the volume change by
    // second-order amounts.
    let curved = curved_slip(surface, patches);
    let slip_tolerance = if curved { CURVED_SLIP_TOLERANCE } else { 1e-9 };
    for (i, (&a, &e)) in areas.iter().zip(&expected).enumerate() {
        if a == 0. && e == 0. {
            continue; // an id no facet uses (no inlet cap, say)
        }
        let tolerance = if super::is_slip(i + 1) {
            slip_tolerance
        } else {
            1e-9
        };
        if !a.is_finite() || !e.is_finite() || e <= 0. || (a / e - 1.).abs() >= tolerance {
            return Err(format!(
                "patch {} area {a} differs from STL area {e}",
                i + 1
            ));
        }
    }
    // The solver rules decided above; the element measures are quality
    // reports only, taken on all cores.
    struct Report {
        minimum_j: f64,
        minimum_kernel_clearance: f64,
        normal_thickness_ranges: Vec<[f64; 2]>,
        minimum_tet_mean_ratio: f64,
        tetrahedra_below_mean_ratio_0_1: usize,
        sphericities: Vec<f64>,
    }
    let reports = chunked(cells.len(), CHECK_CHUNK, |range| {
        let mut r = Report {
            minimum_j: f64::INFINITY,
            minimum_kernel_clearance: f64::INFINITY,
            normal_thickness_ranges: vec![[f64::INFINITY, 0.0_f64]; layers],
            minimum_tet_mean_ratio: 1.0_f64,
            tetrahedra_below_mean_ratio_0_1: 0,
            sphericities: Vec::new(),
        };
        for cell in &cells[range] {
            match cell.element {
                Element::Polyhedron(ref poly) if poly.prism.is_some() => {
                    for w in poly.prism.iter().flatten() {
                        let (jac, _, range) = wedge(w.map(|v| p[v]));
                        r.minimum_j = r.minimum_j.min(jac);
                        if let Some(t) = cell
                            .layer
                            .checked_sub(1)
                            .and_then(|l| r.normal_thickness_ranges.get_mut(l))
                        {
                            t[0] = t[0].min(range[0]);
                            t[1] = t[1].max(range[1]);
                        }
                    }
                }
                Element::Polyhedron(ref poly) => {
                    if cell.layer == 0
                        && let Ok((_, sphericity)) = poly_volume(poly, p)
                    {
                        r.sphericities.push(sphericity);
                    }
                }
                Element::Tet(n) => {
                    let [o, a, b, c] = n.map(|v| p[v]);
                    let determinant = det(b - a, c - a, a - o);
                    let clearance = determinant / (b - a).cross(c - a).length();
                    r.minimum_kernel_clearance = r.minimum_kernel_clearance.min(clearance);
                    let squared_edges = [b - a, c - b, a - c, a - o, b - o, c - o]
                        .iter()
                        .map(|e| e.dot(*e))
                        .sum::<f64>();
                    let mean_ratio = 12.0 * (determinant / 2.0).cbrt().powi(2) / squared_edges;
                    r.minimum_tet_mean_ratio = r.minimum_tet_mean_ratio.min(mean_ratio);
                    r.tetrahedra_below_mean_ratio_0_1 += usize::from(mean_ratio < 0.1);
                }
                Element::Wedge(n) => {
                    let (jac, _, range) = wedge(n.map(|v| p[v]));
                    r.minimum_j = r.minimum_j.min(jac);
                    let t = &mut r.normal_thickness_ranges[cell.layer - 1];
                    t[0] = t[0].min(range[0]);
                    t[1] = t[1].max(range[1]);
                }
            }
        }
        r
    })?;
    let mut minimum_j = f64::INFINITY;
    let mut minimum_kernel_clearance = f64::INFINITY;
    let mut normal_thickness_ranges = vec![[f64::INFINITY, 0.0_f64]; layers];
    let mut minimum_tet_mean_ratio = 1.0_f64;
    let mut tetrahedra_below_mean_ratio_0_1 = 0;
    let mut sphericities = Vec::new();
    for r in reports {
        minimum_j = minimum_j.min(r.minimum_j);
        minimum_kernel_clearance = minimum_kernel_clearance.min(r.minimum_kernel_clearance);
        for (all, part) in normal_thickness_ranges
            .iter_mut()
            .zip(&r.normal_thickness_ranges)
        {
            all[0] = all[0].min(part[0]);
            all[1] = all[1].max(part[1]);
        }
        minimum_tet_mean_ratio = minimum_tet_mean_ratio.min(r.minimum_tet_mean_ratio);
        tetrahedra_below_mean_ratio_0_1 += r.tetrahedra_below_mean_ratio_0_1;
        sphericities.extend(r.sphericities);
    }
    let measured = std::time::Instant::now();
    let mut minimum_volume = f64::INFINITY;
    let mut volume = 0.;
    for (id, &value) in solver_volumes.iter().enumerate() {
        if !value.is_finite() || value <= 0. {
            return Err(format!(
                "nonpositive or unrepresentable volume at cell {id}"
            ));
        }
        volume += value;
        minimum_volume = minimum_volume.min(value);
    }
    let prism_core_faces = pair_faces(cells, boundary)?;
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: measures {:.2} s, face pairing {:.2} s",
            (measured - ruled).as_secs_f64(),
            measured.elapsed().as_secs_f64()
        );
    }
    let enclosed = surface.volume() + change.map_or(0.0, |c| c.volume);
    let filled = unjoined.unwrap_or(volume);
    if !volume.is_finite() || (filled / enclosed - 1.).abs() >= slip_tolerance {
        return Err(format!(
            "mesh volume {volume} differs from STL volume {enclosed}"
        ));
    }
    // every layer reaches each cap the surface has
    let has_cap = |id: usize| patches.contains(&id);
    if port_layer_areas
        .iter()
        .enumerate()
        .any(|(i, a)| has_cap(i + 1) && a.iter().any(|v| *v <= 0.))
    {
        return Err("a layer does not reach both ports".into());
    }
    if layers > 0 && prism_core_faces != expected_interfaces {
        return Err("incomplete prism-to-core interface".into());
    }
    sphericities.sort_unstable_by(f64::total_cmp);
    let core_sphericity = (!sphericities.is_empty()).then(|| {
        let n = sphericities.len() - 1;
        [sphericities[0], sphericities[n / 20], sphericities[n / 2]]
    });
    Ok(Measurements {
        core_sphericity,
        prism_core_faces,
        minimum_tet_mean_ratio,
        tetrahedra_below_mean_ratio_0_1,
        volume,
        minimum_volume,
        minimum_wedge_jacobian: minimum_j.is_finite().then_some(minimum_j),
        areas,
        port_layer_areas,
        normal_thickness_ranges,
        minimum_kernel_clearance,
        solver_rules,
        merge: None,
        wall_corners: None,
        growth: None,
    })
}

/// Volume of a closed cell shell as the solver takes it (see
/// [`fan_volume_centre`]).
pub(super) fn shell_volume(p: &[Vec3], faces: &[Vec<usize>]) -> f64 {
    let mut rings = Rings::default();
    for r in faces {
        rings.push(r);
    }
    fan_volume_centre(p, &rings).0
}

/// What [`check_edited`] measured.
pub(super) struct EditCheck {
    pub solver_rules: SolverRules,
    pub volume: f64,
    pub minimum_volume: f64,
    /// Boundary area of every patch id, indexed by id - 1.
    pub areas: Vec<f64>,
}

/// The checks after a finished mesh was edited in place (a shell imprint),
/// where no source surface is left to compare with: every cell passes the
/// solver rules, every interior face is used by exactly two cells in
/// opposite order, every boundary face once, by its owner, in its owner's
/// order, and every volume is positive.
pub(super) fn check_edited(
    p: &[Vec3],
    cells: &[Cell],
    boundary: &[BoundaryFace],
    patch_count: usize,
) -> Result<EditCheck, String> {
    check_edited_joined(p, cells, boundary, &[], patch_count)
}

/// [`check_edited`] with the boundary faces joined per cell across as the
/// hand-off will write them, see [`failing_cells_joined`].
pub(super) fn check_edited_joined(
    p: &[Vec3],
    cells: &[Cell],
    boundary: &[BoundaryFace],
    groups: &[Option<usize>],
    patch_count: usize,
) -> Result<EditCheck, String> {
    let table = joined_table(cells, boundary, groups)?;
    let (solver_rules, volumes, _) = solver_rules_on(p, cells, &table)?;
    if solver_rules.failing_cells > 0 {
        return Err(format!(
            "{} of {} cells fail the solver rules after the edit (open {}, volume {}, pyramids {}, turned away {}, tangled {})",
            solver_rules.failing_cells,
            solver_rules.cells,
            solver_rules.open_cells,
            solver_rules.nonpositive_volume,
            solver_rules.negative_pyramids,
            solver_rules.faces_turned_away,
            solver_rules.tangled_cells
        ));
    }
    let mut areas = vec![0.0; patch_count];
    let mut exterior: KeyMap<&BoundaryFace> = KeyMap::default();
    for face in boundary {
        if exterior.insert(FaceKey::new(&face.nodes), face).is_some() {
            return Err("duplicate boundary face".into());
        }
        *areas
            .get_mut(face.patch.wrapping_sub(1))
            .ok_or("boundary face with an unknown patch")? += boundary_area(p, &face.nodes);
    }
    let mut pending: KeyMap<(usize, usize)> = KeyMap::default();
    let (mut rings, mut earlier) = (Rings::default(), Rings::default());
    for (id, cell) in cells.iter().enumerate() {
        rings.load(&cell.element);
        for (index, ring) in rings.iter().enumerate() {
            let k = FaceKey::new(ring);
            if let Some(face) = exterior.remove(&k) {
                if id != face.owner || !same_ring(&face.nodes, ring, false) {
                    return Err("incorrect boundary owner or winding".into());
                }
            } else if let Some((previous, at)) = pending.remove(&k) {
                earlier.load(&cells[previous].element);
                if !same_ring(earlier.get(at), ring, true) {
                    return Err("interior face has inconsistent winding".into());
                }
            } else {
                pending.insert(k, (id, index));
            }
        }
    }
    if !pending.is_empty() || !exterior.is_empty() {
        return Err(format!(
            "{} unpaired interior and {} unmatched boundary faces",
            pending.len(),
            exterior.len()
        ));
    }
    let mut volume = 0.0;
    let mut minimum_volume = f64::INFINITY;
    for (id, &v) in volumes.iter().enumerate() {
        if !v.is_finite() || v <= 0.0 {
            return Err(format!(
                "nonpositive or unrepresentable volume at cell {id}"
            ));
        }
        volume += v;
        minimum_volume = minimum_volume.min(v);
    }
    Ok(EditCheck {
        solver_rules,
        volume,
        minimum_volume,
        areas,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cell(element: Element) -> Cell {
        Cell {
            element,
            layer: 0,
            region: 0,
        }
    }

    fn polyhedron(faces: Vec<Vec<usize>>) -> Cell {
        cell(Element::Polyhedron(Box::new(Polyhedron::new(
            faces,
            Vec3::ZERO,
            None,
            0.0,
        ))))
    }

    #[test]
    fn warped_faces_pass_the_solver_rules() {
        // a wedge whose top corner is lifted: its three side quads are not
        // flat, which the solver rules accept
        let p = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.3],
            [0., 1., 1.],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z));
        let r = solver_rules(&p, &[cell(Element::Wedge([0, 1, 2, 3, 4, 5]))]);
        assert_eq!(r.failing_cells, 0, "{r:?}");
        assert!(r.maximum_non_orthogonality < 90.0);
    }

    /// Keep rule (SW-18). Invariant: the solver rules judge a cell as it
    /// is exported, after the merge of the faces it shares with one
    /// neighbour, and count a cell that the merge tangles (CORE-09). A bar
    /// with an arrowhead section (0,0), (1,0), (d,d), (0,1) touches the
    /// cell around its outer corner with two flat faces; the hand-off
    /// makes them one bent face, fanned from (1/3, 1/2, 1/3), beyond the
    /// notch at d = 0.3: the fan passes through the two notch faces. On
    /// its own faces the bar is clean. Breaks if the tangle is tested on
    /// the faces before the merge.
    #[test]
    fn the_merge_of_two_faces_can_tangle_a_cell() {
        // sections in x and z: the bar at 0..4 (y = 0) and 4..8 (y = 1),
        // the cell around its outer corner at 8..11 and 11..14
        let bar = [(0., 0.), (1., 0.), (0.3, 0.3), (0., 1.)];
        let around = [(-0.5, -0.5), (1., -0.5), (-0.5, 1.)];
        let mut p: Vec<Vec3> = Vec::new();
        for y in [0., 1.] {
            p.extend(bar.iter().map(|&(x, z)| Vec3::new(x, y, z)));
        }
        for y in [0., 1.] {
            p.extend(around.iter().map(|&(x, z)| Vec3::new(x, y, z)));
        }
        let inner = || {
            polyhedron(vec![
                vec![0, 1, 2, 3],
                vec![7, 6, 5, 4],
                vec![1, 5, 6, 2],
                vec![2, 6, 7, 3],
                vec![0, 4, 5, 1],
                vec![3, 7, 4, 0],
            ])
        };
        let outer = polyhedron(vec![
            vec![8, 9, 1, 0, 3, 10],
            vec![13, 7, 4, 5, 12, 11],
            vec![8, 11, 12, 9],
            vec![9, 12, 5, 1],
            vec![10, 3, 7, 13],
            vec![8, 10, 13, 11],
            vec![1, 5, 4, 0],
            vec![0, 4, 7, 3],
        ]);
        let alone = solver_rules(&p, &[inner()]);
        assert_eq!(
            (alone.tangled_cells, alone.failing_cells),
            (0, 0),
            "{alone:?}"
        );
        let r = solver_rules(&p, &[inner(), outer]);
        assert_eq!((r.open_cells, r.nonpositive_volume), (0, 0), "{r:?}");
        assert_eq!(r.tangled_cells, 1, "{r:?}");
    }

    /// Keep rule (SW-18). Invariant: a tangled cell fails the solver rules
    /// on the tangle alone (CORE-09), so the mesher splits it. The cell is
    /// one of the 79 tangled cells of the engine chamber mesh of
    /// 2026-12-04 as it was exported (16 points, 8 faces, the smallest of
    /// them): closed, positive volume, every face pyramid positive, every
    /// face pointing away, and its two eight-cornered faces pass through
    /// the six-cornered one. KE1's overlap of the cell with itself was
    /// 1.2 % more than its volume. Breaks if the tangle is left out of the
    /// failing cells; no other rule sees this cell.
    #[test]
    fn a_tangled_cell_fails_the_solver_rules_on_the_tangle_alone() {
        let p: Vec<Vec3> = [
            [
                0.010244786349845322,
                0.017461836083098724,
                0.01740382525582846,
            ],
            [
                0.008968142871334519,
                0.017461836083098724,
                0.01740382525582846,
            ],
            [
                0.009497393174922661,
                0.018294035999060043,
                0.017151380171223286,
            ],
            [
                0.008895428580889679,
                0.018016636027072937,
                0.017235528532758344,
            ],
            [
                0.010720472789551332,
                0.017370231376210413,
                0.018516705532466565,
            ],
            [
                0.010599652499205836,
                0.0182577701601309,
                0.018653795781320537,
            ],
            [
                0.010301399134180083,
                0.0187473419055353,
                0.018165900767428474,
            ],
            [
                0.009470054848808683,
                0.01705426350685062,
                0.018835389917159596,
            ],
            [
                0.008894686721992465,
                0.016979475786026793,
                0.018570657953177905,
            ],
            [
                0.009710814990642126,
                0.017400766278506518,
                0.018145745440253862,
            ],
            [
                0.00949628038657684,
                0.016738295637490828,
                0.01915407430185263,
            ],
            [
                0.01006290666747034,
                0.016918405981434587,
                0.019312578137603308,
            ],
            [
                0.009784266089453389,
                0.01887363990869732,
                0.01774357887382502,
            ],
            [
                0.00926107441529597,
                0.01852068895229767,
                0.01765864046932588,
            ],
            [
                0.009431432553727961,
                0.018318839964723107,
                0.017911875596895135,
            ],
            [
                0.009872614222610307,
                0.018058786640872855,
                0.01834130314994752,
            ],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z))
        .to_vec();
        let faces: Vec<Vec<usize>> = vec![
            vec![4, 5, 15, 9, 7, 11],
            vec![2, 3, 13, 12],
            vec![0, 1, 3, 2],
            vec![0, 6, 5, 4, 11, 10, 8, 1],
            vec![0, 2, 12, 6],
            vec![8, 7, 9, 15, 14, 13, 3, 1],
            vec![11, 7, 8, 10],
            vec![6, 12, 13, 14, 15, 5],
        ];
        let r = solver_rules(&p, &[polyhedron(faces.clone())]);
        assert_eq!(
            (
                r.open_cells,
                r.nonpositive_volume,
                r.negative_pyramids,
                r.faces_turned_away
            ),
            (0, 0, 0, 0),
            "{r:?}"
        );
        assert_eq!((r.tangled_cells, r.failing_cells), (1, 1), "{r:?}");
        assert_eq!(failing_cells(&p, &[polyhedron(faces.clone())]), Ok(vec![0]));
        let shell = cell_shell(&p, &faces);
        assert!(shell.tangled && !shell.valid());
        // the faces that cross: 0 with 3, and 3 with 5
        let mut fans = crate::tangle::Shell::default();
        fans.load(&p, faces.iter().map(Vec::as_slice));
        let mut pairs: Vec<[usize; 2]> = fans.crossings().iter().map(|c| c.faces).collect();
        pairs.sort_unstable();
        pairs.dedup();
        assert_eq!(pairs, [[0, 3], [3, 5]]);
    }

    #[test]
    fn two_tetrahedra_pass_and_an_inverted_one_fails() {
        let p = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.6, 0.6, 0.6],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z));
        let good = [
            cell(Element::Tet([0, 1, 2, 3])),
            cell(Element::Tet([1, 2, 3, 4])),
        ];
        // the second tetrahedron must be oriented positively
        let r = solver_rules(&p, &good);
        assert_eq!((r.cells, r.failing_cells), (2, 0), "{r:?}");
        let inverted = [cell(Element::Tet([0, 2, 1, 3]))];
        let r = solver_rules(&p, &inverted);
        assert_eq!(r.failing_cells, 1);
        assert_eq!(r.nonpositive_volume, 1);
    }

    #[test]
    fn wedge_with_positive_end_jacobians_can_invert_halfway() {
        let points = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [-2., 0., 1.],
            [0., -1., 1.],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z));
        // J(t) = (1 - 3t)(1 - 2t), with a negative minimum at t = 5/12.
        let (minimum, volume, _) = wedge(points);
        assert!((minimum + 1.0 / 24.0).abs() < 1e-14);
        assert!(volume > 0.0);
    }

    /// Keep rule: a long thin planar face far from the origin passes the
    /// planarity check. The ring is a core face of the Manifold as built
    /// with conforming wall seeds (2.6 long, 0.00007 wide, 263 from the
    /// origin): two wall cells that barely touch over a wall vertex. Its
    /// vertices are on one plane to 1e-13, but a Newell normal from
    /// absolute coordinates is tilted by 1e-10 over the length and the
    /// offset test rejected the whole mesh. Taking the normal from a plain
    /// Newell sum again, or dropping the least-squares plane, breaks this;
    /// the fixtures of the fast run have no such face, and the Manifold
    /// build is a full-run test.
    #[test]
    fn thin_face_far_from_the_origin_is_planar() {
        let points = [
            [6.414802894970417, 262.9597716879253, 18.751259654212134],
            [6.859459004309515, 262.6533452053385, 18.034802806686436],
            [6.983285982556163, 262.5680121477317, 17.835285281547556],
            [6.997576348350637, 262.5581642080918, 17.812259778890425],
            [7.023771642070697, 262.54011220892545, 17.770052335510094],
            [7.023766730368811, 262.54005614619194, 17.77009088156666],
            [6.997572759971385, 262.5581082208852, 17.812295683907582],
            [6.983282513930192, 262.56795661671845, 17.8353207160207],
            [6.859456505831417, 262.6532936738063, 18.034834272658962],
            [6.414835399147537, 262.9597127964614, 18.751226084952386],
            [5.4468412280837315, 263.62682445664535, 20.310898102481982],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z));
        let ring: Vec<usize> = (0..points.len()).collect();
        let (newell, centre) = crate::duct::convex::ring_plane(&points, &ring);
        let unit = crate::duct::convex::fitted_normal(&points, &ring, newell, centre);
        let flatness = points
            .iter()
            .map(|&p| (p - centre).dot(unit).abs())
            .fold(0.0, f64::max);
        assert!(
            flatness < 1e-12,
            "offset from the fitted plane {flatness:e}"
        );
        // seen from a point off the plane the face integrates as planar
        let origin = centre - unit;
        let result = face_integral(&points, &ring, origin);
        let (v6, area, _) = result.expect("the face is planar");
        assert!(area > 5e-5 && area < 2e-4, "area {area:e}");
        assert!((v6.abs() / 6.0 - area / 3.0).abs() < 1e-9 * area);
    }

    /// Keep rule: the fitted plane does not hide a face that is bent. A
    /// pentagon with one corner lifted by a millionth of its size is not
    /// planar, with or without the fit; a fit that absorbed the lift (a
    /// wrong sign or axis in the tilt) would accept warped polyhedron faces
    /// everywhere, and no mesh test builds one.
    #[test]
    fn bent_face_is_still_rejected() {
        let mut points = [[0., 0.], [1., 0.], [1.4, 0.8], [0.5, 1.5], [-0.4, 0.8]]
            .map(|[x, y]| Vec3::new(100.0 + x, 200.0 + y, 50.0));
        points[2].z += 1e-6;
        let ring: Vec<usize> = (0..points.len()).collect();
        let origin = Vec3::new(100.5, 200.7, 49.0);
        assert_eq!(
            face_integral(&points, &ring, origin).err(),
            Some("nonplanar polyhedron face")
        );
    }

    /// Invariant: the area of a notched planar boundary face is its true
    /// area. Summing unsigned fan triangles from the first corner (the code
    /// before) counts the notch twice, and the patch area check then fails
    /// a valid mesh; the fixtures only have convex boundary faces.
    #[test]
    fn notched_boundary_face_has_its_true_area() {
        let v = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        let points = [v(0., 0.), v(4., 0.), v(4., 4.), v(2., 1.), v(0., 4.)];
        // square of 16 without the triangle (4,4) (2,1) (0,4) of area 6
        let area = boundary_area(&points, &[0, 1, 2, 3, 4]);
        assert!((area - 10.0).abs() < 1e-12);
    }

    /// Eight tetrahedra around the centre of an octahedron, all positive.
    fn octahedron() -> (Vec<Vec3>, Vec<Cell>) {
        let p = vec![
            Vec3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(-1., 0., 0.),
            Vec3::new(0., 1., 0.),
            Vec3::new(0., -1., 0.),
            Vec3::new(0., 0., 1.),
            Vec3::new(0., 0., -1.),
        ];
        let mut cells = Vec::new();
        for x in [1, 2] {
            for y in [3, 4] {
                for z in [5, 6] {
                    let mut t = [0, x, y, z];
                    let [o, a, b, c] = t.map(|i| p[i]);
                    if (a - o).cross(b - o).dot(c - o) < 0.0 {
                        t.swap(2, 3);
                    }
                    cells.push(cell(Element::Tet(t)));
                }
            }
        }
        (p, cells)
    }

    /// Invariant: the faces the checks read are the faces of the element,
    /// in the same order (the order decides the fan origin of the volume).
    /// Reordering a wedge's faces in `Rings::load` breaks this; the mesh
    /// tests would only see slightly different volumes.
    #[test]
    fn flat_rings_are_the_element_faces() {
        let poly = Polyhedron::new(vec![vec![0, 1, 2], vec![2, 1, 3, 4]], Vec3::ZERO, None, 1.0);
        let mut rings = Rings::default();
        for element in [
            Element::Tet([3, 1, 4, 1]),
            Element::Wedge([5, 9, 2, 6, 5, 3]),
            Element::Polyhedron(Box::new(poly)),
        ] {
            rings.load(&element);
            let flat: Vec<Vec<usize>> = rings.iter().map(<[usize]>::to_vec).collect();
            assert_eq!(flat, element.faces());
        }
    }

    /// Invariant: two faces that share an edge merge into one ring starting
    /// at the smallest vertex, and faces that do not form one loop do not
    /// merge. A merge that kept a shared edge, or started elsewhere, would
    /// change the exported faces; the duct tests see that only as changed
    /// cell counts.
    #[test]
    fn rings_merge_into_one_loop() {
        let a = vec![4, 5, 6, 7];
        let b = vec![7, 6, 8, 9];
        assert_eq!(merge_rings(&[&a, &b]), Some(vec![4, 5, 6, 8, 9, 7]));
        let apart = vec![10, 11, 12];
        assert_eq!(merge_rings(&[&a, &apart]), None);
    }

    /// Invariant (CORE-09, MD-24): the check of the cells as exported
    /// joins the boundary faces a cell shares with one cell of a block
    /// that is added later into one polygon, as the hand-off does once the
    /// block is there. Breaks if those faces are judged one by one: this
    /// first layer cell of the water in a tube of the heat exchanger
    /// (0.1 mm high on a bore of 7 mm radius, in millimetres about its
    /// middle) is sound with its ten wall triangles and tangled with the
    /// one polygon they become beside the tube's prism. The check then
    /// let it pass, and the hand-off refused the mesh for 4 such cells. The
    /// mesh tests reach this only in the heat exchanger's long run.
    #[test]
    fn faces_shared_with_a_later_block_are_judged_as_one_polygon() {
        let wall = [
            [-0.3606, -1.5797, 0.3884],
            [0.5356, -1.1098, 0.0449],
            [1.1382, -0.3372, -0.3279],
            [1.2442, 0.6244, -0.4277],
            [1.0095, 1.4335, -0.1718],
            [0.2820, 1.5462, 0.1649],
            [-0.2932, 1.3739, 0.3680],
            [-0.6595, 0.5351, 0.4707],
            [-1.1904, -0.4832, 0.5848],
            [-1.0406, -1.2395, 0.5566],
        ];
        let top = [
            [-0.3879, -1.5794, 0.2961],
            [0.4963, -1.1093, -0.0444],
            [1.0909, -0.3368, -0.4122],
            [1.1953, 0.6249, -0.5102],
            [0.9643, 1.4338, -0.2566],
            [0.2459, 1.5466, 0.0748],
            [-0.3216, 1.3742, 0.2759],
            [-0.6832, 0.5355, 0.3774],
            [-1.2073, -0.4829, 0.4898],
            [-1.0596, -1.2390, 0.4621],
        ];
        let mean = |ring: &[[f64; 3]; 10]| {
            ring.iter()
                .fold(Vec3::ZERO, |s, q| s + Vec3::new(q[0], q[1], q[2]))
                / 10.0
        };
        // the wall vertex under the cell: 0.1 mm behind the ring of its faces
        let out = mean(&wall) - mean(&top);
        let vertex = mean(&wall) + out * (0.1 / out.length());
        let p: Vec<Vec3> = (wall.iter().chain(&top))
            .map(|q| Vec3::new(q[0], q[1], q[2]))
            .chain([vertex])
            .collect();
        let (w, t) = (|i: usize| i % 10, |i: usize| 10 + i % 10);
        let mut faces: Vec<Vec<usize>> = (0..10).map(|i| vec![20, w(i), w(i + 1)]).collect();
        let triangles = faces.clone();
        faces.push((0..10).map(|i| t(10 - i)).collect());
        faces.push(vec![w(8), w(7), w(6), t(6), t(7), t(8)]);
        faces.push(vec![w(6), w(5), w(4), t(4), t(5), t(6)]);
        faces.push(vec![t(2), t(3), t(4), w(4), w(3), w(2)]);
        faces.push(vec![w(9), w(8), t(8), t(9), t(0), w(0)]);
        faces.push(vec![t(0), t(1), t(2), w(2), w(1), w(0)]);
        let inside = (mean(&wall) + mean(&top)) / 2.0;
        let cells = [Cell {
            element: Element::Polyhedron(Box::new(Polyhedron::new(faces, inside, None, 1.0))),
            layer: 1,
            region: 0,
        }];
        let patch = WALL + 4;
        let boundary: Vec<BoundaryFace> = (triangles.into_iter())
            .map(|nodes| BoundaryFace {
                nodes,
                patch,
                owner: 0,
            })
            .collect();
        let alone = ExportedCheck::new(&p, &cells, None).expect("check");
        assert!(alone.failing().is_empty(), "{:?}", alone.failing());
        let joined = HashSet::from([patch]);
        let beside =
            ExportedCheck::new_joined(&p, &cells, None, &boundary, &joined).expect("check");
        assert_eq!(beside.failing().keys().copied().collect::<Vec<_>>(), [0]);
        let (verdict, merged) = beside.exported_cell(&p, &cells, 0);
        assert_eq!(verdict.failure(), Some("tangled"));
        // six faces and the wall polygon, which is no face to a cell here
        assert_eq!(merged.len(), 7);
        assert!(merged.iter().all(|f| f.0.is_none()));
        // another patch is left as it is
        let other = HashSet::from([patch + 1]);
        let apart = ExportedCheck::new_joined(&p, &cells, None, &boundary, &other).expect("check");
        assert!(apart.failing().is_empty());
    }

    /// Invariant: after cells change, the local re-check reports exactly the
    /// failing cells (and their neighbours) of a check of the whole mesh.
    /// Re-checking only the changed cells, not the cells within two face
    /// neighbours, breaks this: a neighbour whose merged face or centre
    /// moved keeps its old verdict. The duct builds would show it only as a
    /// slightly different cell count, or a final check that fails.
    #[test]
    fn local_recheck_matches_the_whole_mesh() {
        let (mut p, mut cells) = octahedron();
        let mut check = ExportedCheck::new(&p, &cells, None).expect("check");
        let whole = |p: &[Vec3], cells: &[Cell]| -> Vec<(usize, Vec<usize>)> {
            solver_rules_and_volumes(p, cells).expect("check").2
        };
        let local = |check: &ExportedCheck| -> Vec<(usize, Vec<usize>)> {
            check
                .failing()
                .iter()
                .map(|(&k, v)| (k, v.clone()))
                .collect()
        };
        assert_eq!(local(&check), whole(&p, &cells));
        assert!(local(&check).is_empty());
        // turn one tetrahedron inside out
        let Element::Tet([o, a, b, c]) = cells[3].element else {
            panic!("tetrahedron expected");
        };
        check.remove(3, &cells[3].element);
        cells[3].element = Element::Tet([o, b, a, c]);
        check.insert(3, &cells[3].element);
        check.recheck(&p, &cells).unwrap();
        assert!(!local(&check).is_empty());
        assert_eq!(local(&check), whole(&p, &cells));
        // split another at an edge midpoint: a new cell, faces that no
        // longer match their neighbours
        let Element::Tet([o, a, b, c]) = cells[5].element else {
            panic!("tetrahedron expected");
        };
        p.push((p[o] + p[a]) * 0.5);
        let m = p.len() - 1;
        check.remove(5, &cells[5].element);
        cells[5].element = Element::Tet([o, m, b, c]);
        check.insert(5, &cells[5].element);
        cells.push(cell(Element::Tet([m, a, b, c])));
        check.insert(cells.len() - 1, &cells[cells.len() - 1].element);
        check.recheck(&p, &cells).unwrap();
        assert_eq!(local(&check), whole(&p, &cells));
        // and back: the inverted cell restored
        check.remove(3, &cells[3].element);
        let Element::Tet(restored) = octahedron().1[3].element else {
            panic!("tetrahedron expected");
        };
        cells[3].element = Element::Tet(restored);
        check.insert(3, &cells[3].element);
        check.recheck(&p, &cells).unwrap();
        assert_eq!(local(&check), whole(&p, &cells));
    }
}

#[cfg(test)]
mod table_tests {
    use super::*;

    /// Invariant: the hash maps of a face table fit its faces. They take a
    /// tenth more faces than asked for before one grows, they have at most
    /// 1.35 times the places that this needs, every thread gets the same
    /// share of the faces, and a map gets the share of them that its places
    /// are of the whole.
    ///
    /// Broken by: one map per thread again (up to 2.3 times the places), a
    /// map that gets the faces of another (it grows to twice its size while
    /// the other stays half empty), a thread with twice the faces of
    /// another (the check then takes as long as that thread).
    ///
    /// Not caught elsewhere: a table that is too large or lopsided gives
    /// the same mesh; only the memory and the time of a large mesh show it.
    #[test]
    fn the_maps_of_the_face_table_fit_the_faces() {
        for threads in [1, 2, 4, 6, 16] {
            for faces in [
                100_000, 262_144, 1_000_000, 4_418_075, 17_000_000, 60_000_001,
            ] {
                let shape = Shards::on_threads(faces, threads);
                assert_eq!(shape.workers, threads);
                assert!((4..=7).contains(&shape.units), "{shape:?}");
                let room: usize = (0..shape.maps()).map(|slot| shape.room_of(slot)).sum();
                assert_eq!(room, shape.units * shape.room);
                let (need, room) = (faces + faces / 10, room * threads);
                assert!(
                    room >= need,
                    "{faces} faces on {threads} threads: {shape:?}"
                );
                assert!(
                    (room as f64) < 1.35 * need as f64,
                    "{faces} faces on {threads} threads: room for {room}"
                );
                // a map of this room has a power of two of places
                assert!((shape.room / 7 * 8).is_power_of_two());
            }
        }
        // where the faces go: 5, 6 and 7 units are two, two and three maps
        for (faces, units) in [(900_000, 5), (1_100_000, 6), (1_300_000, 7), (1_500_000, 4)] {
            let shape = Shards::on_threads(faces, 4);
            assert_eq!(shape.units, units, "{faces} faces");
            let mut held = vec![0usize; shape.workers * shape.maps()];
            let mut by_worker = vec![0usize; shape.workers];
            let count = 240_000;
            for n in 0..count {
                let key = FaceKey::new(&[n, n + 1, 2 * n + 7]);
                let (worker, slot) = shape.place(&key);
                assert!(worker < shape.workers && slot < shape.maps());
                assert_eq!(shape.of(&key), worker * shape.maps() + slot);
                assert_eq!(shape.mine(&key, worker), Some(slot));
                assert_eq!(shape.mine(&key, (worker + 1) % shape.workers), None);
                held[shape.of(&key)] += 1;
                by_worker[worker] += 1;
            }
            let even = count as f64 / shape.workers as f64;
            for &n in &by_worker {
                assert!((n as f64 / even - 1.).abs() < 0.03, "{by_worker:?}");
            }
            // every map as full as the others: its faces by its room
            let all_room = (shape.workers * shape.units * shape.room) as f64;
            for (map, &n) in held.iter().enumerate() {
                let share = shape.room_of(map % shape.maps()) as f64 / all_room;
                let expected = count as f64 * share;
                assert!(
                    (n as f64 / expected - 1.).abs() < 0.06,
                    "{units} units, map {map}: {n} faces, {expected:.0} expected"
                );
            }
        }
        // a few faces: one map and no thread
        let single = Shards::single();
        assert_eq!((single.workers, single.maps()), (1, 1));
        assert_eq!(single.of(&FaceKey::new(&[3, 1, 2])), 0);
    }

    /// Invariant: an entry of the face table is 40 bytes (the key of a face
    /// and the cells that use it), the cells of a face come back ascending
    /// whatever their number and order, and a face without a cell is known
    /// as that.
    ///
    /// Broken by: the hash kept in the key again (48 bytes), the cells as
    /// 64 bit numbers in place (56 bytes), a second cell that is put
    /// before a smaller first one, a cell number above 32 bits cut short.
    ///
    /// Not caught elsewhere: the size shows in no result, and no mesh of
    /// the tests has a face with three cells or four billion cells.
    #[test]
    fn an_entry_of_the_face_table_is_small_and_keeps_its_cells_in_order() {
        assert!(std::mem::size_of::<(FaceKey, Users)>() <= 40);
        let cells = |u: &Users| u.iter().collect::<Vec<usize>>();
        let mut users = Users::one(9);
        assert_eq!(cells(&users), [9]);
        users.insert(4);
        assert_eq!(cells(&users), [4, 9]);
        assert!(matches!(users, Users::Few(..)));
        // a third cell (a fault the check reports) and a cell twice
        users.insert(7);
        users.insert(7);
        assert_eq!(cells(&users), [4, 7, 7, 9]);
        assert!(!users.remove(7));
        assert!(!users.remove(4));
        assert_eq!(cells(&users), [7, 9]);
        assert!(matches!(users, Users::Few(..)));
        assert!(!users.remove(9));
        assert!(users.remove(7));
        // a number beyond 32 bits is kept whole
        let far = 5_000_000_000;
        let mut users = Users::one(far);
        users.insert(3);
        assert_eq!(cells(&users), [3, far]);
        let mut users = Users::one(3);
        users.insert(far);
        users.insert(1);
        assert_eq!(cells(&users), [1, 3, far]);
        // the same face from any of its corners and windings is one key,
        // with or without a fifth corner
        for ring in [vec![5, 9, 2, 7], vec![5, 9, 2, 7, 11]] {
            let mut turned = ring.clone();
            turned.rotate_left(2);
            turned.reverse();
            let (a, b) = (FaceKey::new(&ring), FaceKey::new(&turned));
            assert!(a == b && a.code() == b.code());
            assert!(a != FaceKey::new(&ring[1..]));
        }
    }
}
