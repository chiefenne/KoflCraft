//! Import and validation of triangulated volume boundaries.

pub mod patches;
pub mod step_exact;
mod stl;

pub use mesh_step::{assembly, cad, measure, resolution, step, sweep, tessellate, trimmed};

pub use patches::FacetGeometry;
pub use stl::{
    StlFacets, StlOptions, closed_surface_from_facets, domain_from_facets, domains_from_facets,
    import_closed_stl, import_stl_facets,
};

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use mesh_core::geometry::{AxisAlignedBox, PatchId, Plane, Vec3};

/// Plane tolerance relative to the longest extent of the surface bounding box.
pub const RELATIVE_SURFACE_TOLERANCE: f64 = 8192.0 * f64::EPSILON;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SurfaceTriangle {
    pub vertices: [usize; 3],
    pub patch: PatchId,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Facet {
    pub triangle: SurfaceTriangle,
    /// Oriented triangle plane in bounding-box normalized coordinates.
    pub plane: Plane,
    pub normalized_area: f64,
}

/// One connected triangular shell with paired, oppositely wound edges and positive signed volume.
#[derive(Clone, Debug, PartialEq)]
pub struct ClosedSurface {
    vertices: Vec<Vec3>,
    normalized_vertices: Vec<Vec3>,
    facets: Vec<Facet>,
    patch_names: Vec<String>,
    bounds: AxisAlignedBox,
    normalized_volume: f64,
}

/// How many closed pieces a surface may have.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Pieces {
    One,
    /// One round the domain, the others round bodies that float in it.
    Hollow,
    Any,
}

impl ClosedSurface {
    pub fn new(
        vertices: Vec<Vec3>,
        triangles: Vec<SurfaceTriangle>,
        patch_names: Vec<String>,
    ) -> Result<Self, SurfaceError> {
        Self::build(vertices, triangles, patch_names, Pieces::One)
    }

    /// [`ClosedSurface::new`] for a domain bodies may float in: one closed
    /// piece round it, and one round each body, its normals into the body.
    pub fn with_hollows(
        vertices: Vec<Vec3>,
        triangles: Vec<SurfaceTriangle>,
        patch_names: Vec<String>,
    ) -> Result<Self, SurfaceError> {
        Self::build(vertices, triangles, patch_names, Pieces::Hollow)
    }

    /// [`ClosedSurface::new`] for a domain boundary of several closed
    /// pieces: a meshed domain around a zero-thickness shell that touches
    /// no wall (its two sides form a closed piece of zero volume), or
    /// domains that touch nowhere, a closed piece round each. Every other
    /// check stays.
    pub fn with_pieces(
        vertices: Vec<Vec3>,
        triangles: Vec<SurfaceTriangle>,
        patch_names: Vec<String>,
    ) -> Result<Self, SurfaceError> {
        Self::build(vertices, triangles, patch_names, Pieces::Any)
    }

    fn build(
        vertices: Vec<Vec3>,
        triangles: Vec<SurfaceTriangle>,
        patch_names: Vec<String>,
        pieces: Pieces,
    ) -> Result<Self, SurfaceError> {
        let first = *vertices.first().ok_or(SurfaceError::Empty)?;
        let mut min = first;
        let mut max = first;
        for (id, &v) in vertices.iter().enumerate() {
            if !v.is_finite() {
                return Err(SurfaceError::InvalidVertex(id));
            }
            min = Vec3::new(min.x.min(v.x), min.y.min(v.y), min.z.min(v.z));
            max = Vec3::new(max.x.max(v.x), max.y.max(v.y), max.z.max(v.z));
        }
        let bounds = AxisAlignedBox::new(min, max).ok_or(SurfaceError::InvalidBounds)?;
        let scale = bounds.extent().max_abs_component();
        let normalized_vertices: Vec<_> = vertices.iter().map(|&v| (v - min) / scale).collect();
        if triangles.len() < 4 {
            return Err(SurfaceError::Empty);
        }
        let mut names = BTreeSet::new();
        for (index, name) in patch_names.iter().enumerate() {
            if name.trim().is_empty()
                || name.chars().any(|c| c.is_control() || c == '"')
                || !names.insert(name)
            {
                return Err(SurfaceError::InvalidPatch(index));
            }
        }

        let mut facets = Vec::with_capacity(triangles.len());
        let mut triangle_keys = BTreeSet::new();
        let mut used_vertices = vec![false; vertices.len()];
        let mut used_patches = vec![false; patch_names.len()];
        let mut edges = BTreeMap::<(usize, usize), [Option<usize>; 2]>::new();
        for (index, triangle) in triangles.into_iter().enumerate() {
            let [a, b, c] = triangle.vertices;
            let mut key = triangle.vertices;
            key.sort_unstable();
            if key[2] >= vertices.len() || key[0] == key[1] || key[1] == key[2] {
                return Err(SurfaceError::DegenerateFacet(index));
            }
            if !triangle_keys.insert(key) {
                return Err(SurfaceError::DuplicateFacet(index));
            }
            *used_patches
                .get_mut(triangle.patch.0)
                .ok_or(SurfaceError::InvalidPatch(triangle.patch.0))? = true;
            for id in triangle.vertices {
                used_vertices[id] = true;
            }
            let [p, q, r] = triangle.vertices.map(|id| normalized_vertices[id]);
            let cross = (q - p).cross(r - p);
            let plane = Plane::new(p, cross).ok_or(SurfaceError::DegenerateFacet(index))?;
            let length = cross.length();
            if length
                <= RELATIVE_SURFACE_TOLERANCE
                    * (q - p).length().max((r - p).length()).max((r - q).length())
            {
                return Err(SurfaceError::DegenerateFacet(index));
            }
            facets.push(Facet {
                triangle,
                plane,
                normalized_area: length / 2.0,
            });
            for (start, end) in [(a, b), (b, c), (c, a)] {
                let edge = (start.min(end), start.max(end));
                let slot = &mut edges.entry(edge).or_default()[usize::from(start > end)];
                if slot.replace(index).is_some() {
                    return Err(SurfaceError::WindingOrNonManifold {
                        first: edge.0,
                        second: edge.1,
                    });
                }
            }
        }
        if let Some(index) = used_vertices.iter().position(|&used| !used) {
            return Err(SurfaceError::InvalidVertex(index));
        }
        if let Some(index) = used_patches.iter().position(|&used| !used) {
            return Err(SurfaceError::InvalidPatch(index));
        }
        let mut neighbours = vec![Vec::new(); facets.len()];
        for ((first, second), pair) in edges {
            let [Some(left), Some(right)] = pair else {
                return Err(SurfaceError::OpenEdge { first, second });
            };
            neighbours[left].push(right);
            neighbours[right].push(left);
        }
        let origin = vertex_mean(&normalized_vertices);
        let under = |facet: &Facet| {
            let [a, b, c] = facet
                .triangle
                .vertices
                .map(|id| normalized_vertices[id] - origin);
            a.dot(b.cross(c)) / 6.0
        };
        let mut seen = vec![false; facets.len()];
        let mut volumes = Vec::new();
        for first in 0..facets.len() {
            if std::mem::replace(&mut seen[first], true) {
                continue;
            }
            let mut volume = 0.0;
            let mut stack = vec![first];
            while let Some(index) = stack.pop() {
                volume += under(&facets[index]);
                for &next in &neighbours[index] {
                    if !std::mem::replace(&mut seen[next], true) {
                        stack.push(next);
                    }
                }
            }
            volumes.push(volume);
        }
        let allowed = match pieces {
            Pieces::One => volumes.len() == 1,
            Pieces::Hollow => volumes.iter().filter(|v| **v >= 0.0).count() <= 1,
            Pieces::Any => true,
        };
        if !allowed {
            return Err(SurfaceError::Disconnected);
        }

        let normalized_volume: f64 = facets.iter().map(under).sum();
        let volume_scale = scale * scale * scale;
        if normalized_volume <= 0.0
            || !volume_scale.is_normal()
            || !(normalized_volume * volume_scale).is_normal()
        {
            return Err(SurfaceError::InvalidVolume);
        }
        Ok(Self {
            vertices,
            normalized_vertices,
            facets,
            patch_names,
            bounds,
            normalized_volume,
        })
    }

    pub fn vertices(&self) -> &[Vec3] {
        &self.vertices
    }
    pub fn normalized_vertices(&self) -> &[Vec3] {
        &self.normalized_vertices
    }
    pub fn facets(&self) -> &[Facet] {
        &self.facets
    }
    pub fn patch_names(&self) -> &[String] {
        &self.patch_names
    }
    pub fn bounds(&self) -> AxisAlignedBox {
        self.bounds
    }
    pub fn normalized_volume(&self) -> f64 {
        self.normalized_volume
    }

    pub fn volume(&self) -> f64 {
        let scale = self.bounds.extent().max_abs_component();
        self.normalized_volume * (scale * scale * scale)
    }
}

fn vertex_mean(points: &[Vec3]) -> Vec3 {
    points.iter().fold(Vec3::ZERO, |sum, &v| sum + v) / points.len() as f64
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SurfaceError {
    Empty,
    InvalidBounds,
    InvalidVertex(usize),
    InvalidPatch(usize),
    DegenerateFacet(usize),
    DuplicateFacet(usize),
    OpenEdge {
        first: usize,
        second: usize,
    },
    WindingOrNonManifold {
        first: usize,
        second: usize,
    },
    Disconnected,
    InvalidVolume,
    InvalidStl {
        line: Option<usize>,
        reason: &'static str,
    },
    PatchCount {
        facets: usize,
        names: usize,
    },
    FacetLimit {
        limit: usize,
    },
}

impl fmt::Display for SurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("surface needs at least four facets"),
            Self::InvalidBounds => {
                f.write_str("surface needs finite, positive extents in three dimensions")
            }
            Self::InvalidVertex(id) => write!(f, "surface vertex {id} is invalid or unused"),
            Self::InvalidPatch(id) => {
                write!(f, "surface patch {id} has an invalid name or assignment")
            }
            Self::DegenerateFacet(id) => write!(f, "surface facet {id} is degenerate"),
            Self::DuplicateFacet(id) => write!(f, "surface facet {id} is duplicated"),
            Self::OpenEdge { first, second } => {
                write!(f, "surface has an open edge ({first}, {second})")
            }
            Self::WindingOrNonManifold { first, second } => write!(
                f,
                "surface edge ({first}, {second}) has inconsistent winding or non-manifold incidence"
            ),
            Self::Disconnected => f.write_str("surface must be one connected shell"),
            Self::InvalidVolume => f.write_str(
                "surface must enclose a positive representable volume with outward winding",
            ),
            Self::InvalidStl {
                line: Some(line),
                reason,
            } => write!(f, "STL line {line}: {reason}"),
            Self::InvalidStl { line: None, reason } => write!(f, "STL: {reason}"),
            Self::PatchCount { facets, names } => {
                write!(f, "STL has {facets} facets and {names} patch assignments")
            }
            Self::FacetLimit { limit } => {
                write!(f, "STL exceeds the {limit}-facet limit for this operation")
            }
        }
    }
}

impl std::error::Error for SurfaceError {}
