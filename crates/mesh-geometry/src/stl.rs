use std::collections::{BTreeMap, HashMap};

use mesh_core::geometry::{PatchId, Vec3};

use crate::{ClosedSurface, SurfaceError, SurfaceTriangle};

#[derive(Clone, Copy, Debug, Default)]
pub struct StlOptions<'a> {
    /// Optional patch name per facet in file order.
    pub facet_patches: Option<&'a [String]>,
    pub facet_limit: Option<usize>,
}

/// Read and check a closed STL shell. Geometry is oriented by facet vertex winding.
pub fn import_closed_stl(
    bytes: &[u8],
    options: StlOptions<'_>,
) -> Result<ClosedSurface, SurfaceError> {
    let surface = read_stl(bytes, options)?;
    ClosedSurface::new(surface.vertices, surface.triangles, surface.patch_names)
}

/// Vertices, triangles with their patch, and patch names of an STL.
pub type StlFacets = (Vec<Vec3>, Vec<SurfaceTriangle>, Vec<String>);

/// The facets of an STL, open or closed, welded and numbered exactly as
/// [`import_closed_stl`] numbers them: vertices, triangles (with their
/// patch) and patch names (the solid names). No closure is checked: a
/// block face slides on one patch of a surface (B2), which need not close.
pub fn import_stl_facets(bytes: &[u8], options: StlOptions<'_>) -> Result<StlFacets, SurfaceError> {
    let surface = read_stl(bytes, options)?;
    Ok((surface.vertices, surface.triangles, surface.patch_names))
}

fn read_stl(bytes: &[u8], options: StlOptions<'_>) -> Result<IndexedSurface, SurfaceError> {
    let invalid = |line, reason| SurfaceError::InvalidStl { line, reason };
    let stl = mesh_query::stl::read(bytes).map_err(|e| invalid(e.line, e.reason))?;
    if let Some(line) = stl.other_end {
        let reason = "endsolid name differs from solid name";
        return Err(invalid(Some(line), reason.to_owned()));
    }
    let mut surface = IndexedSurface::default();
    for (triangle, &tag) in stl.triangles.iter().zip(&stl.tags) {
        // a binary file, or a solid without a name, is `surface`
        let name = stl.solids.get(tag as usize).map_or("", String::as_str);
        let name = if name.is_empty() { "surface" } else { name };
        let points = triangle.map(|[x, y, z]| Vec3::new(x, y, z));
        surface.add(points, name, options)?;
    }
    if let Some(names) = options.facet_patches
        && names.len() != surface.triangles.len()
    {
        return Err(SurfaceError::PatchCount {
            facets: surface.triangles.len(),
            names: names.len(),
        });
    }
    Ok(surface)
}

/// Build a closed shell from facets given as corner coordinates and a
/// patch name each (a surface file), welded and numbered exactly as
/// [`import_closed_stl`] numbers the same facets read from an STL: corners
/// with the same coordinates (`-0` as `0`) are one vertex, in first-seen
/// order; patches in the order first met.
pub fn closed_surface_from_facets<'a>(
    facets: impl IntoIterator<Item = ([Vec3; 3], &'a str)>,
    facet_limit: Option<usize>,
) -> Result<ClosedSurface, SurfaceError> {
    let s = weld(facets, facet_limit)?;
    ClosedSurface::new(s.vertices, s.triangles, s.patch_names)
}

/// [`closed_surface_from_facets`] for a domain bodies may float in
/// ([`ClosedSurface::with_hollows`]).
pub fn domain_from_facets<'a>(
    facets: impl IntoIterator<Item = ([Vec3; 3], &'a str)>,
    facet_limit: Option<usize>,
) -> Result<ClosedSurface, SurfaceError> {
    let s = weld(facets, facet_limit)?;
    ClosedSurface::with_hollows(s.vertices, s.triangles, s.patch_names)
}

/// [`domain_from_facets`] for a domain in several closed pieces that
/// touch nowhere ([`ClosedSurface::with_pieces`]): groups of regions with
/// nothing meshed between them.
pub fn domains_from_facets<'a>(
    facets: impl IntoIterator<Item = ([Vec3; 3], &'a str)>,
    facet_limit: Option<usize>,
) -> Result<ClosedSurface, SurfaceError> {
    let s = weld(facets, facet_limit)?;
    ClosedSurface::with_pieces(s.vertices, s.triangles, s.patch_names)
}

fn weld<'a>(
    facets: impl IntoIterator<Item = ([Vec3; 3], &'a str)>,
    facet_limit: Option<usize>,
) -> Result<IndexedSurface, SurfaceError> {
    let mut surface = IndexedSurface::default();
    let options = StlOptions {
        facet_patches: None,
        facet_limit,
    };
    for (points, name) in facets {
        surface.add(points, name, options)?;
    }
    Ok(surface)
}

#[derive(Default)]
struct IndexedSurface {
    vertices: Vec<Vec3>,
    triangles: Vec<SurfaceTriangle>,
    patch_names: Vec<String>,
    vertex_ids: HashMap<[u64; 3], usize>,
    patch_ids: BTreeMap<String, PatchId>,
}

impl IndexedSurface {
    fn add(
        &mut self,
        points: [Vec3; 3],
        name: &str,
        options: StlOptions<'_>,
    ) -> Result<(), SurfaceError> {
        let index = self.triangles.len();
        if let Some(limit) = options.facet_limit
            && index >= limit
        {
            return Err(SurfaceError::FacetLimit { limit });
        }
        let name = options
            .facet_patches
            .and_then(|names| names.get(index))
            .map_or(name, String::as_str);
        let patch = *self.patch_ids.entry(name.to_owned()).or_insert_with(|| {
            let id = PatchId(self.patch_names.len());
            self.patch_names.push(name.to_owned());
            id
        });
        let vertices = points.map(|p| {
            let floats = [p.x, p.y, p.z].map(|v| if v == 0.0 { 0.0 } else { v });
            let key = floats.map(f64::to_bits);
            *self.vertex_ids.entry(key).or_insert_with(|| {
                let index = self.vertices.len();
                self.vertices
                    .push(Vec3::new(floats[0], floats[1], floats[2]));
                index
            })
        });
        self.triangles.push(SurfaceTriangle { vertices, patch });
        Ok(())
    }
}
