use crate::gridfile_m_row_layout;
use crate::gridfile_w_row_layout;
use crate::netcdf_to_io_error;
use crate::required_dimension_len;
use crate::required_values_f64;
use crate::required_values_i32;
use crate::required_values_i32_matrix;
use crate::GridfileMeshPoints;
use crate::GridfileRowLayout;
use rayon::prelude::*;
use std::io;
use std::path::Path;

/// Build an engine-agnostic [`earthmesh_quality::QualityMeshInput`] from a gridfile's
/// triangle (M->W) view.
pub fn quality_input_from_gridfile(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    let mut input = quality_input_from_gridfile_without_neighbors(mesh)?;
    derive_shared_edge_neighbors(input.vertices.len(), &mut input.cells);
    Ok(input)
}

/// Same as [`quality_input_from_gridfile`], without populating per-cell
/// `neighbors` vectors when callers only inspect polygon geometry and edge topology.
pub fn quality_input_from_gridfile_without_neighbors(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    use earthmesh_geometry::Point;
    use earthmesh_quality::QualityCell;
    validate_coordinate_pairs(mesh)?;
    let vertices: Vec<Point> = mesh
        .w_lon
        .par_iter()
        .zip(&mesh.w_lat)
        .map(|(&lon, &lat)| Point::new(lon, lat))
        .collect();
    let wn = mesh.w_lon.len();
    let mn = mesh.m_lon.len();
    let expected = mn
        .checked_mul(3)
        .ok_or_else(|| invalid("M connectivity size overflow"))?;
    if mesh.m_to_w.len() != expected {
        return Err(invalid(format!(
            "M coordinate rows {mn} require {expected} triangle connectivity values, found {}",
            mesh.m_to_w.len()
        )));
    }
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let cells = (m_layout.first_physical_row..mn)
        .into_par_iter()
        .map(|mi| -> io::Result<QualityCell> {
            let tri = &mesh.m_to_w[mi * 3..mi * 3 + 3];
            let mut idx = Vec::with_capacity(3);
            for &id in tri {
                idx.push(
                    w_layout
                        .physical_row_for_canonical_id(id, wn)
                        .ok_or_else(|| {
                            invalid(format!("M cell row {mi} contains invalid W vertex id {id}"))
                        })?,
                );
            }
            if idx[0] == idx[1] || idx[1] == idx[2] || idx[0] == idx[2] {
                return Err(invalid(format!(
                    "M cell row {mi} contains duplicate W vertex ids {tri:?}"
                )));
            }
            Ok(QualityCell {
                vertices: idx,
                refine_level: refine_level_at(&mesh.m_refine_level, mi),
                neighbors: Vec::new(),
                center: Some(Point::new(mesh.m_lon[mi], mesh.m_lat[mi])),
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    if cells.is_empty() {
        return Err(invalid("triangle quality input contains no physical cells"));
    }
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

/// Build quality input from the HEXAGON (W-cell) view.
pub fn quality_input_from_gridfile_hex(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    let mut input = quality_input_from_gridfile_hex_without_neighbors(mesh)?;
    derive_shared_edge_neighbors(input.vertices.len(), &mut input.cells);
    Ok(input)
}

/// Same as [`quality_input_from_gridfile_hex`], without populating per-cell
/// `neighbors` vectors when callers only inspect polygon geometry and edge topology.
pub fn quality_input_from_gridfile_hex_without_neighbors(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    use earthmesh_geometry::Point;
    use earthmesh_quality::QualityCell;
    validate_coordinate_pairs(mesh)?;
    let vertices: Vec<Point> = mesh
        .m_lon
        .par_iter()
        .zip(&mesh.m_lat)
        .map(|(&lon, &lat)| Point::new(lon, lat))
        .collect();
    let cells = hex_quality_cells_from_gridfile(mesh)?
        .into_par_iter()
        .map(|(wi, vertices)| QualityCell {
            vertices,
            refine_level: refine_level_at(&mesh.w_refine_level, wi),
            neighbors: Vec::new(),
            center: Some(Point::new(mesh.w_lon[wi], mesh.w_lat[wi])),
        })
        .collect::<Vec<_>>();
    if cells.is_empty() {
        return Err(invalid("hex quality input contains no physical cells"));
    }
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

/// Build hex quality input from the gridfile's native W-cell rings.
///
/// This is for publication/admission checks that must audit the stored ring
/// order exactly. It requires `itab_w%im` + `n_ngrwm` and deliberately does not
/// normalize, rotate, sort, reverse, or infer W cells from partial M triangles.
#[allow(dead_code)]
pub fn quality_input_from_gridfile_hex_native(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    let input = quality_input_from_gridfile_hex_native_without_neighbors(mesh)?;
    quality_input_from_hex_cells(input.vertices, input.cells)
}

/// Same as [`quality_input_from_gridfile_hex_native`], without populating
/// per-cell `neighbors` vectors when the caller derives adjacency from the
/// quality edge table directly.
pub fn quality_input_from_gridfile_hex_native_without_neighbors(
    mesh: &GridfileMeshPoints,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    use earthmesh_geometry::Point;
    use earthmesh_quality::QualityCell;
    validate_coordinate_pairs(mesh)?;
    let vertices: Vec<Point> = mesh
        .m_lon
        .par_iter()
        .zip(&mesh.m_lat)
        .map(|(&lon, &lat)| Point::new(lon, lat))
        .collect();
    if mesh.w_to_m_width == 0 || mesh.w_to_m.is_empty() || mesh.n_w.is_empty() {
        return Err(invalid(
            "native hex quality input requires itab_w%im and n_ngrwm",
        ));
    }
    validate_authoritative_w_connectivity_shape(mesh)?;
    let mn = mesh.m_lon.len();
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let cells = (w_layout.first_physical_row..mesh.w_lon.len())
        .into_par_iter()
        .map(|wi| -> io::Result<QualityCell> {
            let vertices = authoritative_w_corners_unchecked(mesh, wi, mn, m_layout)?;
            Ok(QualityCell {
                vertices,
                refine_level: refine_level_at(&mesh.w_refine_level, wi),
                neighbors: Vec::new(),
                center: Some(Point::new(mesh.w_lon[wi], mesh.w_lat[wi])),
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    if cells.is_empty() {
        return Err(invalid("hex quality input contains no physical cells"));
    }
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

fn quality_input_from_hex_cells(
    vertices: Vec<earthmesh_geometry::Point>,
    mut cells: Vec<earthmesh_quality::QualityCell>,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    if cells.is_empty() {
        return Err(invalid("hex quality input contains no physical cells"));
    }
    derive_shared_edge_neighbors(vertices.len(), &mut cells);
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

pub fn tri_quality_cells_from_gridfile(
    mesh: &GridfileMeshPoints,
) -> io::Result<Vec<(usize, Vec<usize>)>> {
    validate_coordinate_pairs(mesh)?;
    let wn = mesh.w_lon.len();
    let mn = mesh.m_lon.len();
    let expected = mn
        .checked_mul(3)
        .ok_or_else(|| invalid("M connectivity size overflow"))?;
    if mesh.m_to_w.len() != expected {
        return Err(invalid(format!(
            "M coordinate rows {mn} require {expected} triangle connectivity values, found {}",
            mesh.m_to_w.len()
        )));
    }
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let rows: Vec<Option<(usize, Vec<usize>)>> = mesh
        .m_to_w
        .as_chunks::<3>()
        .0
        .par_iter()
        .enumerate()
        .map(|(mi, tri)| -> io::Result<Option<(usize, Vec<usize>)>> {
            if !m_layout.is_physical_row(mi) {
                return Ok(None);
            }
            let idx = tri
                .iter()
                .map(|&id| {
                    w_layout
                        .physical_row_for_canonical_id(id, wn)
                        .ok_or_else(|| {
                            invalid(format!("M cell row {mi} contains invalid W vertex id {id}"))
                        })
                })
                .collect::<io::Result<Vec<_>>>()?;
            if idx[0] == idx[1] || idx[1] == idx[2] || idx[0] == idx[2] {
                return Err(invalid(format!(
                    "M cell row {mi} contains duplicate W vertex ids {tri:?}"
                )));
            }
            Ok(Some((mi, idx)))
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok(rows.into_iter().flatten().collect())
}

/// Validate native hex quality cell rings in-place without materializing a
/// `QualityMeshInput` or shared-edge neighbor lists.
pub(crate) fn validate_gridfile_hex_native_rings(mesh: &GridfileMeshPoints) -> io::Result<()> {
    validate_coordinate_pairs(mesh)?;
    if mesh.w_to_m_width == 0 || mesh.w_to_m.is_empty() || mesh.n_w.is_empty() {
        return Err(invalid(
            "native hex quality input requires itab_w%im and n_ngrwm",
        ));
    }
    validate_authoritative_w_connectivity_shape(mesh)?;
    let mn = mesh.m_lon.len();
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let physical_count = (0..mesh.w_lon.len())
        .into_par_iter()
        .map(|wi| -> io::Result<usize> {
            if !w_layout.is_physical_row(wi) {
                return Ok(0);
            }
            validate_authoritative_w_row(mesh, wi, mn, m_layout)?;
            Ok(1)
        })
        .try_reduce(|| 0usize, |a, b| Ok(a + b))?;
    if physical_count == 0 {
        return Err(invalid("hex quality input contains no physical cells"));
    }
    Ok(())
}

#[allow(dead_code)]
pub fn hex_native_quality_cells_from_gridfile(
    mesh: &GridfileMeshPoints,
) -> io::Result<Vec<(usize, Vec<usize>)>> {
    validate_coordinate_pairs(mesh)?;
    if mesh.w_to_m_width == 0 || mesh.w_to_m.is_empty() || mesh.n_w.is_empty() {
        return Err(invalid(
            "native hex quality input requires itab_w%im and n_ngrwm",
        ));
    }
    validate_authoritative_w_connectivity_shape(mesh)?;
    let mn = mesh.m_lon.len();
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let rows: Vec<Option<(usize, Vec<usize>)>> = (0..mesh.w_lon.len())
        .into_par_iter()
        .map(|wi| -> io::Result<Option<(usize, Vec<usize>)>> {
            if !w_layout.is_physical_row(wi) {
                return Ok(None);
            }
            let corners = authoritative_w_corners_unchecked(mesh, wi, mn, m_layout)?;
            Ok(Some((wi, corners)))
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok(rows.into_iter().flatten().collect())
}

pub fn hex_quality_cells_from_gridfile(
    mesh: &GridfileMeshPoints,
) -> io::Result<Vec<(usize, Vec<usize>)>> {
    validate_coordinate_pairs(mesh)?;
    let mn = mesh.m_lon.len();
    let wn = mesh.w_lon.len();
    let m_layout = gridfile_m_row_layout(mesh);
    let w_layout = gridfile_w_row_layout(mesh);
    let has_w_to_m = mesh.w_to_m_width != 0 || !mesh.w_to_m.is_empty() || !mesh.n_w.is_empty();
    let mut incident: Vec<Vec<usize>> = Vec::new();
    if has_w_to_m {
        validate_authoritative_w_connectivity_shape(mesh)?;
    } else {
        incident = vec![Vec::new(); wn];
        if !mesh.m_to_w.is_empty() {
            let expected = mn
                .checked_mul(3)
                .ok_or_else(|| invalid("M connectivity size overflow"))?;
            if mesh.m_to_w.len() != expected {
                return Err(invalid(format!(
                    "M coordinate rows {mn} require {expected} triangle connectivity values, found {}",
                    mesh.m_to_w.len()
                )));
            }
        }
        for (mi, tri) in mesh.m_to_w.as_chunks::<3>().0.iter().enumerate() {
            if !m_layout.is_physical_row(mi) {
                continue;
            }
            for &v in tri {
                let w_row = w_layout
                    .physical_row_for_canonical_id(v, wn)
                    .ok_or_else(|| {
                        invalid(format!("M cell row {mi} contains invalid W vertex id {v}"))
                    })?;
                incident[w_row].push(mi);
            }
        }
    }

    let rows: Vec<Option<(usize, Vec<usize>)>> = (0..wn)
        .into_par_iter()
        .map(|wi| -> io::Result<Option<(usize, Vec<usize>)>> {
            if !w_layout.is_physical_row(wi) {
                return Ok(None);
            }
            // `itab_w%im` + `n_ngrwm` is the gridfile's authoritative W-cell ring.
            // Prefer it over reconstructing incidence from M triangles, but retain the
            // inverse-connectivity path for legacy gridfiles that do not carry it.
            let corners = if has_w_to_m {
                authoritative_w_corners_unchecked(mesh, wi, mn, m_layout)?
            } else {
                let mut corners = incident[wi]
                    .iter()
                    .copied()
                    .filter(|&mi| mi < mn && m_layout.is_physical_row(mi))
                    .collect::<Vec<_>>();
                corners.sort_unstable();
                corners.dedup();
                corners
            };
            if corners.len() < 3 {
                return Err(invalid(format!(
                    "W cell row {wi} has only {} valid M corners",
                    corners.len()
                )));
            }
            let ordered = order_corners_on_sphere(mesh, wi, corners);
            if ordered.len() < 3 {
                return Err(invalid(format!(
                    "W cell row {wi} cannot form a valid polygon"
                )));
            }
            Ok(Some((wi, ordered)))
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok(rows.into_iter().flatten().collect())
}

fn validate_authoritative_w_row(
    mesh: &GridfileMeshPoints,
    wi: usize,
    mn: usize,
    m_layout: GridfileRowLayout,
) -> io::Result<()> {
    let width = mesh.w_to_m_width;
    let count = usize::try_from(mesh.n_w[wi]).map_err(|_| {
        invalid(format!(
            "W cell row {wi} has negative corner count {}",
            mesh.n_w[wi]
        ))
    })?;
    if !(3..=width).contains(&count) {
        return Err(invalid(format!(
            "W cell row {wi} corner count {count} must be between 3 and {width}"
        )));
    }
    let start = wi
        .checked_mul(width)
        .ok_or_else(|| invalid("W connectivity row offset overflow"))?;
    let row = &mesh.w_to_m[start..start + count];
    if count <= 16 {
        let mut corners = [usize::MAX; 16];
        for (i, &canonical_id) in row.iter().enumerate() {
            let corner = m_layout
                .physical_row_for_canonical_id(canonical_id, mn)
                .ok_or_else(|| {
                    invalid(format!(
                        "W cell row {wi} contains invalid M corner id {canonical_id}"
                    ))
                })?;
            if corners[..i].contains(&corner) {
                return Err(invalid(format!(
                    "W cell row {wi} contains duplicate M corner id {canonical_id}"
                )));
            }
            corners[i] = corner;
        }
    } else {
        let mut corners = Vec::with_capacity(count);
        for &canonical_id in row {
            let corner = m_layout
                .physical_row_for_canonical_id(canonical_id, mn)
                .ok_or_else(|| {
                    invalid(format!(
                        "W cell row {wi} contains invalid M corner id {canonical_id}"
                    ))
                })?;
            if corners.contains(&corner) {
                return Err(invalid(format!(
                    "W cell row {wi} contains duplicate M corner id {canonical_id}"
                )));
            }
            corners.push(corner);
        }
    }
    Ok(())
}

fn authoritative_w_corners_unchecked(
    mesh: &GridfileMeshPoints,
    wi: usize,
    mn: usize,
    m_layout: GridfileRowLayout,
) -> io::Result<Vec<usize>> {
    let width = mesh.w_to_m_width;
    let count = usize::try_from(mesh.n_w[wi]).map_err(|_| {
        invalid(format!(
            "W cell row {wi} has negative corner count {}",
            mesh.n_w[wi]
        ))
    })?;
    if !(3..=width).contains(&count) {
        return Err(invalid(format!(
            "W cell row {wi} corner count {count} must be between 3 and {width}"
        )));
    }
    let start = wi
        .checked_mul(width)
        .ok_or_else(|| invalid("W connectivity row offset overflow"))?;
    let row = &mesh.w_to_m[start..start + count];
    let mut corners = Vec::with_capacity(count);
    for &canonical_id in row {
        let corner = m_layout
            .physical_row_for_canonical_id(canonical_id, mn)
            .ok_or_else(|| {
                invalid(format!(
                    "W cell row {wi} contains invalid M corner id {canonical_id}"
                ))
            })?;
        if corners.contains(&corner) {
            return Err(invalid(format!(
                "W cell row {wi} contains duplicate M corner id {canonical_id}"
            )));
        }
        corners.push(corner);
    }
    Ok(corners)
}

fn validate_authoritative_w_connectivity_shape(mesh: &GridfileMeshPoints) -> io::Result<()> {
    let width = mesh.w_to_m_width;
    if width == 0 {
        return Err(invalid("authoritative W connectivity has zero row width"));
    }
    let expected = mesh
        .w_lon
        .len()
        .checked_mul(width)
        .ok_or_else(|| invalid("W connectivity size overflow"))?;
    if mesh.w_to_m.len() != expected || mesh.n_w.len() != mesh.w_lon.len() {
        return Err(invalid(format!(
            "authoritative W connectivity requires {expected} values and {} counts, found {} values and {} counts",
            mesh.w_lon.len(),
            mesh.w_to_m.len(),
            mesh.n_w.len()
        )));
    }
    Ok(())
}

fn validate_coordinate_pairs(mesh: &GridfileMeshPoints) -> io::Result<()> {
    if mesh.m_lon.len() != mesh.m_lat.len() {
        return Err(invalid(format!(
            "M longitude/latitude lengths differ: {} vs {}",
            mesh.m_lon.len(),
            mesh.m_lat.len()
        )));
    }
    if mesh.w_lon.len() != mesh.w_lat.len() {
        return Err(invalid(format!(
            "W longitude/latitude lengths differ: {} vs {}",
            mesh.w_lon.len(),
            mesh.w_lat.len()
        )));
    }
    for (kind, lon, lat) in [
        ("M", mesh.m_lon.as_slice(), mesh.m_lat.as_slice()),
        ("W", mesh.w_lon.as_slice(), mesh.w_lat.as_slice()),
    ] {
        for (row, (&lon, &lat)) in lon.iter().zip(lat).enumerate() {
            if !lon.is_finite() || !lat.is_finite() {
                return Err(invalid(format!(
                    "{kind} coordinate row {row} must be finite"
                )));
            }
            if !(-90.0..=90.0).contains(&lat) {
                return Err(invalid(format!(
                    "{kind} coordinate row {row} latitude must be within [-90, 90] degrees"
                )));
            }
        }
    }
    Ok(())
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// Sort W-cell corners by azimuth in the local spherical tangent plane centered
/// on the W point. Unlike a raw longitude-plane hull, this remains cyclic across
/// the antimeridian and near the poles without discarding valid cells.
fn order_corners_on_sphere(
    mesh: &GridfileMeshPoints,
    wi: usize,
    mut corners: Vec<usize>,
) -> Vec<usize> {
    let n = corners.len();
    if n <= 1 {
        return corners;
    }
    let lon0 = mesh.w_lon[wi].to_radians();
    let lat0 = mesh.w_lat[wi].to_radians();
    let cos_lat0 = lat0.cos();
    let sin_lat0 = lat0.sin();
    let project = |mi: usize| -> (usize, f64, f64, f64) {
        let lon = mesh.m_lon[mi].to_radians();
        let lat = mesh.m_lat[mi].to_radians();
        let dlon = lon - lon0;
        let cos_lat = lat.cos();
        let east = cos_lat * dlon.sin();
        let north = cos_lat0 * lat.sin() - sin_lat0 * cos_lat * dlon.cos();
        (mi, east, north, north.atan2(east))
    };
    let cmp_entry = |a: &(usize, f64, f64, f64), b: &(usize, f64, f64, f64)| {
        a.3.partial_cmp(&b.3)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.0.cmp(&b.0))
    };

    if n <= 16 {
        let mut stack = [(0usize, 0.0f64, 0.0f64, 0.0f64); 16];
        for (slot, &mi) in stack[..n].iter_mut().zip(corners.iter()) {
            *slot = project(mi);
        }
        stack[..n].sort_by(cmp_entry);
        let mut signed_twice_area = 0.0f64;
        for k in 0..n {
            let next = if k + 1 == n { 0 } else { k + 1 };
            signed_twice_area += stack[k].1 * stack[next].2 - stack[k].2 * stack[next].1;
        }
        for (dst, entry) in corners.iter_mut().zip(stack[..n].iter()) {
            *dst = entry.0;
        }
        if signed_twice_area < 0.0 {
            corners.reverse();
        }
    } else {
        let mut items: Vec<(usize, f64, f64, f64)> = corners.iter().copied().map(project).collect();
        items.sort_by(cmp_entry);
        let signed_twice_area = (0..n)
            .map(|k| {
                let next = if k + 1 == n { 0 } else { k + 1 };
                items[k].1 * items[next].2 - items[k].2 * items[next].1
            })
            .sum::<f64>();
        for (dst, entry) in corners.iter_mut().zip(items.iter()) {
            *dst = entry.0;
        }
        if signed_twice_area < 0.0 {
            corners.reverse();
        }
    }
    corners
}

fn refine_level_at(levels: &[i32], index: usize) -> Option<u32> {
    levels
        .get(index)
        .copied()
        .filter(|level| *level >= 0)
        .map(|level| level as u32)
}

fn derive_shared_edge_neighbors(nv: usize, cells: &mut [earthmesh_quality::QualityCell]) {
    if cells.is_empty() {
        return;
    }
    if nv > 0
        && nv <= u32::MAX as usize
        && cells.len() <= u32::MAX as usize
        && derive_shared_edge_neighbors_bucketed(nv, cells)
    {
        return;
    }
    derive_shared_edge_neighbors_fallback(cells);
}

fn derive_shared_edge_neighbors_bucketed(
    nv: usize,
    cells: &mut [earthmesh_quality::QualityCell],
) -> bool {
    let mut v0_half_counts = vec![0u32; nv];
    for cell in cells.iter() {
        let v = &cell.vertices;
        for k in 0..v.len() {
            let (a, b) = (v[k], v[(k + 1) % v.len()]);
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            if hi >= nv {
                return false;
            }
            v0_half_counts[lo] += 1;
        }
    }

    let mut v0_half_offsets = Vec::with_capacity(nv + 1);
    v0_half_offsets.push(0usize);
    let mut total_uses = 0usize;
    for &count in &v0_half_counts {
        total_uses += count as usize;
        v0_half_offsets.push(total_uses);
    }
    drop(v0_half_counts);

    let mut cursor = v0_half_offsets[..nv].to_vec();
    let mut uses = vec![(0u32, 0u32); total_uses];
    for (ci, cell) in cells.iter().enumerate() {
        let ci = ci as u32;
        let v = &cell.vertices;
        for k in 0..v.len() {
            let (a, b) = (v[k], v[(k + 1) % v.len()]);
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            let slot = cursor[lo];
            uses[slot] = (hi as u32, ci);
            cursor[lo] = slot + 1;
        }
    }
    drop(cursor);

    const VERTEX_BUCKET_CHUNK: usize = 4096;
    struct BucketSlice<'a> {
        v_start: usize,
        base_offset: usize,
        data: &'a mut [(u32, u32)],
    }
    let mut slices = Vec::with_capacity(nv.div_ceil(VERTEX_BUCKET_CHUNK));
    {
        let mut rest = uses.as_mut_slice();
        let mut prev_offset = 0usize;
        for v_start in (0..nv).step_by(VERTEX_BUCKET_CHUNK) {
            let v_end = (v_start + VERTEX_BUCKET_CHUNK).min(nv);
            let end_offset = v0_half_offsets[v_end];
            let (head, tail) = rest.split_at_mut(end_offset - prev_offset);
            slices.push(BucketSlice {
                v_start,
                base_offset: prev_offset,
                data: head,
            });
            rest = tail;
            prev_offset = end_offset;
        }
    }
    slices.into_par_iter().for_each(|slice| {
        let chunk_verts = nv.min(slice.v_start + VERTEX_BUCKET_CHUNK) - slice.v_start;
        for local_v in 0..chunk_verts {
            let v0 = slice.v_start + local_v;
            let start = v0_half_offsets[v0] - slice.base_offset;
            let end = v0_half_offsets[v0 + 1] - slice.base_offset;
            let bucket = &mut slice.data[start..end];
            if bucket.len() > 1 {
                bucket.sort_unstable_by_key(|u| u.0);
            }
        }
    });

    for v0 in 0..nv {
        let bucket = &uses[v0_half_offsets[v0]..v0_half_offsets[v0 + 1]];
        let mut i = 0usize;
        while i < bucket.len() {
            let hi = bucket[i].0;
            let mut end = i + 1;
            while end < bucket.len() && bucket[end].0 == hi {
                end += 1;
            }
            if end - i == 2 {
                let (x, y) = (bucket[i].1 as usize, bucket[i + 1].1 as usize);
                cells[x].neighbors.push(y);
                cells[y].neighbors.push(x);
            }
            i = end;
        }
    }
    drop(uses);
    drop(v0_half_offsets);

    cells.par_iter_mut().for_each(|cell| {
        cell.neighbors.sort_unstable();
        cell.neighbors.dedup();
    });
    true
}

fn derive_shared_edge_neighbors_fallback(cells: &mut [earthmesh_quality::QualityCell]) {
    let mut half_edges: Vec<(usize, usize, usize)> = if cells.len() >= 1024 {
        cells
            .par_chunks(1024)
            .enumerate()
            .map(|(chunk_idx, chunk)| {
                let base = chunk_idx * 1024;
                let mut local = Vec::with_capacity(chunk.len() * 6);
                for (offset, cell) in chunk.iter().enumerate() {
                    let ci = base + offset;
                    let v = &cell.vertices;
                    for k in 0..v.len() {
                        let (a, b) = (v[k], v[(k + 1) % v.len()]);
                        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                        local.push((lo, hi, ci));
                    }
                }
                local
            })
            .collect::<Vec<_>>()
            .into_iter()
            .flatten()
            .collect()
    } else {
        let mut local = Vec::with_capacity(cells.len() * 6);
        for (ci, cell) in cells.iter().enumerate() {
            let v = &cell.vertices;
            for k in 0..v.len() {
                let (a, b) = (v[k], v[(k + 1) % v.len()]);
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                local.push((lo, hi, ci));
            }
        }
        local
    };
    half_edges.par_sort_unstable_by_key(|&(lo, hi, _)| (lo, hi));
    let mut i = 0usize;
    while i < half_edges.len() {
        let key = (half_edges[i].0, half_edges[i].1);
        let mut end = i + 1;
        while end < half_edges.len() && (half_edges[end].0, half_edges[end].1) == key {
            end += 1;
        }
        if end - i == 2 {
            let (x, y) = (half_edges[i].2, half_edges[i + 1].2);
            cells[x].neighbors.push(y);
            cells[y].neighbors.push(x);
        }
        i = end;
    }
    cells.par_iter_mut().for_each(|cell| {
        cell.neighbors.sort_unstable();
        cell.neighbors.dedup();
    });
}

/// Read the M-point (cell-centre) and W-point (vertex) lon/lat arrays plus the
/// triangle-to-vertex connectivity from an EarthMesh gridfile.
pub fn read_gridfile_mesh_points(path: impl AsRef<Path>) -> io::Result<GridfileMeshPoints> {
    let file = crate::open_netcdf(path.as_ref()).map_err(netcdf_to_io_error)?;
    let m_lon = required_values_f64(&file, "GLONM")?;
    let m_lat = required_values_f64(&file, "GLATM")?;
    let w_lon = required_values_f64(&file, "GLONW")?;
    let w_lat = required_values_f64(&file, "GLATW")?;
    if m_lon.len() != m_lat.len() {
        return Err(invalid(format!(
            "GLONM/GLATM lengths differ: {} vs {}",
            m_lon.len(),
            m_lat.len()
        )));
    }
    if w_lon.len() != w_lat.len() {
        return Err(invalid(format!(
            "GLONW/GLATW lengths differ: {} vs {}",
            w_lon.len(),
            w_lat.len()
        )));
    }
    let m_to_w =
        required_values_i32_matrix(&file, "itab_m%iw", "sjx_points", "dimb", m_lon.len(), 3)?;
    let m_refine_level = optional_values_i32_exact(&file, "earthmesh_m_refine_level", m_lon.len())?;
    let m_refine_level_orig =
        optional_values_i32_exact(&file, "earthmesh_m_refine_level_orig", m_lon.len())?;
    let m_ngr = optional_values_i32_exact(&file, "earthmesh_m_ngr", m_lon.len())?;
    let has_w_to_m = file.variable("itab_w%im").is_some();
    let has_n_w = file.variable("n_ngrwm").is_some();
    if has_w_to_m != has_n_w {
        return Err(invalid(
            "gridfile must provide both itab_w%im and n_ngrwm, or neither",
        ));
    }
    let w_to_m_width = file.dimension("dimc").map(|d| d.len()).unwrap_or(0);
    let (w_to_m, n_w) = if has_w_to_m {
        if w_to_m_width == 0 {
            return Err(invalid("gridfile itab_w%im requires a positive dimc"));
        }
        let im = required_values_i32_matrix(
            &file,
            "itab_w%im",
            "lbx_points",
            "dimc",
            w_lon.len(),
            w_to_m_width,
        )?;
        let n = required_values_i32(&file, "n_ngrwm")?;
        if n.len() != w_lon.len() {
            return Err(invalid(format!(
                "n_ngrwm length {} must equal W coordinate rows {}",
                n.len(),
                w_lon.len()
            )));
        }
        (im, n)
    } else {
        (Vec::new(), Vec::new())
    };
    let w_to_m_width = if w_to_m.is_empty() { 0 } else { w_to_m_width };
    let w_refine_level = optional_values_i32_exact(&file, "earthmesh_w_refine_level", w_lon.len())?;
    let w_refine_level_orig =
        optional_values_i32_exact(&file, "earthmesh_w_refine_level_orig", w_lon.len())?;
    let w_ngr = optional_values_i32_exact(&file, "earthmesh_w_ngr", w_lon.len())?;
    Ok(GridfileMeshPoints {
        m_lon,
        m_lat,
        w_lon,
        w_lat,
        m_to_w,
        m_refine_level,
        m_refine_level_orig,
        m_ngr,
        w_to_m,
        w_to_m_width,
        n_w,
        w_refine_level,
        w_refine_level_orig,
        w_ngr,
    })
}

fn optional_values_i32_exact(
    file: &netcdf::File,
    name: &str,
    expected_len: usize,
) -> io::Result<Vec<i32>> {
    let Some(variable) = file.variable(name) else {
        return Ok(Vec::new());
    };
    let values = variable
        .get_values::<i32, _>(..)
        .map_err(netcdf_to_io_error)?;
    if values.len() == expected_len {
        Ok(values)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} length {} must equal {expected_len}", values.len()),
        ))
    }
}

pub fn read_gridfile_cell_lineages(
    path: impl AsRef<Path>,
) -> io::Result<crate::MethodCGridfileLineages> {
    let file = crate::open_netcdf(path.as_ref()).map_err(netcdf_to_io_error)?;
    let m_rows = required_dimension_len(&file, "sjx_points")?;
    let w_rows = required_dimension_len(&file, "lbx_points")?;
    Ok(crate::MethodCGridfileLineages {
        m: optional_values_i64_exact(&file, "earthmesh_m_lineage", m_rows)?,
        w: optional_values_i64_exact(&file, "earthmesh_w_lineage", w_rows)?,
    })
}

fn optional_values_i64_exact(
    file: &netcdf::File,
    name: &str,
    expected_len: usize,
) -> io::Result<Vec<i64>> {
    let Some(variable) = file.variable(name) else {
        return Ok(Vec::new());
    };
    let values = variable
        .get_values::<i64, _>(..)
        .map_err(netcdf_to_io_error)?;
    if values.len() == expected_len {
        Ok(values)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} length {} must equal {expected_len}", values.len()),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tri_quality_skips_cells_with_placeholder_zero_vertex() {
        let mesh = GridfileMeshPoints {
            m_lon: Vec::new(),
            m_lat: Vec::new(),
            w_lon: vec![0.0, 0.0, 110.0, 120.0, 115.0, 0.0],
            w_lat: vec![0.0, 0.0, 20.0, 20.0, 30.0, 0.0],
            m_to_w: vec![2, 3, 4, 2, 4, 1],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let error = quality_input_from_gridfile(&mesh).unwrap_err();

        assert!(error.to_string().contains("M coordinate rows"));
    }

    #[test]
    fn tri_quality_rejects_invalid_connectivity_instead_of_dropping_the_cell() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0],
            m_lat: vec![0.0],
            w_lon: vec![0.0, 1.0, 0.0],
            w_lat: vec![0.0, 0.0, 1.0],
            m_to_w: vec![1, 2, 99],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let error = quality_input_from_gridfile(&mesh).unwrap_err();
        assert!(error.to_string().contains("invalid W vertex id 99"));
    }

    #[test]
    fn tri_quality_skips_single_compact_sentinel_row() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 10.33],
            m_lat: vec![0.0, 20.33],
            w_lon: vec![0.0, 10.0, 11.0, 10.0],
            w_lat: vec![0.0, 20.0, 20.0, 21.0],
            m_to_w: vec![1, 1, 1, 2, 3, 4],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = tri_quality_cells_from_gridfile(&mesh).unwrap();

        assert_eq!(cells, vec![(1, vec![1, 2, 3])]);
    }

    #[test]
    fn tri_quality_keeps_first_physical_w_vertex_at_origin_after_single_sentinel() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 0.33],
            m_lat: vec![0.0, 0.33],
            w_lon: vec![0.0, 0.0, 1.0, 0.0],
            w_lat: vec![0.0, 0.0, 0.0, 1.0],
            m_to_w: vec![1, 1, 1, 2, 3, 4],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = tri_quality_cells_from_gridfile(&mesh).unwrap();

        assert_eq!(cells, vec![(1, vec![1, 2, 3])]);
    }

    #[test]
    fn hex_quality_rejects_malformed_authoritative_ring_instead_of_falling_back() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 1.0, 0.0],
            m_lat: vec![0.0, 0.0, 1.0],
            w_lon: vec![0.25],
            w_lat: vec![0.25],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 2, 99],
            w_to_m_width: 3,
            n_w: vec![3],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let error = quality_input_from_gridfile_hex(&mesh).unwrap_err();
        assert!(error.to_string().contains("invalid M corner id 99"));
    }

    #[test]
    fn tri_quality_keeps_valid_zero_zero_vertex_by_row_identity() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![10.0],
            m_lat: vec![10.0],
            w_lon: vec![0.0, 0.0, 0.0, 1.0, 0.0],
            w_lat: vec![0.0, 0.0, 0.0, 0.0, 1.0],
            m_to_w: vec![2, 3, 4],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = tri_quality_cells_from_gridfile(&mesh).unwrap();

        assert_eq!(cells, vec![(0, vec![2, 3, 4])]);
    }

    #[test]
    fn hex_quality_keeps_valid_zero_zero_center_and_corner_by_row_identity() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 0.0, 0.0, 1.0, 0.0],
            m_lat: vec![0.0, 0.0, 0.0, 0.0, 1.0],
            w_lon: vec![0.0, 2.0, 3.0],
            w_lat: vec![0.0, 0.0, 1.0],
            m_to_w: vec![
                1, 2, 3, // placeholder M row 0; ignored by two-placeholder row identity
                1, 2, 3, // placeholder M row 1; ignored by two-placeholder row identity
                1, 2, 3, // real corner at (0,0)
                1, 2, 3, 1, 2, 3,
            ],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = hex_quality_cells_from_gridfile(&mesh).unwrap();

        assert!(cells
            .iter()
            .any(|(wi, corners)| *wi == 0 && corners.contains(&2)));
    }

    #[test]
    fn tri_and_hex_quality_copy_optional_refine_levels() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.1, 1.0, 0.1, 1.0],
            m_lat: vec![0.1, 0.1, 1.0, 1.0],
            w_lon: vec![0.5, 1.0, 1.0, 0.5],
            w_lat: vec![0.5, 0.5, 1.0, 1.0],
            m_to_w: vec![1, 2, 3, 1, 3, 4, 1, 2, 4, 2, 3, 4],
            m_refine_level: vec![0, 1, 2, 3],
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: vec![3, 2, 1, 0],
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let tri = quality_input_from_gridfile(&mesh).unwrap();
        assert_eq!(tri.cells.len(), 4);
        assert_eq!(tri.cells[1].refine_level, Some(1));

        let hex = quality_input_from_gridfile_hex(&mesh).unwrap();
        assert!(hex.cells.iter().any(|cell| cell.refine_level == Some(2)));
    }

    #[test]
    fn hex_quality_keeps_antimeridian_cell_and_closed_sphere_topology_from_w_ring() {
        // Four dual triangular W cells form a closed tetrahedral sphere. Three
        // rings, including W row 0, cross the antimeridian in raw longitude
        // coordinates and were previously dropped by the `hi - lo > 180` guard.
        // Deliberately omit M->W so this also proves the authoritative W->M ring
        // is consumed rather than ignored.
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 179.0, -179.0, 180.0],
            m_lat: vec![-30.0, -5.0, 5.0, 30.0],
            w_lon: vec![180.0, -60.0, 60.0, 0.0],
            w_lat: vec![0.0, 20.0, 20.0, -60.0],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![2, 3, 4, 1, 3, 4, 1, 2, 4, 1, 2, 3],
            w_to_m_width: 3,
            n_w: vec![3, 3, 3, 3],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let quality = quality_input_from_gridfile_hex(&mesh).unwrap();

        assert_eq!(quality.cells.len(), 4);
        assert!(quality.cells[0].vertices.contains(&1));
        assert!(quality.cells[0].vertices.contains(&2));
        assert!(quality.cells[0].vertices.contains(&3));
        assert!(quality.cells.iter().all(|cell| cell.neighbors.len() == 3));

        let mut edges = std::collections::HashSet::new();
        for cell in &quality.cells {
            for k in 0..cell.vertices.len() {
                let a = cell.vertices[k];
                let b = cell.vertices[(k + 1) % cell.vertices.len()];
                edges.insert(if a < b { (a, b) } else { (b, a) });
            }
        }
        assert_eq!(
            quality.vertices.len() + quality.cells.len() - edges.len(),
            2
        );
    }

    #[test]
    fn hex_quality_skips_single_compact_sentinel_and_keeps_physical_polar_cell() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 0.0, 72.0, 144.0, -144.0, -72.0],
            m_lat: vec![0.0, -88.0, -88.0, -88.0, -88.0, -88.0],
            w_lon: vec![0.0, 0.0],
            w_lat: vec![0.0, -90.0],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 1, 1, 1, 1, 2, 3, 4, 5, 6],
            w_to_m_width: 5,
            n_w: vec![1, 5],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = hex_quality_cells_from_gridfile(&mesh).unwrap();

        assert_eq!(cells.len(), 1);
        assert_eq!(cells[0].0, 1);
        let mut corners = cells[0].1.clone();
        corners.sort_unstable();
        assert_eq!(corners, vec![1, 2, 3, 4, 5]);
    }

    #[test]
    fn hex_quality_keeps_first_physical_w_cell_at_origin_after_single_sentinel() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, -1.0, 1.0, 1.0, -1.0],
            m_lat: vec![0.0, -1.0, -1.0, 1.0, 1.0],
            w_lon: vec![0.0, 0.0],
            w_lat: vec![0.0, 0.0],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 1, 1, 1, 2, 3, 4, 5],
            w_to_m_width: 4,
            n_w: vec![1, 4],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = hex_quality_cells_from_gridfile(&mesh).unwrap();

        assert_eq!(cells.len(), 1);
        assert_eq!(cells[0].0, 1);
    }

    #[test]
    fn hex_quality_keeps_first_physical_m_corner_at_origin_without_m_triangles() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 0.0, 1.0, 1.0, 0.0],
            m_lat: vec![0.0, 0.0, 0.0, 1.0, 1.0],
            w_lon: vec![0.0, 0.5],
            w_lat: vec![0.0, 0.5],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 1, 1, 1, 2, 3, 4, 5],
            w_to_m_width: 4,
            n_w: vec![1, 4],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let cells = hex_quality_cells_from_gridfile(&mesh).unwrap();

        let mut corners = cells[0].1.clone();
        corners.sort_unstable();
        assert_eq!(corners, vec![1, 2, 3, 4]);
    }

    #[test]
    fn hex_quality_rejects_non_sentinel_origin_cell_with_one_corner() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 1.0, 0.0],
            m_lat: vec![0.0, 0.0, 1.0],
            w_lon: vec![0.0],
            w_lat: vec![0.0],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 2, 3],
            w_to_m_width: 3,
            n_w: vec![1],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let error = hex_quality_cells_from_gridfile(&mesh).unwrap_err();

        assert!(error
            .to_string()
            .contains("corner count 1 must be between 3 and 3"));
    }

    #[test]
    fn hex_native_quality_preserves_authoritative_regional_rings_and_neighbors() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 1.0, 2.0, 0.0, 1.0, 2.0],
            m_lat: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            w_lon: vec![0.5, 1.5],
            w_lat: vec![0.5, 0.5],
            // Regional delivery may carry clipped/boundary M connectivity that is
            // not a complete triangle table for every M point. Native W-cell
            // quality must not interpret it as fallback faces.
            m_to_w: vec![1, 1, 2, 2, 3, 3],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 2, 5, 4, 2, 3, 6, 5],
            w_to_m_width: 4,
            n_w: vec![4, 4],
            w_refine_level: vec![7, 8],
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let input = quality_input_from_gridfile_hex_native(&mesh).unwrap();
        let normalized = quality_input_from_gridfile_hex(&mesh).unwrap();

        assert_eq!(input.cells.len(), 2);
        assert_eq!(normalized.cells.len(), input.cells.len());
        assert_eq!(input.cells[0].vertices, vec![0, 1, 4, 3]);
        assert_eq!(input.cells[1].vertices, vec![1, 2, 5, 4]);
        assert_eq!(input.cells[0].neighbors, vec![1]);
        assert_eq!(input.cells[1].neighbors, vec![0]);
        assert_eq!(input.cells[0].refine_level, Some(7));
    }

    #[test]
    fn hex_native_quality_keeps_reversed_ring_for_orientation_audit() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![10.0, 11.0, 11.0, 10.0],
            m_lat: vec![0.0, 0.0, 1.0, 1.0],
            w_lon: vec![10.5],
            w_lat: vec![0.5],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![4, 3, 2, 1],
            w_to_m_width: 4,
            n_w: vec![4],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let input = quality_input_from_gridfile_hex_native(&mesh).unwrap();
        assert_eq!(input.cells[0].vertices, vec![3, 2, 1, 0]);

        let report =
            earthmesh_quality::compute(&input, &earthmesh_quality::QualityThresholds::default());
        assert_eq!(report.geometry.negative_area_cell_count, 1);
    }

    #[test]
    fn hex_native_quality_requires_authoritative_connectivity() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 1.0, 1.0],
            m_lat: vec![0.0, 0.0, 1.0],
            w_lon: vec![0.5],
            w_lat: vec![0.5],
            m_to_w: vec![1, 2, 3],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let error = quality_input_from_gridfile_hex_native(&mesh).unwrap_err();
        assert!(error.to_string().contains("requires itab_w%im and n_ngrwm"));
    }

    #[test]
    fn hex_native_quality_rejects_bad_index_and_duplicate_corner() {
        let bad_index = GridfileMeshPoints {
            m_lon: vec![0.0, 1.0, 1.0],
            m_lat: vec![0.0, 0.0, 1.0],
            w_lon: vec![0.5],
            w_lat: vec![0.5],
            m_to_w: Vec::new(),
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 2, 99],
            w_to_m_width: 3,
            n_w: vec![3],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };
        let error = quality_input_from_gridfile_hex_native(&bad_index).unwrap_err();
        assert!(error.to_string().contains("invalid M corner id 99"));

        let duplicate = GridfileMeshPoints {
            w_to_m: vec![1, 2, 2],
            ..bad_index
        };
        let error = quality_input_from_gridfile_hex_native(&duplicate).unwrap_err();
        assert!(error.to_string().contains("duplicate M corner id 2"));
    }

    #[test]
    fn hex_native_quality_supports_two_placeholder_rows() {
        let mesh = GridfileMeshPoints {
            m_lon: vec![0.0, 0.0, 0.0, 1.0, 1.0, 0.0],
            m_lat: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
            w_lon: vec![0.0, 0.0, 0.5],
            w_lat: vec![0.0, 0.0, 0.5],
            m_to_w: vec![1, 1, 1, 1, 1, 1],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 4, 5],
            w_to_m_width: 4,
            n_w: vec![1, 1, 4],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };

        let input = quality_input_from_gridfile_hex_native(&mesh).unwrap();

        assert_eq!(input.cells.len(), 1);
        assert_eq!(input.cells[0].vertices, vec![2, 3, 4, 5]);
    }
}
