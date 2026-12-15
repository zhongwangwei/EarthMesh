use crate::validate_unstructured_mesh;
use crate::CompactMpasMesh;
use crate::LonLatPoint;
use crate::MpasMesh;
use crate::UnstructuredMesh;
use earthmesh_mesh::LonLatDegrees;
use rayon::prelude::*;
use std::borrow::Cow;
use std::io;

pub fn normalize_unstructured_mesh_placeholder_rows(
    mesh: &UnstructuredMesh,
) -> io::Result<UnstructuredMesh> {
    validate_unstructured_mesh(mesh)?;
    let max_cell_id = mesh
        .m_to_w
        .iter()
        .flat_map(|row| row.iter().copied())
        .filter_map(|value| usize::try_from(value).ok())
        .max()
        .unwrap_or(0);
    let max_triangle_id = mesh
        .w_to_m
        .iter()
        .flat_map(|row| row.iter().copied())
        .filter_map(|value| usize::try_from(value).ok())
        .max()
        .unwrap_or(0);
    let missing_cell_placeholder = max_cell_id >= mesh.w_points.len();
    let missing_triangle_placeholder = max_triangle_id >= mesh.m_points.len();

    if !missing_cell_placeholder && !missing_triangle_placeholder {
        return Ok(mesh.clone());
    }

    let mut normalized = mesh.clone();
    let placeholder = LonLatPoint { lon: 0.0, lat: 0.0 };
    if has_single_placeholder_row(mesh) {
        if missing_triangle_placeholder {
            normalized.m_points.insert(0, placeholder);
            normalized.m_to_w.insert(0, [1, 1, 1]);
        }
        if missing_cell_placeholder {
            normalized.w_points.insert(0, placeholder);
            normalized.w_to_m.insert(0, vec![1]);
            normalized.n_w_to_m.insert(0, 1);
        }
        return Ok(normalized);
    }

    if missing_triangle_placeholder {
        for row in &mut normalized.w_to_m {
            for value in row {
                if *value > 0 {
                    *value = value.checked_add(1).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "triangle id overflow while inserting Canonical placeholder rows",
                        )
                    })?;
                }
            }
        }
    }
    if missing_cell_placeholder {
        for row in &mut normalized.m_to_w {
            for value in row {
                if *value > 0 {
                    *value = value.checked_add(1).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "cell id overflow while inserting Canonical placeholder rows",
                        )
                    })?;
                }
            }
        }
    }
    if missing_triangle_placeholder {
        normalized.m_points.splice(0..0, [placeholder, placeholder]);
        normalized.m_to_w.splice(0..0, [[1, 1, 1], [1, 1, 1]]);
    }
    if missing_cell_placeholder {
        normalized.w_points.splice(0..0, [placeholder, placeholder]);
        normalized.w_to_m.splice(0..0, [vec![1], vec![1]]);
        normalized.n_w_to_m.splice(0..0, [1, 1]);
    }
    Ok(normalized)
}

pub(super) fn normalize_mpas_placeholder_inputs(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
) -> io::Result<(UnstructuredMesh, Vec<f64>)> {
    if cellwidth.len() != mesh.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match w_points length {}",
                cellwidth.len(),
                mesh.w_points.len()
            ),
        ));
    }

    let normalized = normalize_unstructured_mesh_placeholder_rows(mesh)?;
    let mut normalized_cellwidth = cellwidth.to_vec();
    if normalized.w_points.len() > cellwidth.len() {
        let missing_placeholders = normalized.w_points.len() - cellwidth.len();
        let placeholder_cellwidth = normalized_cellwidth.first().copied().unwrap_or(1.0);
        for _ in 0..missing_placeholders {
            normalized_cellwidth.insert(0, placeholder_cellwidth);
        }
    }
    if normalized_cellwidth.len() != normalized.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match normalized w_points length {}",
                normalized_cellwidth.len(),
                normalized.w_points.len()
            ),
        ));
    }

    Ok((normalized, normalized_cellwidth))
}

pub(super) struct NormalizedCompactBuildInputs {
    pub(super) trim_c: usize,
    pub(super) trim_v: usize,
    pub(super) cells_on_triangle: Vec<[usize; 3]>,
    pub(super) vertices_on_cell: Vec<[u32; 10]>,
    pub(super) n_edges_on_cell: Vec<usize>,
    pub(super) triangle_lonlat: Vec<LonLatDegrees>,
    pub(super) cell_lonlat: Vec<LonLatDegrees>,
    pub(super) mesh_density: Vec<f64>,
}

/// Validates and extracts normalized 1-based MPAS build arrays directly in parallel
/// without cloning or serial `Vec::insert(0)` shifting of multi-hundred-million row buffers.
pub(super) fn extract_normalized_compact_inputs(
    mut mesh_cow: Cow<'_, UnstructuredMesh>,
    cellwidth: &[f64],
) -> io::Result<NormalizedCompactBuildInputs> {
    let mesh_ref = mesh_cow.as_ref();
    validate_unstructured_mesh(mesh_ref)?;
    if cellwidth.len() != mesh_ref.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match w_points length {}",
                cellwidth.len(),
                mesh_ref.w_points.len()
            ),
        ));
    }
    if cellwidth
        .par_iter()
        .any(|value| !value.is_finite() || *value <= 0.0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cellwidth values must be finite and positive",
        ));
    }

    let max_cell_id = mesh_ref
        .m_to_w
        .par_iter()
        .map(|row| {
            row.iter()
                .copied()
                .filter_map(|value| usize::try_from(value).ok())
                .max()
                .unwrap_or(0)
        })
        .reduce(|| 0, usize::max);
    let max_triangle_id = mesh_ref
        .w_to_m
        .par_iter()
        .map(|row| {
            row.iter()
                .copied()
                .filter_map(|value| usize::try_from(value).ok())
                .max()
                .unwrap_or(0)
        })
        .reduce(|| 0, usize::max);

    let missing_cell_placeholder = max_cell_id >= mesh_ref.w_points.len();
    let missing_triangle_placeholder = max_triangle_id >= mesh_ref.m_points.len();
    let (prepend_m, shift_m_ids, prepend_w, shift_w_ids) =
        if !missing_cell_placeholder && !missing_triangle_placeholder {
            (0usize, 0i32, 0usize, 0i32)
        } else if has_single_placeholder_row(mesh_ref) {
            (
                usize::from(missing_triangle_placeholder),
                0i32,
                usize::from(missing_cell_placeholder),
                0i32,
            )
        } else {
            (
                if missing_triangle_placeholder { 2 } else { 0 },
                if missing_triangle_placeholder { 1 } else { 0 },
                if missing_cell_placeholder { 2 } else { 0 },
                if missing_cell_placeholder { 1 } else { 0 },
            )
        };

    let norm_m_len = prepend_m + mesh_ref.m_points.len();
    let norm_w_len = prepend_w + mesh_ref.w_points.len();

    let w_is_sentinel = |vrow: usize| -> bool {
        if vrow < prepend_w {
            return true;
        }
        let src = vrow - prepend_w;
        mesh_ref
            .w_points
            .get(src)
            .is_some_and(|p| p.lon == 0.0 && p.lat == 0.0)
            && mesh_ref.n_w_to_m.get(src).is_some_and(|&count| {
                (0..=1).contains(&count)
                    && mesh_ref.w_to_m.get(src).is_some_and(|ring| {
                        let count = count as usize;
                        if count > ring.len() {
                            return false;
                        }
                        ring.windows(2).all(|pair| {
                            let a = if pair[0] > 0 {
                                pair[0].saturating_add(shift_m_ids)
                            } else {
                                pair[0]
                            };
                            let b = if pair[1] > 0 {
                                pair[1].saturating_add(shift_m_ids)
                            } else {
                                pair[1]
                            };
                            a == b
                        })
                    })
            })
    };
    let first_physical_w = if w_is_sentinel(0) && w_is_sentinel(1) {
        2usize
    } else {
        usize::from(w_is_sentinel(0))
    };
    let trim_c = first_physical_w.saturating_sub(1);

    let m_is_sentinel = |vrow: usize| -> bool {
        if vrow < prepend_m {
            return true;
        }
        let src = vrow - prepend_m;
        mesh_ref
            .m_points
            .get(src)
            .is_some_and(|p| p.lon == 0.0 && p.lat == 0.0)
            && mesh_ref.m_to_w.get(src).is_some_and(|ids| {
                ids.windows(2).all(|pair| {
                    let a = if pair[0] > 0 {
                        pair[0].saturating_add(shift_w_ids)
                    } else {
                        pair[0]
                    };
                    let b = if pair[1] > 0 {
                        pair[1].saturating_add(shift_w_ids)
                    } else {
                        pair[1]
                    };
                    a == b
                })
            })
    };
    let trim_v = usize::from(m_is_sentinel(0) && m_is_sentinel(1));

    let cells_on_triangle = {
        let mut out = vec![[1usize; 3]; norm_m_len];
        out[prepend_m..]
            .par_iter_mut()
            .zip(mesh_cow.as_ref().m_to_w.par_iter())
            .enumerate()
            .try_for_each(|(src_idx, (dst, row))| -> io::Result<()> {
                let row_idx = prepend_m + src_idx;
                for (slot, raw) in row.iter().copied().enumerate() {
                    let shifted = if raw > 0 && shift_w_ids > 0 {
                        raw.checked_add(shift_w_ids).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                "cell id overflow while inserting Canonical placeholder rows",
                            )
                        })?
                    } else {
                        raw
                    };
                    if shifted < 0 {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "m_to_w row {row_idx} slot {slot} has negative cell id {shifted}"
                            ),
                        ));
                    }
                    let val = shifted as usize;
                    if val >= norm_w_len {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "m_to_w row {row_idx} canonicals cell id {val}, but only {norm_w_len} cell rows exist"
                            ),
                        ));
                    }
                    dst[slot] = val;
                }
                Ok(())
            })?;
        out
    };
    if let Cow::Owned(owned) = &mut mesh_cow {
        owned.m_to_w = Vec::new();
    }

    let vertices_on_cell = {
        let mut out = vec![[0u32; 10]; norm_w_len];
        for slot in out.iter_mut().take(prepend_w) {
            slot[0] = 1;
        }
        out[prepend_w..]
            .par_iter_mut()
            .zip(mesh_cow.as_ref().w_to_m.par_iter())
            .enumerate()
            .try_for_each(|(src_idx, (dst, row))| -> io::Result<()> {
                let row_idx = prepend_w + src_idx;
                if row.len() > 10 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "w_to_m row {row_idx} width {} exceeds MPAS maxEdges 10",
                            row.len()
                        ),
                    ));
                }
                for (slot, raw) in row.iter().copied().enumerate() {
                    let shifted = if raw > 0 && shift_m_ids > 0 {
                        raw.checked_add(shift_m_ids).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                "triangle id overflow while inserting Canonical placeholder rows",
                            )
                        })?
                    } else {
                        raw
                    };
                    if shifted < 0 {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "w_to_m row {row_idx} slot {slot} has negative triangle id {shifted}"
                            ),
                        ));
                    }
                    let val = shifted as usize;
                    if val >= norm_m_len {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "w_to_m row {row_idx} canonicals triangle id {val}, but only {norm_m_len} triangle rows exist"
                            ),
                        ));
                    }
                    dst[slot] = shifted as u32;
                }
                Ok(())
            })?;
        out
    };
    if let Cow::Owned(owned) = &mut mesh_cow {
        owned.w_to_m = Vec::new();
    }

    let n_edges_on_cell = {
        let mut out = vec![1usize; norm_w_len];
        out[prepend_w..]
            .par_iter_mut()
            .zip(mesh_cow.as_ref().n_w_to_m.par_iter())
            .try_for_each(|(dst, &val)| -> io::Result<()> {
                *dst = val as usize;
                Ok(())
            })?;
        out
    };
    if let Cow::Owned(owned) = &mut mesh_cow {
        owned.n_w_to_m = Vec::new();
    }

    let triangle_lonlat = {
        let mut out = vec![LonLatDegrees::new(0.0, 0.0); norm_m_len];
        out[prepend_m..]
            .par_iter_mut()
            .zip(mesh_cow.as_ref().m_points.par_iter())
            .for_each(|(dst, pt)| {
                *dst = LonLatDegrees::new(pt.lon, pt.lat);
            });
        out
    };
    if let Cow::Owned(owned) = &mut mesh_cow {
        owned.m_points = Vec::new();
    }

    let cell_lonlat = {
        let mut out = vec![LonLatDegrees::new(0.0, 0.0); norm_w_len];
        out[prepend_w..]
            .par_iter_mut()
            .zip(mesh_cow.as_ref().w_points.par_iter())
            .for_each(|(dst, pt)| {
                *dst = LonLatDegrees::new(pt.lon, pt.lat);
            });
        out
    };
    drop(mesh_cow);

    // Since prepended placeholder width equals cellwidth[0], min over normalized == min over cellwidth.
    let placeholder_cellwidth = cellwidth.first().copied().unwrap_or(1.0);
    let min_cellwidth = cellwidth
        .par_iter()
        .copied()
        .reduce(|| f64::INFINITY, f64::min);
    let mut mesh_density = vec![0.0f64; norm_w_len.saturating_sub(trim_c)];
    if prepend_w > trim_c {
        let head = prepend_w - trim_c;
        let fill_val = (min_cellwidth / placeholder_cellwidth).powi(4);
        for slot in &mut mesh_density[..head] {
            *slot = fill_val;
        }
        mesh_density[head..]
            .par_iter_mut()
            .zip(cellwidth.par_iter())
            .for_each(|(dst, &w)| *dst = (min_cellwidth / w).powi(4));
    } else {
        let skip = trim_c - prepend_w;
        mesh_density
            .par_iter_mut()
            .zip(cellwidth[skip..].par_iter())
            .for_each(|(dst, &w)| *dst = (min_cellwidth / w).powi(4));
    }

    Ok(NormalizedCompactBuildInputs {
        trim_c,
        trim_v,
        cells_on_triangle,
        vertices_on_cell,
        n_edges_on_cell,
        triangle_lonlat,
        cell_lonlat,
        mesh_density,
    })
}

pub(super) fn needs_placeholder_normalization(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
) -> io::Result<bool> {
    if cellwidth.len() != mesh.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match w_points length {}",
                cellwidth.len(),
                mesh.w_points.len()
            ),
        ));
    }
    validate_unstructured_mesh(mesh)?;
    let max_cell_id = mesh
        .m_to_w
        .par_iter()
        .map(|row| {
            row.iter()
                .copied()
                .filter_map(|value| usize::try_from(value).ok())
                .max()
                .unwrap_or(0)
        })
        .reduce(|| 0, usize::max);
    let max_triangle_id = mesh
        .w_to_m
        .par_iter()
        .map(|row| {
            row.iter()
                .copied()
                .filter_map(|value| usize::try_from(value).ok())
                .max()
                .unwrap_or(0)
        })
        .reduce(|| 0, usize::max);
    Ok(max_cell_id >= mesh.w_points.len() || max_triangle_id >= mesh.m_points.len())
}

pub(super) fn normalize_mpas_placeholder_inputs_cow<'a>(
    mesh: &'a UnstructuredMesh,
    cellwidth: &'a [f64],
) -> io::Result<(Cow<'a, UnstructuredMesh>, Cow<'a, [f64]>)> {
    if !needs_placeholder_normalization(mesh, cellwidth)? {
        return Ok((Cow::Borrowed(mesh), Cow::Borrowed(cellwidth)));
    }
    let (normalized, normalized_cellwidth) = normalize_mpas_placeholder_inputs(mesh, cellwidth)?;
    Ok((Cow::Owned(normalized), Cow::Owned(normalized_cellwidth)))
}

pub(super) fn trim_mpas_inserted_placeholder_rows(
    mesh: &mut MpasMesh,
    extra_cell_rows: usize,
    extra_vertex_rows: usize,
) {
    let extra_edge_rows = extra_cell_rows.max(extra_vertex_rows);
    if extra_cell_rows == 0 && extra_vertex_rows == 0 && extra_edge_rows == 0 {
        return;
    }
    rayon::scope(|s| {
        if extra_cell_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.lat_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.lon_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.x_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.y_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.z_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.n_edges_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.vertices_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.area_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.mesh_density, extra_cell_rows));
        }
        if extra_vertex_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.lat_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.lon_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.x_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.y_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.z_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_on_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.area_triangle, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.kite_areas_on_vertex, extra_vertex_rows));
        }
        if extra_edge_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.lat_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.lon_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.x_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.y_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.z_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.vertices_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.n_edges_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.dv_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.dc_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.angle_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.weights_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.error_segment, extra_edge_rows));
        }
    });
}

#[allow(dead_code)]
pub(super) fn trim_compact_mpas_inserted_placeholder_rows(
    mesh: &mut CompactMpasMesh,
    extra_cell_rows: usize,
    extra_vertex_rows: usize,
) {
    let extra_edge_rows = extra_cell_rows.max(extra_vertex_rows);
    if extra_cell_rows == 0 && extra_vertex_rows == 0 && extra_edge_rows == 0 {
        return;
    }
    rayon::scope(|s| {
        if extra_cell_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.cell_lonlat, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_xyz, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.n_edges_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.vertices_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_on_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.area_cell, extra_cell_rows));
            s.spawn(|_| drain_prefix(&mut mesh.mesh_density, extra_cell_rows));
        }
        if extra_vertex_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.vertex_lonlat, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.vertices_xyz, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_on_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.area_triangle, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.kite_cells_on_vertex, extra_vertex_rows));
            s.spawn(|_| drain_prefix(&mut mesh.kite_areas_on_vertex, extra_vertex_rows));
        }
        if extra_edge_rows > 0 {
            s.spawn(|_| drain_prefix(&mut mesh.edge_lonlat, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.edges_xyz, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.cells_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.vertices_on_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.dv_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.dc_edge, extra_edge_rows));
            s.spawn(|_| drain_prefix(&mut mesh.angle_edge, extra_edge_rows));
        }
    });
}

pub(super) fn normalized_mpas_output_trim_counts(mesh: &UnstructuredMesh) -> (usize, usize) {
    // Keep one internal row for the MPAS writer to drop. Both explicit dummy
    // rows and rows inserted during normalization obey the same rule.
    let cells = crate::unstructured_mesh_support::unstructured_w_row_layout(mesh)
        .first_physical_row
        .saturating_sub(1);
    let triangles = usize::from((0..2).all(|row| {
        mesh.m_points
            .get(row)
            .is_some_and(|point| point.lon == 0.0 && point.lat == 0.0)
            && mesh
                .m_to_w
                .get(row)
                .is_some_and(|ids| ids.windows(2).all(|pair| pair[0] == pair[1]))
    }));
    (cells, triangles)
}

fn drain_prefix<T>(values: &mut Vec<T>, count: usize) {
    values.drain(0..count);
}

fn has_single_placeholder_row(mesh: &UnstructuredMesh) -> bool {
    mesh.m_to_w
        .first()
        .is_some_and(|row| row.iter().all(|value| *value == 1))
        && mesh
            .w_to_m
            .first()
            .is_some_and(|row| !row.is_empty() && row.iter().all(|value| *value == 1))
        && mesh
            .n_w_to_m
            .first()
            .is_some_and(|value| matches!(*value, 0 | 1))
}
