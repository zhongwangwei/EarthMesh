//! Exact whole-cell binding to an explicit parent; no proximity or filename inference.
use crate::gridfile_quality_input::{
    read_gridfile_cell_lineages, validate_gridfile_hex_native_rings,
};
use crate::{gridfile_m_row_layout, gridfile_w_row_layout, GridfileMeshPoints};
use rayon::prelude::*;
use std::sync::atomic::{AtomicBool, Ordering};
use std::{io, path::Path};

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

// Refinement siblings share an ancestor. Exact site + ancestry binds a row;
// neither ancestry alone nor a nearest-neighbour coordinate search can do so.
fn lineage_site(id: i64, lon: f64, lat: f64) -> io::Result<(i64, u64, u64)> {
    if id <= 0 || !lon.is_finite() || !lat.is_finite() {
        return Err(invalid(
            "whole-cell identity requires positive ancestry and finite coordinates",
        ));
    }
    let bits = |value: f64| if value == 0.0 { 0 } else { value.to_bits() };
    Ok((id, bits(lon), bits(lat)))
}

/// Return parent MPAS cell indices in final native W order. Native placeholder
/// layouts and lineage values may differ from canonical connectivity indices.
pub fn verify_whole_cell_lineage(
    source: &Path,
    output: &Path,
    grid: &GridfileMeshPoints,
) -> io::Result<Vec<usize>> {
    let original = crate::read_gridfile_mesh_points(source)?;
    verify_whole_cell_lineage_with_parent(source, output, grid, &original)
}

/// Same as [`verify_whole_cell_lineage`], reusing an already-loaded `original`
/// parent `GridfileMeshPoints` to avoid re-reading large global parent files.
pub fn verify_whole_cell_lineage_with_parent(
    source: &Path,
    output: &Path,
    grid: &GridfileMeshPoints,
    original: &GridfileMeshPoints,
) -> io::Result<Vec<usize>> {
    validate_gridfile_hex_native_rings(original)?;
    validate_gridfile_hex_native_rings(grid)?;
    let m_layout = gridfile_m_row_layout(grid);
    let w_layout = gridfile_w_row_layout(grid);
    let source_m = gridfile_m_row_layout(original);
    let source_w = gridfile_w_row_layout(original);
    let mut matched = match_parent_rows(source, output, grid, original, false)?;
    matched[1]
        .par_iter()
        .enumerate()
        .try_for_each(|(index, &parent_row)| -> io::Result<()> {
            let row = w_layout.first_physical_row + index;
            let count = grid.n_w[row] as usize; // native adapters validated count/indices
            if original.n_w[parent_row] != grid.n_w[row] {
                return Err(invalid(
                    "whole-cell delivery changed a parent's corner count",
                ));
            }
            let source_start = parent_row * original.w_to_m_width;
            let row_start = row * grid.w_to_m_width;
            let ok = if count <= 16 {
                let mut parent_ring = [0i64; 16];
                let mut ring = [0i64; 16];
                for (slot, &id) in original.w_to_m[source_start..source_start + count]
                    .iter()
                    .enumerate()
                {
                    let r = source_m
                        .physical_row_for_canonical_id(id, original.m_lon.len())
                        .ok_or_else(|| invalid("parent corner index is invalid"))?;
                    parent_ring[slot] = r as i64;
                }
                for (slot, &id) in grid.w_to_m[row_start..row_start + count].iter().enumerate() {
                    let r = m_layout
                        .physical_row_for_canonical_id(id, grid.m_lon.len())
                        .ok_or_else(|| invalid("selected corner index is invalid"))?;
                    ring[slot] = matched[0][r - m_layout.first_physical_row] as i64;
                }
                same_cycle(&ring[..count], &parent_ring[..count])
            } else {
                let parent_ring = original.w_to_m[source_start..source_start + count]
                    .iter()
                    .map(|&id| {
                        let r = source_m
                            .physical_row_for_canonical_id(id, original.m_lon.len())
                            .ok_or_else(|| invalid("parent corner index is invalid"))?;
                        Ok(r as i64)
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                let ring = grid.w_to_m[row_start..row_start + count]
                    .iter()
                    .map(|&id| {
                        let r = m_layout
                            .physical_row_for_canonical_id(id, grid.m_lon.len())
                            .ok_or_else(|| invalid("selected corner index is invalid"))?;
                        Ok(matched[0][r - m_layout.first_physical_row] as i64)
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                same_cycle(&ring, &parent_ring)
            };
            if !ok {
                return Err(invalid(
                    "whole-cell delivery changed a parent's cyclic boundary",
                ));
            }
            Ok(())
        })?;
    Ok(matched
        .pop()
        .unwrap()
        .into_iter()
        .map(|row| row - source_w.first_physical_row + 1)
        .collect())
}

fn match_parent_rows(
    source: &Path,
    output: &Path,
    grid: &GridfileMeshPoints,
    original: &GridfileMeshPoints,
    allow_split_w_vertices: bool,
) -> io::Result<Vec<Vec<usize>>> {
    let lineage = read_gridfile_cell_lineages(output)?;
    let parent_lineage = read_gridfile_cell_lineages(source)?;
    match_parent_rows_from_lineages(
        grid,
        original,
        &lineage,
        &parent_lineage,
        allow_split_w_vertices,
    )
}

fn match_parent_rows_from_lineages(
    grid: &GridfileMeshPoints,
    original: &GridfileMeshPoints,
    lineage: &crate::MethodCGridfileLineages,
    parent_lineage: &crate::MethodCGridfileLineages,
    allow_split_w_vertices: bool,
) -> io::Result<Vec<Vec<usize>>> {
    let m_layout = gridfile_m_row_layout(grid);
    let w_layout = gridfile_w_row_layout(grid);
    let source_m = gridfile_m_row_layout(original);
    let source_w = gridfile_w_row_layout(original);
    let mut matched = Vec::new();
    for (
        part_index,
        (
            lon,
            lat,
            levels,
            ids,
            layout,
            source_lon,
            source_lat,
            source_levels,
            source_ids,
            source_layout,
        ),
    ) in [
        (
            &grid.m_lon,
            &grid.m_lat,
            &grid.m_refine_level,
            &lineage.m,
            m_layout,
            &original.m_lon,
            &original.m_lat,
            &original.m_refine_level,
            &parent_lineage.m,
            source_m,
        ),
        (
            &grid.w_lon,
            &grid.w_lat,
            &grid.w_refine_level,
            &lineage.w,
            w_layout,
            &original.w_lon,
            &original.w_lat,
            &original.w_refine_level,
            &parent_lineage.w,
            source_w,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        if ids.len() != lon.len() || source_ids.len() != source_lon.len() {
            return Err(invalid(
                "whole-cell delivery requires complete M/W parent lineage",
            ));
        }
        let has_levels = !levels.is_empty() || !source_levels.is_empty();
        if has_levels && (levels.len() != lon.len() || source_levels.len() != source_lon.len()) {
            return Err(invalid(
                "whole-cell delivery requires matching complete refinement levels",
            ));
        }
        let first_source = source_layout.first_physical_row;
        let source_count = source_lon.len().saturating_sub(first_source);
        let contiguous_valid = source_count > 0 && source_ids[first_source] > 0 && {
            let base_id = source_ids[first_source];
            (0..source_count).into_par_iter().all(|offset| {
                let row = first_source + offset;
                base_id.checked_add(offset as i64) == Some(source_ids[row])
                    && source_lon[row].is_finite()
                    && source_lat[row].is_finite()
            })
        };

        let rows = if contiguous_valid {
            let base_id = source_ids[first_source];
            let matched_rows = (layout.first_physical_row..lon.len())
                .into_par_iter()
                .map(|row| -> io::Result<usize> {
                    let key = lineage_site(ids[row], lon[row], lat[row])?;
                    let Some(offset) = key
                        .0
                        .checked_sub(base_id)
                        .and_then(|d| usize::try_from(d).ok())
                    else {
                        return Err(invalid("whole-cell lineage points outside explicit parent"));
                    };
                    let Some(parent) = first_source.checked_add(offset) else {
                        return Err(invalid("whole-cell lineage points outside explicit parent"));
                    };
                    if parent >= source_lon.len() {
                        return Err(invalid("whole-cell lineage points outside explicit parent"));
                    }
                    let parent_key =
                        lineage_site(source_ids[parent], source_lon[parent], source_lat[parent])?;
                    if parent_key != key {
                        return Err(invalid("whole-cell lineage points outside explicit parent"));
                    }
                    if has_levels && levels[row] != source_levels[parent] {
                        return Err(invalid(
                            "whole-cell delivery changed parent coordinates, levels or identity",
                        ));
                    }
                    Ok(parent)
                })
                .collect::<io::Result<Vec<_>>>()?;
            if part_index == 0 || !allow_split_w_vertices {
                let used: Vec<AtomicBool> = (0..source_lon.len())
                    .into_par_iter()
                    .map(|_| AtomicBool::new(false))
                    .collect();
                matched_rows
                    .par_iter()
                    .try_for_each(|&parent| -> io::Result<()> {
                        if used[parent].swap(true, Ordering::Relaxed) {
                            return Err(invalid(
                                "whole-cell delivery changed parent coordinates, levels or identity",
                            ));
                        }
                        Ok(())
                    })?;
            }
            matched_rows
        } else {
            let mut parent_entries = (source_layout.first_physical_row..source_lon.len())
                .into_par_iter()
                .map(|row| {
                    Ok((
                        lineage_site(source_ids[row], source_lon[row], source_lat[row])?,
                        row,
                    ))
                })
                .collect::<io::Result<Vec<_>>>()?;
            parent_entries.par_sort_unstable_by_key(|&(key, _)| key);
            if parent_entries.par_windows(2).any(|w| w[0].0 == w[1].0) {
                return Err(invalid(
                    "parent M/W ancestry and exact coordinates are ambiguous",
                ));
            }
            let matched_rows = (layout.first_physical_row..lon.len())
                .into_par_iter()
                .map(|row| -> io::Result<usize> {
                    let key = lineage_site(ids[row], lon[row], lat[row])?;
                    let pos = parent_entries
                        .binary_search_by_key(&key, |&(parent_key, _)| parent_key)
                        .map_err(|_| {
                            invalid("whole-cell lineage points outside explicit parent")
                        })?;
                    let parent = parent_entries[pos].1;
                    if has_levels && levels[row] != source_levels[parent] {
                        return Err(invalid(
                            "whole-cell delivery changed parent coordinates, levels or identity",
                        ));
                    }
                    Ok(parent)
                })
                .collect::<io::Result<Vec<_>>>()?;
            let mut used = vec![false; source_lon.len()];
            for &parent in &matched_rows {
                if used[parent] && (part_index == 0 || !allow_split_w_vertices) {
                    return Err(invalid(
                        "whole-cell delivery changed parent coordinates, levels or identity",
                    ));
                }
                used[parent] = true;
            }
            matched_rows
        };
        matched.push(rows);
    }
    Ok(matched)
}

/// Return parent M indices for complete native triangles, not truncated W duals.
pub fn verify_whole_triangle_lineage(
    source: &Path,
    output: &Path,
    grid: &GridfileMeshPoints,
) -> io::Result<Vec<usize>> {
    let original = crate::read_gridfile_mesh_points(source)?;
    crate::gridfile_quality_input::quality_input_from_gridfile(&original)?;
    crate::gridfile_quality_input::quality_input_from_gridfile(grid)?;
    let m_layout = gridfile_m_row_layout(grid);
    let w_layout = gridfile_w_row_layout(grid);
    let source_m = gridfile_m_row_layout(&original);
    let source_w = gridfile_w_row_layout(&original);
    // A regional TRI carve may split a pinched vertex into disconnected fans.
    // Their W rows keep the same exact parent site; M triangles remain unique.
    let matched = match_parent_rows(source, output, grid, &original, true)?;
    for (index, &parent_row) in matched[0].iter().enumerate() {
        let row = m_layout.first_physical_row + index;
        let parent_corners = original.m_to_w[parent_row * 3..parent_row * 3 + 3]
            .iter()
            .map(|&id| {
                source_w
                    .physical_row_for_canonical_id(id, original.w_lon.len())
                    .map(|row| row as i64)
                    .ok_or_else(|| invalid("parent triangle corner is invalid"))
            })
            .collect::<io::Result<Vec<_>>>()?;
        let corners = grid.m_to_w[row * 3..row * 3 + 3]
            .iter()
            .map(|&id| {
                let row = w_layout
                    .physical_row_for_canonical_id(id, grid.w_lon.len())
                    .ok_or_else(|| invalid("selected triangle corner is invalid"))?;
                Ok(matched[1][row - w_layout.first_physical_row] as i64)
            })
            .collect::<io::Result<Vec<_>>>()?;
        if !same_cycle(&corners, &parent_corners) {
            return Err(invalid(
                "whole-cell delivery changed a parent's triangle corners",
            ));
        }
    }
    Ok(matched[0]
        .iter()
        .map(|row| row - source_m.first_physical_row + 1)
        .collect())
}

/// Verify triangle lineage when boundary snapping performed `expected_flips`
/// 2-2 edge flips: every unflipped triangle (`m_lineage > 1`) must match its
/// exact parent face's 3 `w_lineage` vertices, and flipped triangles
/// (`m_lineage == 0`) must be non-empty and at most `2 * expected_flips`.
pub fn verify_partial_triangle_lineage_with_flips(
    source: &Path,
    output: &Path,
    grid: &GridfileMeshPoints,
    expected_flips: usize,
) -> io::Result<usize> {
    use std::collections::HashMap;
    let original = crate::read_gridfile_mesh_points(source)?;
    crate::gridfile_quality_input::quality_input_from_gridfile(&original)?;
    crate::gridfile_quality_input::quality_input_from_gridfile(grid)?;
    let out_lin = read_gridfile_cell_lineages(output)?;
    let src_lin = read_gridfile_cell_lineages(source)?;
    let m_layout = gridfile_m_row_layout(grid);
    let w_layout = gridfile_w_row_layout(grid);
    let src_m_layout = gridfile_m_row_layout(&original);
    let src_w_layout = gridfile_w_row_layout(&original);

    let mut parent_faces: HashMap<i64, [i64; 3]> = HashMap::new();
    for src_row in src_m_layout.first_physical_row..original.m_lon.len() {
        let Some(&mid) = src_lin.m.get(src_row) else {
            return Err(invalid("parent gridfile is missing m_lineage"));
        };
        if mid <= 1 {
            continue;
        }
        let mut corners = [0i64; 3];
        for (k, &wid) in original.m_to_w[src_row * 3..src_row * 3 + 3]
            .iter()
            .enumerate()
        {
            let w_row = src_w_layout
                .physical_row_for_canonical_id(wid, original.w_lon.len())
                .ok_or_else(|| invalid("parent triangle corner is invalid"))?;
            let w_anc = *src_lin
                .w
                .get(w_row)
                .ok_or_else(|| invalid("parent gridfile is missing w_lineage"))?;
            corners[k] = w_anc;
        }
        corners.sort_unstable();
        parent_faces.insert(mid, corners);
    }

    let mut flipped_rows = 0usize;
    for out_row in m_layout.first_physical_row..grid.m_lon.len() {
        let mid = *out_lin
            .m
            .get(out_row)
            .ok_or_else(|| invalid("published gridfile is missing m_lineage"))?;
        if mid == 0 {
            flipped_rows += 1;
            continue;
        }
        let Some(parent_corners) = parent_faces.get(&mid) else {
            return Err(invalid(&format!(
                "published triangle lineage {mid} does not exist in parent"
            )));
        };
        let mut corners = [0i64; 3];
        for (k, &wid) in grid.m_to_w[out_row * 3..out_row * 3 + 3].iter().enumerate() {
            let w_row = w_layout
                .physical_row_for_canonical_id(wid, grid.w_lon.len())
                .ok_or_else(|| invalid("selected triangle corner is invalid"))?;
            corners[k] = *out_lin
                .w
                .get(w_row)
                .ok_or_else(|| invalid("published gridfile is missing w_lineage"))?;
        }
        corners.sort_unstable();
        if corners != *parent_corners {
            return Err(invalid(&format!(
                "unflipped triangle lineage {mid} changed parent vertices: parent={parent_corners:?} final={corners:?}"
            )));
        }
    }
    if flipped_rows == 0 || flipped_rows > expected_flips.saturating_mul(2) {
        return Err(invalid(&format!(
            "flipped triangle count {flipped_rows} is inconsistent with {expected_flips} recorded edge flips"
        )));
    }
    Ok(flipped_rows)
}

pub fn same_cycle(a: &[i64], b: &[i64]) -> bool {
    if a.is_empty() || a.len() != b.len() {
        return false;
    }
    let Some(start) = b.iter().position(|&id| id == a[0]) else {
        return false;
    };
    // Reversal is the established outward-winding normalization, not a geometry edit.
    (0..a.len()).all(|i| a[i] == b[(start + i) % b.len()])
        || (0..a.len()).all(|i| a[i] == b[(start + b.len() - i) % b.len()])
}

#[cfg(test)]
mod tests {
    use super::{lineage_site, match_parent_rows_from_lineages};
    use crate::{GridfileMeshPoints, MethodCGridfileLineages};

    fn dummy_grid(
        m_lon: Vec<f64>,
        m_lat: Vec<f64>,
        w_lon: Vec<f64>,
        w_lat: Vec<f64>,
    ) -> GridfileMeshPoints {
        GridfileMeshPoints {
            m_to_w: vec![1; m_lon.len() * 3],
            m_lon,
            m_lat,
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: Vec::new(),
            w_to_m_width: 0,
            n_w: Vec::new(),
            w_lon,
            w_lat,
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        }
    }

    #[test]
    fn exact_lineage_site_preserves_zero_equivalence_and_rejects_invalid_identity() {
        assert_eq!(
            lineage_site(1, -0.0, 0.0).unwrap(),
            lineage_site(1, 0.0, -0.0).unwrap()
        );
        assert_ne!(
            lineage_site(1, 10.0, 20.0).unwrap(),
            lineage_site(1, 10.0, 20.000000000001).unwrap()
        );
        for (id, lon, lat) in [
            (0, 0.0, 0.0),
            (-1, 0.0, 0.0),
            (1, f64::NAN, 0.0),
            (1, 0.0, f64::INFINITY),
        ] {
            assert!(lineage_site(id, lon, lat).is_err());
        }
    }

    #[test]
    fn match_parent_rows_contiguous_fast_path_matches_and_validates() {
        let mut parent = dummy_grid(
            vec![0.0, 0.0, 1.0, 2.0, 3.0],
            vec![0.0, 0.0, 10.0, 20.0, 30.0],
            vec![0.0, 0.0, 4.0, 5.0],
            vec![0.0, 0.0, 40.0, 50.0],
        );
        parent.m_refine_level = vec![0, 0, 1, 2, 1];
        parent.w_refine_level = vec![0, 0, 1, 2];
        let parent_lineage = MethodCGridfileLineages {
            m: vec![0, 0, 2, 3, 4],
            w: vec![0, 0, 2, 3],
        };

        let mut selected = dummy_grid(
            vec![0.0, 0.0, 3.0, 1.0],
            vec![0.0, 0.0, 30.0, 10.0],
            vec![0.0, 0.0, 5.0],
            vec![0.0, 0.0, 50.0],
        );
        selected.m_refine_level = vec![0, 0, 1, 1];
        selected.w_refine_level = vec![0, 0, 2];
        let selected_lineage = MethodCGridfileLineages {
            m: vec![0, 0, 4, 2],
            w: vec![0, 0, 3],
        };

        let matched = match_parent_rows_from_lineages(
            &selected,
            &parent,
            &selected_lineage,
            &parent_lineage,
            false,
        )
        .unwrap();
        assert_eq!(matched, vec![vec![4, 2], vec![3]]);

        // Coordinate mismatch must be rejected on fast path.
        selected.w_lon[2] = 5.5;
        assert!(match_parent_rows_from_lineages(
            &selected,
            &parent,
            &selected_lineage,
            &parent_lineage,
            false,
        )
        .is_err());
        selected.w_lon[2] = 5.0;

        // Level mismatch must be rejected on fast path.
        selected.w_refine_level[2] = 9;
        assert!(match_parent_rows_from_lineages(
            &selected,
            &parent,
            &selected_lineage,
            &parent_lineage,
            false,
        )
        .is_err());
        selected.w_refine_level[2] = 2;

        // Out-of-range id must be rejected on fast path.
        let bad_lineage = MethodCGridfileLineages {
            m: vec![0, 0, 4, 99],
            w: vec![0, 0, 3],
        };
        assert!(match_parent_rows_from_lineages(
            &selected,
            &parent,
            &bad_lineage,
            &parent_lineage,
            false,
        )
        .is_err());

        // Non-contiguous fallback yields identical mapping.
        let non_contig_parent_lineage = MethodCGridfileLineages {
            m: vec![0, 0, 10, 20, 30],
            w: vec![0, 0, 10, 30],
        };
        let non_contig_selected_lineage = MethodCGridfileLineages {
            m: vec![0, 0, 30, 10],
            w: vec![0, 0, 30],
        };
        let fallback = match_parent_rows_from_lineages(
            &selected,
            &parent,
            &non_contig_selected_lineage,
            &non_contig_parent_lineage,
            false,
        )
        .unwrap();
        assert_eq!(fallback, matched);
    }
}
