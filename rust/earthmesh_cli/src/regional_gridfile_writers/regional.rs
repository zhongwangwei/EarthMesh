use crate::ensure_leading_mask_postproc_placeholder;
use crate::finalize_mask_postproc_layout_with_reindex_report;
use crate::mask_postproc_layout_from_unstructured_mesh;
use crate::mesh_row_for_canonical_id;
use crate::read_unstructured_mesh_netcdf;
use crate::write_unstructured_mesh_netcdf_with_metadata;
use crate::GridRegion;
use crate::MaskPostprocLayout;
use crate::PreparedGridRegion;
use std::io;
use std::path::Path;

use super::levels::{final_method_c_metadata_for_mask_postproc, refine_levels_from_gridfile};

/// Carve a global gridfile down to `region` and write the regional gridfile, in
/// pure Rust. Reuses the engine's mask-postproc compaction/re-index: cells whose
/// centre is outside the region are dropped and the mesh is renumbered. The
/// gridfile's leading placeholder (Canonical id 1 / array index 0) is preserved.
/// Returns the number of cells kept. `mode_grid` selects the primal cells
/// (`hex` -> hexagons / W cells, `tri` -> triangles / M cells).
/// Region unions combine per-member whole-cell selections, not polygon geometry.
pub fn write_regional_gridfile(
    global_gridfile: impl AsRef<Path>,
    regional_gridfile: impl AsRef<Path>,
    region: &GridRegion,
    mode_grid: &str,
) -> io::Result<usize> {
    write_regional_gridfile_with_refine_levels(
        global_gridfile,
        regional_gridfile,
        region,
        mode_grid,
        None,
        None,
    )
}

pub(crate) fn align_mask_postproc_hard_demand(
    demand: &[bool],
    raw_points: usize,
    padded_points: usize,
) -> std::borrow::Cow<'_, [bool]> {
    let shift = padded_points.saturating_sub(raw_points);
    if shift > 0 && demand.len() == raw_points {
        let mut shifted = Vec::with_capacity(padded_points);
        shifted.resize(shift, false);
        shifted.extend_from_slice(demand);
        std::borrow::Cow::Owned(shifted)
    } else {
        std::borrow::Cow::Borrowed(demand)
    }
}

pub fn write_regional_gridfile_with_refine_levels(
    global_gridfile: impl AsRef<Path>,
    regional_gridfile: impl AsRef<Path>,
    region: &GridRegion,
    mode_grid: &str,
    m_refine_level: Option<&[i32]>,
    w_refine_level: Option<&[i32]>,
) -> io::Result<usize> {
    let (kept, _) = write_regional_gridfile_with_refine_levels_and_demand(
        global_gridfile,
        regional_gridfile,
        region,
        mode_grid,
        m_refine_level,
        w_refine_level,
        None,
    )?;
    Ok(kept)
}

pub fn write_regional_gridfile_with_refine_levels_and_demand(
    global_gridfile: impl AsRef<Path>,
    regional_gridfile: impl AsRef<Path>,
    region: &GridRegion,
    mode_grid: &str,
    m_refine_level: Option<&[i32]>,
    w_refine_level: Option<&[i32]>,
    hard_center_demand: Option<&[bool]>,
) -> io::Result<(usize, Option<Vec<bool>>)> {
    let global_gridfile = global_gridfile.as_ref();
    let mesh = read_unstructured_mesh_netcdf(global_gridfile)?;
    let raw_layout = mask_postproc_layout_from_unstructured_mesh(&mesh, mode_grid)?;
    let raw_points = raw_layout.ustr_points;
    let layout = ensure_leading_mask_postproc_placeholder(raw_layout);
    let mut is_in_domain = vec![-1i32; layout.ustr_points];
    let mut kept = 0usize;
    if !is_in_domain.is_empty() {
        is_in_domain[0] = 0;
    }
    if is_in_domain.len() > 1 {
        is_in_domain[1] = 0;
    }
    let region = region.prepared();
    for i in 2..layout.ustr_points {
        if regional_cell_inside(&layout, i, &region, mode_grid) {
            is_in_domain[i] = 1;
            kept += 1;
        }
    }
    let report =
        finalize_mask_postproc_layout_with_reindex_report(&layout, &is_in_domain, mode_grid)?;
    let mut source_metadata = refine_levels_from_gridfile(global_gridfile)?;
    if let Some(levels) = m_refine_level {
        source_metadata.m = levels.to_vec();
    }
    if let Some(levels) = w_refine_level {
        source_metadata.w = levels.to_vec();
    }
    let final_metadata = final_method_c_metadata_for_mask_postproc(
        mode_grid,
        &report,
        &is_in_domain,
        layout.ustr_points,
        &source_metadata,
    )?;
    write_unstructured_mesh_netcdf_with_metadata(
        regional_gridfile,
        &report.mesh,
        final_metadata.slices(),
    )?;
    let clipped_demand = hard_center_demand.map(|demand| {
        let aligned = align_mask_postproc_hard_demand(demand, raw_points, layout.ustr_points);
        let clipped_points = if mode_grid.trim() == "tri" {
            report.mesh.m_points.len()
        } else {
            report.mesh.w_points.len()
        };
        let prefix = clipped_points.saturating_sub(kept);
        let mut out = Vec::with_capacity(clipped_points);
        out.resize(prefix, false);
        for i in 2..layout.ustr_points {
            if is_in_domain[i] == 1 {
                out.push(aligned.get(i).copied().unwrap_or(false));
            }
        }
        out
    });
    Ok((kept, clipped_demand))
}

fn regional_cell_inside(
    layout: &MaskPostprocLayout,
    cell: usize,
    region: &PreparedGridRegion<'_>,
    mode_grid: &str,
) -> bool {
    if let PreparedGridRegion::Any(regions) = region {
        // A TRI's centre and corners must share one member to avoid gap bridges.
        // ponytail: member seams stay conservative; exact union needs geometry merging.
        return regions
            .iter()
            .any(|member| regional_cell_inside(layout, cell, member, mode_grid));
    }
    let Some(center) = layout.center_points.get(cell) else {
        return false;
    };
    if !region.contains(center.lon, center.lat) {
        return false;
    }
    if mode_grid.trim() != "tri" {
        return true;
    }
    let Some(vertices) = layout.center_neighbors.get(cell) else {
        return false;
    };
    vertices.iter().all(|&vertex_id| {
        mesh_row_for_canonical_id(vertex_id as i32, layout.vertex_points.len(), true)
            .and_then(|row| layout.vertex_points.get(row))
            .is_some_and(|point| region.contains(point.lon, point.lat))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LonLatPoint;

    fn close_region() -> GridRegion {
        GridRegion::Close {
            points: vec![
                LonLatPoint {
                    lon: 100.0,
                    lat: 10.0,
                },
                LonLatPoint {
                    lon: 130.0,
                    lat: 10.0,
                },
                LonLatPoint {
                    lon: 130.0,
                    lat: 40.0,
                },
                LonLatPoint {
                    lon: 100.0,
                    lat: 40.0,
                },
            ],
        }
    }

    fn layout_with_vertices(vertices: [(f64, f64); 3]) -> MaskPostprocLayout {
        let mut vertex_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
        ];
        vertex_points.extend(
            vertices
                .into_iter()
                .map(|(lon, lat)| LonLatPoint { lon, lat }),
        );
        MaskPostprocLayout {
            ustr_points: 3,
            ustr_bounds: vertex_points.len(),
            center_points: vec![
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint {
                    lon: 115.0,
                    lat: 25.0,
                },
            ],
            vertex_points,
            center_neighbors: vec![vec![], vec![], vec![2, 3, 4]],
            vertex_neighbors: vec![],
            center_neighbor_counts: vec![0, 0, 3],
            vertex_neighbor_counts: vec![],
        }
    }

    #[test]
    fn tri_regional_clip_rejects_far_vertices_even_when_center_is_inside() {
        let layout = layout_with_vertices([(110.0, 20.0), (120.0, 20.0), (-70.0, 20.0)]);
        assert!(!regional_cell_inside(
            &layout,
            2,
            &close_region().prepared(),
            "tri"
        ));
    }

    #[test]
    fn tri_regional_clip_keeps_cells_with_center_and_vertices_inside() {
        let layout = layout_with_vertices([(110.0, 20.0), (120.0, 20.0), (115.0, 30.0)]);
        assert!(regional_cell_inside(
            &layout,
            2,
            &close_region().prepared(),
            "tri"
        ));
    }

    #[test]
    fn union_selects_whole_cells_without_joining_triangles_across_members() {
        let layout = layout_with_vertices([(110.0, 20.0), (120.0, 20.0), (115.0, 30.0)]);
        let separated = GridRegion::Any(vec![
            GridRegion::Bbox {
                west: 109.0,
                east: 116.0,
                south: 19.0,
                north: 31.0,
            },
            GridRegion::Bbox {
                west: 119.0,
                east: 121.0,
                south: 19.0,
                north: 21.0,
            },
        ]);
        // All sample points belong to the union, but no member contains the
        // whole triangle: its edges would bridge the gap between the regions.
        assert!(separated.contains(115.0, 25.0));
        for point in &layout.vertex_points[2..] {
            assert!(separated.contains(point.lon, point.lat));
        }
        assert!(!regional_cell_inside(
            &layout,
            2,
            &separated.prepared(),
            "tri"
        ));
        assert!(regional_cell_inside(
            &layout,
            2,
            &separated.prepared(),
            "hex"
        ));
        let nested = GridRegion::Any(vec![separated, close_region(), close_region()]);
        assert!(regional_cell_inside(&layout, 2, &nested.prepared(), "tri"));
        assert!(!regional_cell_inside(
            &layout,
            2,
            &GridRegion::Any(vec![]).prepared(),
            "tri"
        ));
        assert!(!regional_cell_inside(
            &layout,
            2,
            &GridRegion::Any(vec![]).prepared(),
            "hex"
        ));
    }

    #[test]
    fn regional_clip_aligns_and_remaps_single_placeholder_hard_center_demand() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_regional_hard_demand_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let state = earthmesh_mesh::gridinit_voronoi_state_canonical(2, 0, 1.0, 0.25, 100).unwrap();
        let global = crate::gridfile_mesh_from_one_based_state(&state.grid, &state.tabs).unwrap();
        let global_path = root.join("global.nc4");
        let regional_path = root.join("regional.nc4");
        crate::write_unstructured_mesh_netcdf(&global_path, &global).unwrap();

        let region = GridRegion::Bbox {
            west: -20.0,
            east: 20.0,
            south: -20.0,
            north: 20.0,
        };
        let target_row = (1..global.w_points.len())
            .find(|&row| region.contains(global.w_points[row].lon, global.w_points[row].lat))
            .expect("hex cell inside bbox");
        let target_lon = global.w_points[target_row].lon;
        let target_lat = global.w_points[target_row].lat;

        let mut demand = vec![false; global.w_points.len()];
        demand[target_row] = true;

        let (kept, clipped) = write_regional_gridfile_with_refine_levels_and_demand(
            &global_path,
            &regional_path,
            &region,
            "hex",
            None,
            None,
            Some(&demand),
        )
        .unwrap();
        let clipped = clipped.expect("remapped demand");
        let regional_mesh = read_unstructured_mesh_netcdf(&regional_path).unwrap();
        assert_eq!(clipped.len(), regional_mesh.w_points.len());
        assert_eq!(clipped.iter().filter(|&&flag| flag).count(), 1);
        let mapped_row = clipped.iter().position(|&flag| flag).unwrap();
        assert!((regional_mesh.w_points[mapped_row].lon - target_lon).abs() < 1e-9);
        assert!((regional_mesh.w_points[mapped_row].lat - target_lat).abs() < 1e-9);
        assert!(kept > 0);
        let _ = std::fs::remove_dir_all(&root);
    }
}
