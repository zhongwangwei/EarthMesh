//! Whole certified Voronoi cells, selected by region with an optional land mask.
//! Regional W rings have open boundaries; their partial M view is not a triangle mesh.
use super::certified_pipeline::CertifiedDomainPublication;
use crate::grid_quality_inputs::quality_input_from_gridfile_hex_native;
#[cfg(test)]
use crate::regional_gridfile_writers::lineage::same_cycle;
use crate::regional_gridfile_writers::verify_whole_cell_lineage;
use crate::{gridfile_w_row_layout, GridRegion};
use earthmesh_quality::topology::{Severity, TopologyIssueType};
use rayon::prelude::*;
use std::{fs, io, path::Path};

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

pub(super) struct RegionalHexSurfaceMask<'a> {
    pub landtype_file: &'a Path,
    pub gridnum_perdegree: usize,
    pub mesh_type: &'a str,
    pub isolated_ocean: bool,
}

pub(super) fn publish_regional_hex(
    source: &Path,
    output: &Path,
    surface_mask: Option<RegionalHexSurfaceMask<'_>>,
    region: &GridRegion,
    workdir: &Path,
) -> io::Result<CertifiedDomainPublication> {
    fs::create_dir_all(workdir)?;
    let regional = if surface_mask.is_some() {
        workdir.join("whole_regional_dual.nc4")
    } else {
        output.to_path_buf()
    };
    let selected = crate::regional_gridfile_writers::write_regional_gridfile(
        source, &regional, region, "hex",
    )?;
    let kept_cells = if let Some(mask) = &surface_mask {
        crate::regional_gridfile_writers::write_landtype_masked_gridfile_with_refine_levels(
            &regional,
            output,
            mask.landtype_file,
            mask.gridnum_perdegree,
            "hex",
            mask.mesh_type,
            None,
            None,
            mask.isolated_ocean,
            None,
        )?
    } else {
        selected
    };
    let grid = crate::read_gridfile_mesh_points(output)?;
    let input = quality_input_from_gridfile_hex_native(&grid)?;
    let prepared = region.prepared();
    let outside_region = (gridfile_w_row_layout(&grid).first_physical_row..grid.w_lon.len())
        .into_par_iter()
        .any(|row| !prepared.contains(grid.w_lon[row], grid.w_lat[row]));
    if outside_region {
        return Err(invalid(
            "CMRC published regional cell centre lies outside the region",
        ));
    }
    verify_whole_cell_lineage(source, output, &grid)?;
    let (mut topology, quality_topology, mut geometry) = audit_regional_dual(&input)?;
    if let Some(mask) = &surface_mask {
        topology["component_policy"] = if mask.mesh_type == "oceanmesh" {
            if mask.isolated_ocean {
                "retain_largest_ocean_component".into()
            } else {
                "preserve_all_ocean_components".into()
            }
        } else {
            "preserve_all_land_components".into()
        };
    }
    geometry["whole_cell_lineage_verified"] = true.into();
    let shape = match region {
        GridRegion::Bbox { .. } => "bbox",
        GridRegion::Circle { .. } => "circle",
        GridRegion::Close { .. } => "close_polygon",
        GridRegion::Any(_) => "region_union",
    };
    let mask_suffix = match &surface_mask {
        Some(mask) if mask.mesh_type == "oceanmesh" => "_and_IGBP_ocean",
        Some(_) => "_and_IGBP_land",
        None => "",
    };
    geometry["selection"] = format!("whole_cells_with_centres_inside_{shape}{mask_suffix}").into();
    geometry["boundary_clipping"] = false.into();
    Ok(CertifiedDomainPublication {
        report: crate::unstructured_mesh_write_report_from_file(output)?,
        kept_cells,
        boundary_edge_flips: 0,
        topology,
        quality_topology,
        geometry,
    })
}

type RegionalAudit = (
    serde_json::Value,
    (usize, Vec<serde_json::Value>),
    serde_json::Value,
);

fn audit_regional_dual(input: &earthmesh_quality::QualityMeshInput) -> io::Result<RegionalAudit> {
    let report = earthmesh_quality::compute(input, &Default::default());
    let mut issues = report.topology_issues;
    for issue in &mut issues {
        // Regional islands, including one-cell islands, are valid separate components.
        // Retain their diagnostics; never suppress winding or manifold failures.
        if matches!(
            issue.issue_type,
            TopologyIssueType::DisconnectedMesh | TopologyIssueType::OrphanCell
        ) {
            issue.severity = Severity::Warn;
        }
    }
    let hard = issues
        .iter()
        .filter(|issue| issue.severity == Severity::Fail)
        .map(|issue| format!("{}: {}", issue.issue_type.as_str(), issue.message))
        .collect::<Vec<_>>();
    if !hard.is_empty() {
        return Err(invalid(format!(
            "CMRC published regional dual topology failed: {}",
            hard.join("; ")
        )));
    }
    let topo = &report.topology;
    let has_invalid_cell_ring = input.cells.par_iter().any(|cell| {
        let m = cell.vertices.len();
        if m < 3 {
            return true;
        }
        if m <= 16 {
            let mut uniq = [usize::MAX; 16];
            for (i, &v) in cell.vertices.iter().enumerate() {
                if v >= input.vertices.len() || uniq[..i].contains(&v) {
                    return true;
                }
                uniq[i] = v;
            }
            false
        } else {
            let distinct = cell
                .vertices
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>();
            distinct.len() != m || distinct.iter().any(|&v| v >= input.vertices.len())
        }
    });
    let euler = topo.euler_characteristic;
    let expected = (!input.cells.is_empty()
        && topo.boundary_vertex_degree_violation_count == 0
        && !has_invalid_cell_ring
        && topo.duplicate_edge_count == 0
        && topo.non_manifold_vertex_fan_count == 0)
        .then(|| {
            isize::try_from(topo.boundary_loop_count)
                .ok()
                .map(|loops| 2 * topo.connected_component_count as isize - loops)
        })
        .flatten();
    if expected != Some(euler) {
        return Err(invalid(
            "CMRC published regional dual has no valid regional Euler certificate",
        ));
    }
    let g = report.geometry;
    if g.cell_count == 0
        || g.zero_area_cell_count != 0
        || g.negative_area_cell_count != 0
        || g.non_finite_cell_count != 0
        || g.self_intersection_count != 0
        || g.invalid_polygon_count != 0
        || !g.min_angle_deg.is_finite()
        || !g.max_angle_deg.is_finite()
    {
        return Err(invalid(
            "CMRC published regional dual geometry failed native-ring validation",
        ));
    }
    Ok((
        serde_json::json!({
            "cell_view": "hex", "boundary_loops": topo.boundary_loop_count,
            "boundary_vertex_degree_violations": topo.boundary_vertex_degree_violation_count,
            "euler": euler, "expected_euler": expected, "violations": [],
            "component_policy": "preserve_all_regional_components",
        }),
        (topo.connected_component_count, issues.iter().map(|issue| serde_json::json!({
            "type": issue.issue_type.as_str(), "severity": issue.severity.as_str(), "message": issue.message,
        })).collect()),
        serde_json::json!({
            "cell_view": "hex", "cells": g.cell_count, "ring_order": "native_outward",
            "minimum_angle_deg": g.min_angle_deg, "maximum_angle_deg": g.max_angle_deg,
            "angle_contract_scope": "pre_export_primal_triangles_not_dual_angles",
            "geometry_pass": true, "zero_area_cell_count": g.zero_area_cell_count,
            "negative_area_cell_count": g.negative_area_cell_count,
            "non_finite_cell_count": g.non_finite_cell_count,
            "self_intersection_count": g.self_intersection_count,
            "invalid_polygon_count": g.invalid_polygon_count,
            "cell_edge_length_cv_max": g.cell_edge_length_cv.max,
            "aspect_ratio_max": g.aspect_ratio.max,
        }),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn whole_cell_cycle_allows_only_start_and_direction_changes() {
        assert!(same_cycle(&[1, 2, 3, 4, 5], &[3, 4, 5, 1, 2]));
        assert!(same_cycle(&[1, 2, 3, 4, 5], &[3, 2, 1, 5, 4]));
        assert!(!same_cycle(&[1, 2, 3, 4, 5], &[1, 3, 2, 4, 5]));
        assert!(!same_cycle(&[1, 2, 3, 4, 5], &[1, 2, 3, 4]));
        assert!(!same_cycle(&[], &[]));
    }
    #[test]
    fn regional_audit_preserves_islands_but_rejects_winding_and_vertex_contacts() {
        use earthmesh_geometry::Point;
        use earthmesh_quality::{QualityCell, QualityMeshInput};
        let mut input = QualityMeshInput {
            vertices: Vec::new(),
            cells: Vec::new(),
        };
        for lon in [-20.0, 0.0, 20.0] {
            let start = input.vertices.len();
            input.vertices.extend((0..5).map(|i| {
                let angle = i as f64 * std::f64::consts::TAU / 5.0;
                Point::new(lon + angle.cos(), 20.0 + angle.sin())
            }));
            input.cells.push(QualityCell {
                vertices: (start..start + 5).collect(),
                refine_level: Some(0),
                neighbors: Vec::new(),
                center: None,
            });
        }
        let (topology, (components, issues), _) = audit_regional_dual(&input).unwrap();
        assert_eq!(components, 3);
        assert_eq!(topology["boundary_loops"], 3);
        assert_eq!(topology["euler"], 3);
        assert_eq!(topology["expected_euler"], 3);
        assert!(issues.iter().any(|issue| issue["type"] == "orphan_cell"));
        assert!(issues.iter().all(|issue| issue["severity"] == "warn"));
        input.cells[0].vertices.reverse();
        assert!(audit_regional_dual(&input)
            .unwrap_err()
            .to_string()
            .contains("geometry"));
        input.cells[0].vertices.reverse();
        input.cells[1].vertices[0] = input.cells[0].vertices[0];
        assert!(audit_regional_dual(&input)
            .unwrap_err()
            .to_string()
            .contains("topology"));
    }
    #[test]
    fn lineage_audit_rejects_changed_coordinates_levels_and_ring_order() {
        let path =
            std::env::temp_dir().join(format!("earthmesh_land_lineage_{}.nc4", std::process::id()));
        let mut points = vec![crate::LonLatPoint { lon: 0.0, lat: 0.0 }; 2];
        points.extend((0..5).map(|i| {
            let angle = i as f64 * std::f64::consts::TAU / 5.0;
            crate::LonLatPoint {
                lon: 20.0 + angle.cos(),
                lat: 20.0 + angle.sin(),
            }
        }));
        let mesh = crate::UnstructuredMesh {
            m_points: points,
            w_points: vec![
                crate::LonLatPoint { lon: 0.0, lat: 0.0 },
                crate::LonLatPoint { lon: 0.0, lat: 0.0 },
                crate::LonLatPoint {
                    lon: 20.0,
                    lat: 20.0,
                },
            ],
            m_to_w: vec![[0; 3], [1; 3], [2; 3], [2; 3], [2; 3], [2; 3], [2; 3]],
            w_to_m: vec![vec![0; 7], vec![1; 7], vec![2, 3, 4, 5, 6, 1, 1]],
            n_w_to_m: vec![0, 0, 5],
        };
        crate::write_unstructured_mesh_netcdf_with_metadata(
            &path,
            &mesh,
            crate::GridfileMetadataSlices {
                m_lineage: Some(&[0, 0, 2, 3, 4, 5, 6]),
                w_lineage: Some(&[0, 0, 2]),
                m_refine_level: Some(&[0, 0, 1, 1, 1, 1, 1]),
                w_refine_level: Some(&[0, 0, 1]),
                ..Default::default()
            },
        )
        .unwrap();
        let mut grid = crate::read_gridfile_mesh_points(&path).unwrap();
        quality_input_from_gridfile_hex_native(&grid).unwrap();
        verify_whole_cell_lineage(&path, &path, &grid).unwrap();
        grid.m_lon[2] += 1.0;
        assert!(verify_whole_cell_lineage(&path, &path, &grid).is_err());
        grid = crate::read_gridfile_mesh_points(&path).unwrap();
        grid.w_refine_level[2] = 0;
        assert!(verify_whole_cell_lineage(&path, &path, &grid).is_err());
        grid = crate::read_gridfile_mesh_points(&path).unwrap();
        let start = 2 * grid.w_to_m_width;
        grid.w_to_m.swap(start + 1, start + 2);
        assert!(verify_whole_cell_lineage(&path, &path, &grid)
            .unwrap_err()
            .to_string()
            .contains("cyclic boundary"));
        fs::remove_file(path).unwrap();
    }
}
