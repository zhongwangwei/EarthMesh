use crate::build_area_judge_close_area_source_cells_one_based;
use crate::build_global_source_axes_one_based;
use crate::plan_mask_postproc_domain_io;
use crate::run_getcontain_refine_file_one_based;
use crate::run_mask_postproc_ocean_domain;
use crate::write_area_judge_grid_netcdf;
use crate::write_close_mask_netcdf;
use crate::write_unstructured_mesh_netcdf_with_metadata;
use crate::AreaJudgeGridPayload;
use crate::CloseMask;
use crate::GetContainMeshKind;
use crate::GetContainRefineFileRunConfig;
use crate::GridRegion;
use crate::LonLatPoint;
use crate::MaskPostprocDomainIoPlan;
use crate::MaskPostprocOceanRunOptions;
use earthmesh_mesh::{area_judge_minmax_range_make_one_based, AreaJudgeSourceBounds};
use std::fs;
use std::io;
use std::path::Path;

use super::levels::{final_method_c_metadata_for_mask_postproc, refine_levels_from_gridfile};

/// Carve a CLEAN regional ocean (FVCOM) mesh from a global gridfile + a close
/// polygon + a landtype NetCDF - in pure Rust, WITHOUT the refine pipeline and
/// WITHOUT reading any criterion data (LAI/slope/...). It reuses the engine's
/// Area_judge -> Get_Contain -> ocean `mask_postproc` chain (the same clean tri
/// boundary peeling the production path uses), so the result has a proper 0/2
/// boundary that the FVCOM writer accepts. Reads only: the gridfile, the close
/// polygon, and the landtype file. Writes intermediates under `work_dir`.
pub fn write_clean_regional_ocean_fvcom(
    global_gridfile: &Path,
    close_points: &[LonLatPoint],
    landtype_file: &Path,
    nxp: usize,
    gridnum_perdegree: usize,
    mask_sea_ratio: f64,
    work_dir: &Path,
    output_2dm: &Path,
) -> io::Result<usize> {
    let plan = write_clean_regional_ocean_gridfile(
        global_gridfile,
        close_points,
        landtype_file,
        nxp,
        gridnum_perdegree,
        mask_sea_ratio,
        work_dir,
    )?;

    let report = super::fvcom::write_fvcom_from_final_gridfile(&plan.result_gridfile, output_2dm)?;
    Ok(report.triangles)
}

pub fn write_clean_regional_ocean_gridfile(
    global_gridfile: &Path,
    close_points: &[LonLatPoint],
    landtype_file: &Path,
    nxp: usize,
    gridnum_perdegree: usize,
    mask_sea_ratio: f64,
    work_dir: &Path,
) -> io::Result<MaskPostprocDomainIoPlan> {
    write_clean_regional_ocean_gridfile_for_region(
        global_gridfile,
        &GridRegion::Close {
            points: close_points.to_vec(),
        },
        landtype_file,
        nxp,
        gridnum_perdegree,
        mask_sea_ratio,
        work_dir,
    )
}

/// Carve a clean regional ocean (FVCOM-ready) TRI gridfile for any
/// [`GridRegion`] shape (`Close`, `Bbox`, `Circle`, or `Any`), embedding the
/// classified open-boundary node order (`obc_order`) in the output gridfile.
pub fn write_clean_regional_ocean_gridfile_for_region(
    global_gridfile: &Path,
    region: &GridRegion,
    landtype_file: &Path,
    nxp: usize,
    gridnum_perdegree: usize,
    mask_sea_ratio: f64,
    work_dir: &Path,
) -> io::Result<MaskPostprocDomainIoPlan> {
    write_clean_regional_ocean_gridfile_for_region_with_snap_options(
        global_gridfile,
        region,
        landtype_file,
        nxp,
        gridnum_perdegree,
        mask_sea_ratio,
        work_dir,
        Some(super::boundary_snap::BoundarySnapOptions::default()),
    )
}

/// Same as [`write_clean_regional_ocean_gridfile_for_region`] with explicit
/// optional boundary-snapping options. `None` disables snapping by default
/// (preserving exact parent coordinates for CMRC lineage audits) unless
/// `EARTHMESH_BOUNDARY_SNAP=1` is set; `EARTHMESH_BOUNDARY_SNAP=0` always
/// disables snapping.
#[allow(clippy::too_many_arguments)]
pub fn write_clean_regional_ocean_gridfile_for_region_with_snap_options(
    global_gridfile: &Path,
    region: &GridRegion,
    landtype_file: &Path,
    nxp: usize,
    gridnum_perdegree: usize,
    mask_sea_ratio: f64,
    work_dir: &Path,
    snap_options: Option<super::boundary_snap::BoundarySnapOptions>,
) -> io::Result<MaskPostprocDomainIoPlan> {
    carve_regional_ocean_with_snap_report(
        global_gridfile,
        region,
        landtype_file,
        nxp,
        gridnum_perdegree,
        mask_sea_ratio,
        work_dir,
        snap_options,
    )
    .map(|(plan, _)| plan)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn carve_regional_ocean_with_snap_report(
    global_gridfile: &Path,
    region: &GridRegion,
    landtype_file: &Path,
    nxp: usize,
    gridnum_perdegree: usize,
    mask_sea_ratio: f64,
    work_dir: &Path,
    snap_options: Option<super::boundary_snap::BoundarySnapOptions>,
) -> io::Result<(MaskPostprocDomainIoPlan, super::BoundarySnapOutcome)> {
    let nlons_source = gridnum_perdegree.checked_mul(360).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "gridnum_perdegree * 360 overflows usize",
        )
    })?;
    let nlats_source = gridnum_perdegree.checked_mul(180).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "gridnum_perdegree * 180 overflows usize",
        )
    })?;
    let axes = build_global_source_axes_one_based(gridnum_perdegree, nlons_source, nlats_source)?;
    let (bounds, is_in_area_select) = build_clean_ocean_domain_mask(
        region,
        &axes,
        gridnum_perdegree,
        nlons_source,
        nlats_source,
        work_dir,
    )?;
    let nlons_select = bounds.maxlon_source - bounds.minlon_source + 1;
    let nlats_select = bounds.minlat_source - bounds.maxlat_source + 1;
    let landtype = crate::mkgrd_data_preprocess_source::read_landtype_bbox_window_one_based(
        landtype_file,
        gridnum_perdegree,
        bounds,
    )?;
    let mut seaorland = vec![vec![false; nlats_select + 1]; nlons_select + 1];
    for lon_offset in 0..nlons_select {
        for lat_offset in 0..nlats_select {
            if is_in_area_select[lon_offset][lat_offset] == 0 {
                continue;
            }
            let value = landtype.values[lon_offset * nlats_select + lat_offset];
            if value != 0 {
                seaorland[lon_offset + 1][lat_offset + 1] = true;
            }
        }
    }

    let longitude = axes.lon_i[bounds.minlon_source..=bounds.maxlon_source].to_vec();
    let latitude = axes.lat_i[bounds.maxlat_source..=bounds.minlat_source].to_vec();
    let lon_i = std::iter::once(f64::NAN)
        .chain(longitude.iter().copied())
        .collect::<Vec<_>>();
    let lat_i = std::iter::once(f64::NAN)
        .chain(latitude.iter().copied())
        .collect::<Vec<_>>();
    let lon_vertex = std::iter::once(f64::NAN)
        .chain(
            axes.lon_vertex
                [bounds.minlon_source..=(bounds.maxlon_source + 1).min(axes.lon_vertex.len() - 1)]
                .iter()
                .copied(),
        )
        .collect::<Vec<_>>();
    let lat_vertex = std::iter::once(f64::NAN)
        .chain(
            axes.lat_vertex
                [bounds.maxlat_source..=(bounds.minlat_source + 1).min(axes.lat_vertex.len() - 1)]
                .iter()
                .copied(),
        )
        .collect::<Vec<_>>();
    let local_bounds = earthmesh_mesh::AreaJudgeSourceBounds {
        minlon_source: 1,
        maxlon_source: nlons_select,
        maxlat_source: 1,
        minlat_source: nlats_select,
    };
    let payload = AreaJudgeGridPayload {
        bounds: local_bounds,
        longitude,
        latitude,
        is_in_area_select,
        seaorland_select: None,
    };

    let plan = plan_mask_postproc_domain_io(work_dir, nxp, "tri", "oceanmesh", false)?;
    crate::ensure_parent_dir(&plan.source_gridfile)?;
    fs::copy(global_gridfile, &plan.source_gridfile)?;

    let area_grid_file = work_dir.join("tmpfile").join("area_judge_domain.nc4");
    write_area_judge_grid_netcdf(&area_grid_file, &payload)?;
    run_getcontain_refine_file_one_based(GetContainRefineFileRunConfig {
        gridfile: &plan.source_gridfile,
        area_grid_file: &area_grid_file,
        output: &plan.contain_domain,
        mesh_kind: GetContainMeshKind::Ocean,
        seaorland: &seaorland,
        lon_vertex: &lon_vertex,
        lat_vertex: &lat_vertex,
        lon_i: &lon_i,
        lat_i: &lat_i,
        num_vertex: 0,
    })?;
    rebase_clean_ocean_contain_indices(&plan.contain_domain, bounds)?;

    let report = run_mask_postproc_ocean_domain(
        &plan,
        MaskPostprocOceanRunOptions {
            mask_sea_ratio,
            num_vertex: 0,
        },
    )?;
    let source_levels = refine_levels_from_gridfile(&plan.source_gridfile)?;
    let mut final_metadata = final_method_c_metadata_for_mask_postproc(
        "tri",
        &report.finalization,
        &report.renewal.is_in_domain_ustr,
        report.renewal.is_in_domain_ustr.len(),
        &source_levels,
    )?;
    let mut final_mesh = report.finalization.mesh;
    let effective_snap = match std::env::var("EARTHMESH_BOUNDARY_SNAP").ok().as_deref() {
        Some("0") => None,
        Some("1") => Some(snap_options.unwrap_or_default()),
        _ => snap_options,
    };
    let snap = if let Some(opts) = effective_snap {
        let snap = super::boundary_snap::snap_with_parent_sites(&mut final_mesh, region, opts);
        let snap_report = &snap.report;
        if !snap_report.flipped_m_pairs.is_empty() {
            // Preserve per-triangle refinement levels on every face; mark only
            // the two triangles of each flipped diagonal pair as non-parent
            // (`m_lineage = 0`) and harmonize their refinement level to max.
            for &(m_tb, m_tnb) in &snap_report.flipped_m_pairs {
                if let Some(levels) = final_metadata.m.as_mut() {
                    if m_tb < levels.len() && m_tnb < levels.len() {
                        let lvl = levels[m_tb].max(levels[m_tnb]);
                        levels[m_tb] = lvl;
                        levels[m_tnb] = lvl;
                    }
                }
                if let Some(levels_orig) = final_metadata.m_orig.as_mut() {
                    if m_tb < levels_orig.len() && m_tnb < levels_orig.len() {
                        let lvl = levels_orig[m_tb].max(levels_orig[m_tnb]);
                        levels_orig[m_tb] = lvl;
                        levels_orig[m_tnb] = lvl;
                    }
                }
                if let Some(lineage) = final_metadata.m_lineage.as_mut() {
                    if m_tb < lineage.len() {
                        lineage[m_tb] = 0;
                    }
                    if m_tnb < lineage.len() {
                        lineage[m_tnb] = 0;
                    }
                }
            }
        }
        if snap.geometry_changed() {
            eprintln!(
                "earthmesh_cli: boundary_snap boundary={} snapped={} corners={} flipped={} rejected={} smoothed_interior={}",
                snap_report.boundary_nodes,
                snap_report.snapped_nodes,
                snap_report.snapped_corners,
                snap_report.flipped_edges,
                snap_report.rejected_nodes,
                snap_report.smoothed_interior_nodes
            );
        }
        snap
    } else {
        super::BoundarySnapOutcome::default()
    };
    if snap.geometry_changed()
        || final_metadata.m.is_some()
        || final_metadata.w.is_some()
        || final_metadata.mpas.is_some()
        || final_metadata.hfield.is_some()
    {
        write_unstructured_mesh_netcdf_with_metadata(
            &plan.result_gridfile,
            &final_mesh,
            final_metadata.slices(),
        )?;
    }

    // Metadata rewrite recreates the NetCDF file. Keep the exact boundary order
    // with the final mesh so a later copy/temporary-directory cleanup is safe.
    let orders = report.boundary_orders.as_ref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "clean ocean TRI has no classified OBC context",
        )
    })?;
    crate::obc_boundary_io::write_gridfile_obc_order(&plan.result_gridfile, &orders.obc_order)?;
    let snap_report = &snap.report;
    if !snap_report.snapped_wall_w_rows.is_empty() {
        crate::obc_boundary_io::write_gridfile_boundary_wall_snapped(&plan.result_gridfile, true)?;
        crate::obc_boundary_io::write_gridfile_boundary_wall_snapped_w_rows(
            &plan.result_gridfile,
            &snap_report.snapped_wall_w_rows,
        )?;
    }
    if snap_report.flipped_edges > 0 {
        crate::obc_boundary_io::write_gridfile_boundary_wall_flipped_edges(
            &plan.result_gridfile,
            snap_report.flipped_edges,
        )?;
    }
    Ok((plan, snap))
}

fn build_clean_ocean_domain_mask(
    region: &GridRegion,
    axes: &crate::global_source_axes::GlobalSourceAxes,
    gridnum_perdegree: usize,
    nlons_source: usize,
    nlats_source: usize,
    work_dir: &Path,
) -> io::Result<(AreaJudgeSourceBounds, Vec<Vec<i32>>)> {
    if let GridRegion::Close { points } = region {
        let close_path = work_dir.join("tmpfile").join("mask_domain_close_0_001.nc4");
        crate::ensure_parent_dir(&close_path)?;
        write_close_mask_netcdf(
            &close_path,
            &CloseMask {
                refine_degree: 0,
                points: points.to_vec(),
            },
        )?;
        let domain = build_area_judge_close_area_source_cells_one_based(
            &close_path,
            &axes.lon_vertex,
            &axes.lat_vertex,
            gridnum_perdegree,
            nlons_source,
            nlats_source,
        )?;
        let bounds = domain.bounds;
        let nlons_select = bounds.maxlon_source - bounds.minlon_source + 1;
        let nlats_select = bounds.minlat_source - bounds.maxlat_source + 1;
        let mut is_in_area_select = vec![vec![0_i32; nlats_select]; nlons_select];
        for (lon_index, lat_index) in domain.cells {
            if lon_index >= bounds.minlon_source
                && lon_index <= bounds.maxlon_source
                && lat_index >= bounds.maxlat_source
                && lat_index <= bounds.minlat_source
            {
                is_in_area_select[lon_index - bounds.minlon_source]
                    [lat_index - bounds.maxlat_source] = 1;
            }
        }
        return Ok((bounds, is_in_area_select));
    }

    let geo_bounds = region.lonlat_bounds().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "clean ocean domain region has invalid geographic bounds",
        )
    })?;
    let south = geo_bounds.south.clamp(-90.0, 90.0);
    let north = geo_bounds.north.clamp(-90.0, 90.0);
    let (west, east) = if geo_bounds.width >= 360.0 - 1.0e-12
        || geo_bounds.west + geo_bounds.width > 180.0 + 1.0e-12
    {
        (-180.0, 180.0)
    } else {
        (
            geo_bounds.west.clamp(-180.0, 180.0),
            (geo_bounds.west + geo_bounds.width).clamp(-180.0, 180.0),
        )
    };
    let bounds = area_judge_minmax_range_make_one_based(
        west,
        east,
        north,
        south,
        &axes.lon_vertex,
        &axes.lat_vertex,
        gridnum_perdegree,
        nlons_source,
        nlats_source,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "clean ocean domain region covers no source grid bounds",
        )
    })?;

    let nlons_select = bounds.maxlon_source - bounds.minlon_source + 1;
    let nlats_select = bounds.minlat_source - bounds.maxlat_source + 1;
    let mut is_in_area_select = vec![vec![0_i32; nlats_select]; nlons_select];
    let prepared = region.prepared();
    let mut selected_cells = 0usize;
    for lon_offset in 0..nlons_select {
        let lon = axes.lon_i[bounds.minlon_source + lon_offset];
        for lat_offset in 0..nlats_select {
            let lat = axes.lat_i[bounds.maxlat_source + lat_offset];
            if prepared.contains(lon, lat) {
                is_in_area_select[lon_offset][lat_offset] = 1;
                selected_cells += 1;
            }
        }
    }
    if selected_cells == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "clean ocean domain region selects no source cells",
        ));
    }
    Ok((bounds, is_in_area_select))
}

fn rebase_clean_ocean_contain_indices(
    contain_path: &Path,
    bounds: earthmesh_mesh::AreaJudgeSourceBounds,
) -> io::Result<()> {
    let lon_offset = i32::try_from(bounds.minlon_source - 1).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "clean-ocean longitude source offset exceeds i32",
        )
    })?;
    let lat_offset = i32::try_from(bounds.maxlat_source - 1).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "clean-ocean latitude source offset exceeds i32",
        )
    })?;
    if lon_offset == 0 && lat_offset == 0 {
        return Ok(());
    }
    let mut contain = crate::contain_io::read_contain_netcdf(contain_path)?;
    for row in &mut contain.ustr_ii {
        if row.len() != 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "clean-ocean containment source row width {} must be 2",
                    row.len()
                ),
            ));
        }
        row[0] = row[0].checked_add(lon_offset).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "clean-ocean longitude source index exceeds i32",
            )
        })?;
        row[1] = row[1].checked_add(lat_offset).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "clean-ocean latitude source index exceeds i32",
            )
        })?;
    }
    crate::contain_io::write_contain_netcdf(contain_path, &contain)?;
    Ok(())
}
