use crate::build_compact_mpas_mesh_from_open_parent_one_based_owned;
use crate::build_compact_mpas_mesh_from_unstructured_one_based_owned;
use crate::build_mpas_mesh_from_unstructured_one_based;
use crate::mpas_full_writer::{
    begin_compact_mpas_netcdf_file, finish_compact_mpas_netcdf_file_owned,
    finish_compact_mpas_weight_inputs_owned, stream_compact_edge_weights_to_netcdf,
    write_compact_mpas_non_weight_fields_and_drop, MPAS_OCEAN_SPHERE_RADIUS_METERS,
};
use crate::mpas_graph_info_writer::write_compact_mpas_graph_info;
use crate::read_unstructured_mesh_netcdf;
use crate::subset_mpas_mesh;
use crate::write_icon_grid_netcdf;
use crate::write_mpas_graph_info;
use crate::write_mpas_mesh_netcdf_with_format;
use crate::write_mpas_ocean_mesh_netcdf_with_format;
use crate::GridRegion;
use crate::MpasFullMeshPipelineReport;
use crate::{
    build_mpas_simple_mesh_from_unstructured_one_based, write_mpas_simple_mesh_netcdf_with_format,
};
use earthmesh_project::MpasNetcdfFormat;
use rayon::prelude::*;
use std::io;
use std::path::Path;
use std::time::Instant;

/// Write an ICON triangular C-grid from the same validated dual connectivity
/// used by the MPAS adapters.
pub fn write_standard_icon_from_gridfile(
    gridfile: impl AsRef<Path>,
    output: impl AsRef<Path>,
    nxp: usize,
) -> io::Result<crate::IconGridWriteReport> {
    let mesh = read_unstructured_mesh_netcdf(gridfile)?;
    let base_width = if nxp > 0 { 7680.0 / nxp as f64 } else { 1.0 };
    let cellwidth = vec![base_width; mesh.w_points.len()];
    let mpas = build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, nxp, 1)?;
    write_icon_grid_netcdf(output, &mpas)
}

pub fn write_standard_mpas_simple_from_gridfile(
    gridfile: impl AsRef<Path>,
    output: impl AsRef<Path>,
    nxp: usize,
) -> io::Result<crate::MpasSimpleMeshWriteReport> {
    write_standard_mpas_simple_from_gridfile_with_format(
        gridfile,
        output,
        nxp,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_standard_mpas_simple_from_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    output: impl AsRef<Path>,
    nxp: usize,
    container: MpasNetcdfFormat,
) -> io::Result<crate::MpasSimpleMeshWriteReport> {
    let mesh = read_unstructured_mesh_netcdf(gridfile)?;
    let base_width = if nxp > 0 { 7680.0 / nxp as f64 } else { 1.0 };
    let cellwidth = vec![base_width; mesh.w_points.len()];
    let simple = build_mpas_simple_mesh_from_unstructured_one_based(&mesh, &cellwidth)?;
    write_mpas_simple_mesh_netcdf_with_format(output, &simple, container)
}

/// Build a standard MPAS mesh NetCDF (+ `graph.info`) straight from a base
/// `gridfile`, without the spring/refine pipeline or a cellwidth file. A uniform
/// cellwidth is synthesized: for an unrefined mesh every cell has the same width,
/// so `meshDensity == 1`, which is exactly correct. Reuses the same validated
/// builder/writer as the full pipeline, so the output is the standard MPAS schema.
pub fn write_standard_mpas_from_gridfile(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    nxp: usize,
) -> io::Result<MpasFullMeshPipelineReport> {
    write_standard_mpas_from_gridfile_with_format(
        gridfile,
        mesh_output,
        graph_output,
        nxp,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_standard_mpas_from_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    nxp: usize,
    container: MpasNetcdfFormat,
) -> io::Result<MpasFullMeshPipelineReport> {
    let mesh = read_unstructured_mesh_netcdf(gridfile)?;
    let base_width = if nxp > 0 { 7680.0 / nxp as f64 } else { 1.0 };
    let cellwidth = vec![base_width; mesh.w_points.len()];
    let mpas = build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, nxp, 1)?;
    let mesh_report = write_mpas_mesh_netcdf_with_format(mesh_output, &mpas, container)?;
    let graph_info = write_mpas_graph_info(
        graph_output,
        10,
        &mpas.cells_on_cell,
        &mpas.cells_on_edge,
        &mpas.n_edges_on_cell,
    )?;
    Ok(MpasFullMeshPipelineReport {
        mesh: mesh_report,
        graph_info,
    })
}

/// Write the full MPAS-Ocean schema using physical metre/m² metrics and the
/// canonical MPAS-Ocean sphere radius.
pub fn write_standard_mpas_ocean_from_gridfile(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    nxp: usize,
) -> io::Result<MpasFullMeshPipelineReport> {
    write_standard_mpas_ocean_from_gridfile_with_format(
        gridfile,
        mesh_output,
        graph_output,
        nxp,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_standard_mpas_ocean_from_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    nxp: usize,
    container: MpasNetcdfFormat,
) -> io::Result<MpasFullMeshPipelineReport> {
    let mesh = read_unstructured_mesh_netcdf(gridfile)?;
    let base_width = if nxp > 0 { 7680.0 / nxp as f64 } else { 1.0 };
    let cellwidth = vec![base_width; mesh.w_points.len()];
    let mpas = build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, nxp, 1)?;
    let mesh_report = write_mpas_ocean_mesh_netcdf_with_format(mesh_output, &mpas, container)?;
    let graph_info = write_mpas_graph_info(
        graph_output,
        10,
        &mpas.cells_on_cell,
        &mpas.cells_on_edge,
        &mpas.n_edges_on_cell,
    )?;
    Ok(MpasFullMeshPipelineReport {
        mesh: mesh_report,
        graph_info,
    })
}

/// Write a regional (limited-area) MPAS mesh + graph.info from a global hex
/// gridfile, keeping only the cells whose centre falls inside `region`.
///
/// Builds the full global MPAS mesh (the validated path), then [`subset_mpas_mesh`]
/// re-indexes it to the region: every kept cell is geometrically complete and its
/// geometry is preserved exactly, while connectivity to dropped cells collapses to
/// the MPAS `0` no-neighbour marker (boundary cells/edges). Returns the report and
/// the number of cells kept.
pub fn write_regional_mpas_from_gridfile(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    region: &GridRegion,
    nxp: usize,
) -> io::Result<(MpasFullMeshPipelineReport, usize)> {
    write_regional_mpas_from_gridfile_with_format(
        gridfile,
        mesh_output,
        graph_output,
        region,
        nxp,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_regional_mpas_from_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    mesh_output: impl AsRef<Path>,
    graph_output: impl AsRef<Path>,
    region: &GridRegion,
    nxp: usize,
    container: MpasNetcdfFormat,
) -> io::Result<(MpasFullMeshPipelineReport, usize)> {
    let mesh = read_unstructured_mesh_netcdf(gridfile)?;
    let base_width = if nxp > 0 { 7680.0 / nxp as f64 } else { 1.0 };
    let cellwidth = vec![base_width; mesh.w_points.len()];
    let global = build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, nxp, 1)?;

    let n_cells = global.lat_cell.len();
    let mut keep_cell = vec![false; n_cells];
    let mut kept = 0usize;
    let region = region.prepared();
    for c in 1..n_cells {
        let lon_deg = global.lon_cell[c].to_degrees();
        let lat_deg = global.lat_cell[c].to_degrees();
        if region.contains(lon_deg, lat_deg) {
            keep_cell[c] = true;
            kept += 1;
        }
    }
    if kept == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "region contains no cells",
        ));
    }

    let regional = subset_mpas_mesh(&global, &keep_cell)?;
    let mesh_report = write_mpas_mesh_netcdf_with_format(mesh_output, &regional, container)?;
    let graph_info = write_mpas_graph_info(
        graph_output,
        10,
        &regional.cells_on_cell,
        &regional.cells_on_edge,
        &regional.n_edges_on_cell,
    )?;
    Ok((
        MpasFullMeshPipelineReport {
            mesh: mesh_report,
            graph_info,
        },
        kept,
    ))
}

/// Deliver an admitted closed global grid using its producer-owned nominal W
/// widths. Open/masked meshes need parent metrics before they can use this path.
/// Returns the final mesh and optional graph paths; MPAS-Simple has no graph.
pub fn write_mpas_from_final_gridfile(
    gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_final_gridfile_with_format(
        gridfile,
        output_dir,
        format,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_mpas_from_final_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    container: MpasNetcdfFormat,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_final_mpas(
        gridfile.as_ref(),
        None,
        output_dir.as_ref(),
        format,
        container,
        None,
        None,
        false,
        false,
    )
}

/// Deliver an admitted global grid while reusing already-read/admitted
/// `GridfileMeshPoints` so final delivery skips redundant NetCDF reads and
/// duplicate closed-sphere topology validation.
pub fn write_mpas_from_admitted_gridfile(
    gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    points: crate::GridfileMeshPoints,
    topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_admitted_gridfile_with_format(
        gridfile,
        output_dir,
        format,
        MpasNetcdfFormat::Netcdf4,
        points,
        topology_verified,
    )
}

pub fn write_mpas_from_admitted_gridfile_with_format(
    gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    container: MpasNetcdfFormat,
    points: crate::GridfileMeshPoints,
    topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_final_mpas(
        gridfile.as_ref(),
        None,
        output_dir.as_ref(),
        format,
        container,
        Some(points),
        None,
        topology_verified,
        false,
    )
}

/// Deliver an exact whole-cell selection using an explicit parent: a closed
/// global one, or a regional run's built region, open at its far edge and
/// carrying the sites there (guide 11.116). Parent geometry/metrics and
/// density reference survive; boundary connectivity is reindexed by the
/// existing MPAS subset adapter, not reconstructed.
pub fn write_mpas_from_final_gridfile_with_parent(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_final_gridfile_with_parent_and_format(
        gridfile,
        parent_gridfile,
        output_dir,
        format,
        MpasNetcdfFormat::Netcdf4,
    )
}

pub fn write_mpas_from_final_gridfile_with_parent_and_format(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    container: MpasNetcdfFormat,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_final_mpas(
        gridfile.as_ref(),
        Some(parent_gridfile.as_ref()),
        output_dir.as_ref(),
        format,
        container,
        None,
        None,
        false,
        false,
    )
}

/// Deliver an exact whole-cell selection with an explicit parent while reusing
/// already-read `GridfileMeshPoints` for the selected gridfile.
pub fn write_mpas_from_admitted_gridfile_with_parent(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    selected_points: crate::GridfileMeshPoints,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_admitted_gridfile_with_parent_verified(
        gridfile,
        parent_gridfile,
        output_dir,
        format,
        selected_points,
        false,
    )
}

/// Same as [`write_mpas_from_admitted_gridfile_with_parent`], skipping the
/// duplicate selected-mesh topology audit when final admission already proved
/// open manifold topology and Euler consistency.
pub fn write_mpas_from_admitted_gridfile_with_parent_verified(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    selected_points: crate::GridfileMeshPoints,
    selected_topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_admitted_gridfile_with_verified_parent(
        gridfile,
        parent_gridfile,
        output_dir,
        format,
        selected_points,
        false,
        selected_topology_verified,
    )
}

/// Same as [`write_mpas_from_admitted_gridfile_with_parent_verified`], also
/// skipping the redundant closed-parent `audit_topology_summary` when the
/// closed parent was already certified in the same run.
pub fn write_mpas_from_admitted_gridfile_with_verified_parent(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    selected_points: crate::GridfileMeshPoints,
    source_topology_verified: bool,
    selected_topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_mpas_from_admitted_gridfile_with_verified_parent_and_format(
        gridfile,
        parent_gridfile,
        output_dir,
        format,
        MpasNetcdfFormat::Netcdf4,
        selected_points,
        source_topology_verified,
        selected_topology_verified,
    )
}

pub fn write_mpas_from_admitted_gridfile_with_verified_parent_and_format(
    gridfile: impl AsRef<Path>,
    parent_gridfile: impl AsRef<Path>,
    output_dir: impl AsRef<Path>,
    format: earthmesh_project::ModelFormat,
    container: MpasNetcdfFormat,
    selected_points: crate::GridfileMeshPoints,
    source_topology_verified: bool,
    selected_topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    write_final_mpas(
        gridfile.as_ref(),
        Some(parent_gridfile.as_ref()),
        output_dir.as_ref(),
        format,
        container,
        None,
        Some(selected_points),
        source_topology_verified,
        selected_topology_verified,
    )
}

fn write_final_mpas(
    gridfile: &Path,
    parent: Option<&Path>,
    output_dir: &Path,
    format: earthmesh_project::ModelFormat,
    container: MpasNetcdfFormat,
    preloaded_source: Option<crate::GridfileMeshPoints>,
    preloaded_selected: Option<crate::GridfileMeshPoints>,
    source_topology_verified: bool,
    selected_topology_verified: bool,
) -> io::Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    use crate::atomic_output::{publish_artifacts, validate_output_path};
    use earthmesh_project::ModelFormat;
    use std::{
        fs,
        time::{SystemTime, UNIX_EPOCH},
    };

    if !matches!(
        format,
        ModelFormat::Mpas | ModelFormat::MpasOcean | ModelFormat::MpasSimple
    ) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected an MPAS model format",
        ));
    }
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let log_phase = |phase: &str, started: &mut Instant| {
        if timing_enabled {
            eprintln!(
                "earthmesh_cli: cmrc_timing phase={phase} elapsed_ms={}{}",
                started.elapsed().as_millis(),
                crate::format_cmrc_memory_suffix()
            );
            *started = Instant::now();
        }
    };
    let mut phase_started = Instant::now();
    let source = parent.unwrap_or(gridfile);
    let context = required_mpas_context(source)?;
    let open_sites = match parent {
        Some(parent) => crate::open_boundary_sites::read_open_boundary_sites(parent)?,
        None => None,
    };
    let (selection, points) = {
        let points = match preloaded_source {
            Some(points) => {
                if !source_topology_verified {
                    validate_final_mpas_topology(&points, open_sites.is_none())?;
                }
                points
            }
            None => {
                let points = crate::read_gridfile_mesh_points(source)?;
                if source_topology_verified && open_sites.is_none() {
                    crate::gridfile_quality_input::validate_gridfile_hex_native_rings(&points)?;
                    let source_first = crate::gridfile_w_row_layout(&points).first_physical_row;
                    if points.n_w[source_first..]
                        .par_iter()
                        .any(|&n| !(5..=7).contains(&n))
                    {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "MPAS final cells require 5..=7 corners",
                        ));
                    }
                } else {
                    validate_final_mpas_topology(&points, open_sites.is_none())?;
                }
                points
            }
        };
        let selection = if parent.is_some() {
            let selected_context = required_mpas_context(gridfile)?;
            let selected_points = match preloaded_selected {
                Some(selected_points) => selected_points,
                None => crate::read_gridfile_mesh_points(gridfile)?,
            };
            let selected_first = crate::gridfile_w_row_layout(&selected_points).first_physical_row;
            if selected_points.n_w.len() <= selected_first {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPAS selected gridfile contains no physical cells",
                ));
            }
            if selected_topology_verified {
                if selected_points.n_w[selected_first..]
                    .par_iter()
                    .any(|&n| !(5..=7).contains(&n))
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "MPAS final cells require 5..=7 corners",
                    ));
                }
            } else {
                validate_final_mpas_topology(&selected_points, false)?;
            }
            let rows = crate::gridfile_lineage::verify_whole_cell_lineage_with_parent(
                source,
                gridfile,
                &selected_points,
                &points,
            )?;
            let source_first = crate::gridfile_w_row_layout(&points).first_physical_row;
            if context.base_nxp != selected_context.base_nxp
                || context.step != selected_context.step
                || context.source != selected_context.source
                || context.density_reference_width_km != selected_context.density_reference_width_km
                || rows.iter().enumerate().any(|(i, &row)| {
                    selected_context.cellwidth_km[selected_first + i]
                        != context.cellwidth_km[source_first + row - 1]
                })
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "selected MPAS width context differs from explicit parent",
                ));
            }
            Some(rows)
        } else {
            None
        };
        (selection, points)
    };
    let mesh = if !points.w_to_m.is_empty() && !points.n_w.is_empty() && points.w_to_m_width > 0 {
        unstructured_mesh_from_gridfile_points(points)?
    } else {
        drop(points);
        read_unstructured_mesh_netcdf(source)?
    };
    crate::validate_published_cell_degrees(&mesh, "hex")?;
    log_phase("mpas_read_and_validate", &mut phase_started);
    let first =
        crate::unstructured_mesh_support::unstructured_w_row_layout(&mesh).first_physical_row;
    // An open parent's edge sites join as W rows without a ring, so every
    // cell's edges and vertices are whole; they never reach the selection.
    let (mesh, cellwidth_km, first_open_row) = match &open_sites {
        Some(sites) => {
            let (open, first_open) =
                crate::open_boundary_sites::mesh_with_open_sites(&mesh, sites)?;
            let mut widths = context.cellwidth_km.clone();
            widths.resize(open.w_points.len(), context.density_reference_width_km);
            (open, widths, Some(first_open))
        }
        None => (mesh, context.cellwidth_km.clone(), None),
    };
    // The builder's local-min normalization is not the producer-global reference.
    // Never infer nominal sizes from final geometry. Only the explicit HField
    // source below uses its generation-demand reference for nominalMinDc.
    let mut density = Vec::with_capacity(cellwidth_km.len().saturating_sub(first) + 1);
    density.push(1.0);
    density.par_extend(
        cellwidth_km[first..]
            .par_iter()
            .map(|width| (context.density_reference_width_km / width).powi(4)),
    );
    if density.par_iter().any(|d| !d.is_finite() || *d <= 0.0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "MPAS density must be finite and positive",
        ));
    }
    let mesh_output = output_dir.join(container.final_mesh_filename());
    let stale_mesh = output_dir.join(container.alternate_mesh_filename());
    let graph_output = output_dir.join("graph.info");
    // Publication also removes the alternate container, which may itself be an input.
    for path in [&mesh_output, &graph_output, &stale_mesh] {
        validate_output_path(gridfile, path)?;
        if let Some(parent) = parent {
            validate_output_path(parent, path)?;
        }
    }
    if mesh_output.exists() {
        validate_output_path(&mesh_output, &graph_output)?;
    }
    let stage = output_dir.join(format!(
        ".mpas-tmp-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir(&stage)?;
    let result = (|| {
        let staged_mesh = stage.join(container.final_mesh_filename());
        let staged_graph = stage.join("graph.info");
        if format == ModelFormat::MpasSimple && selection.is_none() {
            let mut simple =
                build_mpas_simple_mesh_from_unstructured_one_based(&mesh, &context.cellwidth_km)?;
            if simple.mesh_density.len() != density.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPAS physical W row count mismatch",
                ));
            }
            simple.mesh_density = density;
            crate::mpas_simple_writer::write_mpas_simple_mesh_netcdf_with_format_and_provenance(
                &staged_mesh,
                &simple,
                container,
                Some(&context),
            )?;
            publish_artifacts(
                &[(&staged_mesh, &mesh_output)],
                &[&graph_output, &stale_mesh],
            )?;
            Ok((mesh_output, None))
        } else {
            let mut full = if first_open_row.is_some() {
                build_compact_mpas_mesh_from_open_parent_one_based_owned(
                    mesh,
                    &cellwidth_km,
                    context.base_nxp,
                    context.step,
                )?
            } else {
                build_compact_mpas_mesh_from_unstructured_one_based_owned(
                    mesh,
                    &cellwidth_km,
                    context.base_nxp,
                    context.step,
                )?
            };
            if full.mesh_density.len() != density.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPAS physical W row count mismatch",
                ));
            }
            if context.source.is_nominal_demand() {
                full.nominal_min_dc = context.density_reference_width_km * 1000.0
                    / earthmesh_core::EARTH_RADIUS_METERS;
            }
            if !full.nominal_min_dc.is_finite() || full.nominal_min_dc <= 0.0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "MPAS nominalMinDc is not positive for the recorded width source",
                ));
            }
            full.mesh_density = density;
            drop(cellwidth_km);
            log_phase("mpas_build_full", &mut phase_started);

            let subset_maps = if let Some(rows) = &selection {
                if let Some(first_open) = first_open_row {
                    selected_cells_are_interior(
                        &full.n_edges_on_cell,
                        &full.cells_on_cell,
                        rows,
                        first_open - first + 1,
                    )?;
                }
                Some(crate::mpas_subset::compute_compact_subset_maps(
                    &full, rows,
                )?)
            } else {
                None
            };

            if format == ModelFormat::MpasSimple {
                if let Some(maps) = &subset_maps {
                    full =
                        crate::mpas_subset::subset_compact_mpas_mesh_with_maps_owned(full, maps)?;
                    drop(subset_maps);
                    if first_open_row.is_some() {
                        crate::validate_compact_mpas_mesh(&full)?;
                    }
                    log_phase("mpas_subset", &mut phase_started);
                }
                let cells_on_vertex = full
                    .cells_on_vertex
                    .into_par_iter()
                    .map(|row| row.to_vec())
                    .collect();
                let (x_cell, y_cell, z_cell) = crate::split_cartesian_components(&full.cells_xyz);
                let (x_vertex, y_vertex, z_vertex) =
                    crate::split_cartesian_components(&full.vertices_xyz);
                let simple = crate::MpasSimpleMesh {
                    x_cell,
                    y_cell,
                    z_cell,
                    x_vertex,
                    y_vertex,
                    z_vertex,
                    cells_on_vertex,
                    mesh_density: full.mesh_density,
                };
                crate::mpas_simple_writer::write_mpas_simple_mesh_netcdf_with_format_and_provenance(
                    &staged_mesh,
                    &simple,
                    container,
                    Some(&context),
                )?;
                publish_artifacts(
                    &[(&staged_mesh, &mesh_output)],
                    &[&graph_output, &stale_mesh],
                )?;
                return Ok((mesh_output, None));
            }

            let write_ocean_diagnostics = format == ModelFormat::MpasOcean;
            let sphere_radius = if write_ocean_diagnostics {
                MPAS_OCEAN_SPHERE_RADIUS_METERS
            } else {
                1.0
            };
            if let Some(maps) = subset_maps {
                let mut nc_file = begin_compact_mpas_netcdf_file(
                    &staged_mesh,
                    maps.kept_cells.len(),
                    maps.kept_vertices.len(),
                    maps.kept_edges.len(),
                    sphere_radius,
                    write_ocean_diagnostics,
                    Some(&context),
                    container,
                )?;
                stream_compact_edge_weights_to_netcdf(&mut nc_file, &full, Some(&maps))?;
                log_phase("mpas_stream_weights", &mut phase_started);

                full = crate::mpas_subset::subset_compact_mpas_mesh_with_maps_owned(full, &maps)?;
                drop(maps);
                if first_open_row.is_some() {
                    crate::validate_compact_mpas_mesh(&full)?;
                }
                log_phase("mpas_subset", &mut phase_started);
                write_compact_mpas_graph_info(
                    &staged_graph,
                    10,
                    &full.cells_on_cell,
                    &full.cells_on_edge,
                    &full.n_edges_on_cell,
                )?;
                log_phase("mpas_write_graph_info", &mut phase_started);
                finish_compact_mpas_netcdf_file_owned(
                    nc_file,
                    full,
                    sphere_radius,
                    write_ocean_diagnostics,
                    &staged_mesh,
                )?;
                log_phase("mpas_write_netcdf", &mut phase_started);
            } else {
                crate::validate_compact_mpas_mesh(&full)?;
                write_compact_mpas_graph_info(
                    &staged_graph,
                    10,
                    &full.cells_on_cell,
                    &full.cells_on_edge,
                    &full.n_edges_on_cell,
                )?;
                log_phase("mpas_write_graph_info", &mut phase_started);

                let n_cells = full.cells_xyz.len() - 1;
                let n_vertices = full.vertices_xyz.len() - 1;
                let n_edges = full.edges_xyz.len() - 1;
                let mut nc_file = begin_compact_mpas_netcdf_file(
                    &staged_mesh,
                    n_cells,
                    n_vertices,
                    n_edges,
                    sphere_radius,
                    write_ocean_diagnostics,
                    Some(&context),
                    container,
                )?;
                write_compact_mpas_non_weight_fields_and_drop(
                    &mut nc_file,
                    &mut full,
                    sphere_radius,
                    write_ocean_diagnostics,
                )?;
                log_phase("mpas_write_netcdf_early", &mut phase_started);
                stream_compact_edge_weights_to_netcdf(&mut nc_file, &full, None)?;
                log_phase("mpas_stream_weights", &mut phase_started);
                finish_compact_mpas_weight_inputs_owned(
                    nc_file,
                    full,
                    sphere_radius,
                    &staged_mesh,
                )?;
                log_phase("mpas_write_netcdf", &mut phase_started);
            }
            // Mesh is the readiness marker: publish it after graph, restore last.
            publish_artifacts(
                &[(&staged_graph, &graph_output), (&staged_mesh, &mesh_output)],
                &[&stale_mesh],
            )?;
            Ok((mesh_output, Some(graph_output)))
        }
    })();
    if let Err(error) = fs::remove_dir_all(&stage) {
        eprintln!(
            "earthmesh_cli: MPAS staging cleanup {}: {error}",
            stage.display()
        );
    }
    result
}

/// Every cell next to a selected one is a cell of the parent, not a site on
/// its open edge: the selected cells' edges then carry their weights, and
/// every number delivered is the one a closed parent would give. `first_open`
/// is the payload row of the first open site.
fn selected_cells_are_interior(
    n_edges_on_cell: &[i32],
    cells_on_cell: &[[i32; 10]],
    rows: &[usize],
    first_open: usize,
) -> io::Result<()> {
    for &cell in rows {
        let edges = usize::try_from(n_edges_on_cell[cell]).unwrap_or(0);
        if cells_on_cell[cell]
            .iter()
            .take(edges)
            .any(|&neighbour| neighbour <= 0 || neighbour as usize >= first_open)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "selected MPAS cell {cell} borders the regional parent's open edge; \
                     the parent must reach at least one cell past the delivered domain"
                ),
            ));
        }
    }
    Ok(())
}

fn required_mpas_context(
    path: &Path,
) -> io::Result<crate::mpas_gridfile_context::MpasGridfileContext> {
    crate::mpas_gridfile_context::read_mpas_gridfile_context(path)?
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData,
            "missing persisted MPAS width context; the producer must supply nominal W widths (uniform fallback is not allowed)"))
}

fn validate_final_mpas_topology(
    points: &crate::GridfileMeshPoints,
    closed: bool,
) -> io::Result<()> {
    use earthmesh_quality::topology::{audit_topology_summary, Severity, TopologyIssueType};
    let input = crate::quality_input_from_gridfile_hex_native(points)?;
    if input
        .cells
        .iter()
        .any(|cell| !(5..=7).contains(&cell.vertices.len()))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "MPAS final cells require 5..=7 corners",
        ));
    }
    let summary = audit_topology_summary(&input);
    if closed && (summary.boundary_edge_count != 0 || summary.euler != 2 || summary.components != 1)
    {
        return Err(io::Error::new(io::ErrorKind::Unsupported,
            "regional/masked MPAS final delivery requires global-parent metrics and exact cell mapping; expected one closed sphere"));
    }
    if !closed && summary.genus_zero_euler_expectation != Some(summary.euler) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "MPAS selected topology has invalid regional Euler/boundary structure",
        ));
    }
    if let Some(issue) = summary.issues.into_iter().find(|issue| {
        issue.severity == Severity::Fail
            && (closed
                || !matches!(
                    issue.issue_type,
                    TopologyIssueType::DisconnectedMesh | TopologyIssueType::OrphanCell
                ))
    }) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "MPAS final topology {}: {}",
                issue.issue_type.as_str(),
                issue.message
            ),
        ));
    }
    Ok(())
}

fn validate_gridfile_points_shape(points: &crate::GridfileMeshPoints) -> io::Result<()> {
    let sjx_points = points.m_lon.len();
    let lbx_points = points.w_lon.len();
    let dimc = points.w_to_m_width;
    if points.m_to_w.len() != sjx_points.saturating_mul(3) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "itab_m%iw length {} does not match {sjx_points}x3",
                points.m_to_w.len()
            ),
        ));
    }
    if dimc == 0 || points.w_to_m.len() != lbx_points.saturating_mul(dimc) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "itab_w%im length {} does not match {lbx_points}x{dimc}",
                points.w_to_m.len()
            ),
        ));
    }
    if points.n_w.len() != lbx_points {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "n_ngrwm length {} does not match lbx_points {lbx_points}",
                points.n_w.len()
            ),
        ));
    }
    Ok(())
}

fn unpack_gridfile_connectivity(
    m_to_w_flat: &[i32],
    w_to_m_flat: &[i32],
    dimc: usize,
) -> (Vec<[i32; 3]>, Vec<Vec<i32>>) {
    let m_to_w = m_to_w_flat
        .par_chunks_exact(3)
        .map(|row| [row[0], row[1], row[2]])
        .collect();
    let w_to_m = w_to_m_flat
        .par_chunks_exact(dimc)
        .map(|row| {
            let end = row
                .iter()
                .rposition(|&value| value != 0)
                .map(|idx| idx + 1)
                .unwrap_or(row.len());
            row[..end].to_vec()
        })
        .collect();
    (m_to_w, w_to_m)
}

/// Convert borrowed `GridfileMeshPoints` into an `UnstructuredMesh` without re-reading NetCDF.
pub fn unstructured_mesh_from_gridfile_points_borrowed(
    points: &crate::GridfileMeshPoints,
) -> io::Result<crate::UnstructuredMesh> {
    validate_gridfile_points_shape(points)?;
    let m_points = points
        .m_lon
        .par_iter()
        .zip(&points.m_lat)
        .map(|(&lon, &lat)| crate::LonLatPoint { lon, lat })
        .collect();
    let w_points = points
        .w_lon
        .par_iter()
        .zip(&points.w_lat)
        .map(|(&lon, &lat)| crate::LonLatPoint { lon, lat })
        .collect();
    let (m_to_w, w_to_m) =
        unpack_gridfile_connectivity(&points.m_to_w, &points.w_to_m, points.w_to_m_width);
    let mesh = crate::UnstructuredMesh {
        m_points,
        w_points,
        m_to_w,
        w_to_m,
        n_w_to_m: points.n_w.clone(),
    };
    crate::validate_unstructured_mesh(&mesh)?;
    Ok(mesh)
}

fn unstructured_mesh_from_gridfile_points(
    points: crate::GridfileMeshPoints,
) -> io::Result<crate::UnstructuredMesh> {
    validate_gridfile_points_shape(&points)?;
    let dimc = points.w_to_m_width;
    let crate::GridfileMeshPoints {
        m_lon,
        m_lat,
        w_lon,
        w_lat,
        m_to_w: m_to_w_flat,
        w_to_m: w_to_m_flat,
        n_w,
        ..
    } = points;
    let m_points = m_lon
        .into_par_iter()
        .zip(m_lat)
        .map(|(lon, lat)| crate::LonLatPoint { lon, lat })
        .collect();
    let w_points = w_lon
        .into_par_iter()
        .zip(w_lat)
        .map(|(lon, lat)| crate::LonLatPoint { lon, lat })
        .collect();
    let (m_to_w, w_to_m) = unpack_gridfile_connectivity(&m_to_w_flat, &w_to_m_flat, dimc);
    drop(m_to_w_flat);
    drop(w_to_m_flat);
    let mesh = crate::UnstructuredMesh {
        m_points,
        w_points,
        m_to_w,
        w_to_m,
        n_w_to_m: n_w,
    };
    crate::validate_unstructured_mesh(&mesh)?;
    Ok(mesh)
}
