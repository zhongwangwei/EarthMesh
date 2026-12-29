use crate::mesh_conversion_support::{
    enable_nofill, put_f64_1d, put_f64_fixed_rows, put_i32_1d, put_i32_fixed_rows,
    put_one_to_n_i32_chunked, NETCDF_WRITE_1D_CHUNK_ROWS, NETCDF_WRITE_CHUNK_ROWS,
};
use crate::mpas_subset::{remap_id, SubsetMaps};
use crate::netcdf_to_io_error;
use crate::usize_to_i32;
use crate::validate_compact_mpas_mesh;
use crate::validate_mpas_mesh;
use crate::CompactMpasMesh;
use crate::MpasMesh;
use crate::MpasMeshWriteReport;
use earthmesh_project::MpasNetcdfFormat;
use rayon::prelude::*;
use std::io;
use std::path::Path;
use std::sync::mpsc::sync_channel;
use std::time::Instant;

const MPAS_WRITE_CHUNK_ROWS: usize = NETCDF_WRITE_CHUNK_ROWS;
const MPAS_WEIGHT_STREAM_CHUNK_ROWS: usize = 4_194_304;

pub const MPAS_OCEAN_SPHERE_RADIUS_METERS: f64 = 6_371_220.0;

pub(crate) fn mpas_netcdf_create_options(container: MpasNetcdfFormat) -> netcdf::Options {
    match container {
        MpasNetcdfFormat::Netcdf4 => netcdf::Options::NETCDF4,
        MpasNetcdfFormat::Cdf5 => netcdf::Options::_64BIT_DATA,
    }
}

/// Write the full MPAS mesh schema produced by
/// `MOD_file_preprocess.F90:MPAS_Mesh_Save` as NetCDF-4.
///
/// The Rust data shape preserves the compatibility placeholder row at index `0`; all
/// MPAS-facing variables are written from index `1..`, matching Canonical slices
/// such as `2:num_dbx`, `2:num_sjx`, and `2:num_edge`. Connectivity ids have
/// the internal placeholder row removed before writing, so valid file ids stay
/// 1-based while `0` remains the no-neighbour/missing marker.
pub fn write_mpas_mesh_netcdf(
    output: impl AsRef<Path>,
    mesh: &MpasMesh,
) -> io::Result<MpasMeshWriteReport> {
    write_mpas_mesh_netcdf_with_format(output, mesh, MpasNetcdfFormat::Netcdf4)
}

/// Write the full MPAS mesh schema in the requested NetCDF container format.
pub fn write_mpas_mesh_netcdf_with_format(
    output: impl AsRef<Path>,
    mesh: &MpasMesh,
    container: MpasNetcdfFormat,
) -> io::Result<MpasMeshWriteReport> {
    write_mpas_mesh_netcdf_with_radius(output, mesh, 1.0, false, container)
}

/// Write an MPAS-Ocean mesh using the physical sphere and metric units used by
/// the official MPAS-Ocean mesh database as NetCDF-4.
pub fn write_mpas_ocean_mesh_netcdf(
    output: impl AsRef<Path>,
    mesh: &MpasMesh,
) -> io::Result<MpasMeshWriteReport> {
    write_mpas_ocean_mesh_netcdf_with_format(output, mesh, MpasNetcdfFormat::Netcdf4)
}

/// Write an MPAS-Ocean mesh in the requested NetCDF container format.
pub fn write_mpas_ocean_mesh_netcdf_with_format(
    output: impl AsRef<Path>,
    mesh: &MpasMesh,
    container: MpasNetcdfFormat,
) -> io::Result<MpasMeshWriteReport> {
    write_mpas_mesh_netcdf_with_radius(
        output,
        mesh,
        MPAS_OCEAN_SPHERE_RADIUS_METERS,
        true,
        container,
    )
}

#[cfg(test)]
pub(crate) fn write_compact_mpas_mesh_netcdf_owned(
    output: impl AsRef<Path>,
    mesh: CompactMpasMesh,
) -> io::Result<MpasMeshWriteReport> {
    write_compact_mpas_mesh_netcdf_with_radius(
        output.as_ref(),
        mesh,
        1.0,
        false,
        MpasNetcdfFormat::Netcdf4,
    )
}

#[cfg(test)]
fn write_compact_mpas_mesh_netcdf_with_radius(
    output: &Path,
    mesh: CompactMpasMesh,
    sphere_radius: f64,
    write_ocean_diagnostics: bool,
    container: MpasNetcdfFormat,
) -> io::Result<MpasMeshWriteReport> {
    validate_compact_mpas_mesh(&mesh)?;
    crate::ensure_parent_dir(output)?;
    let n_cells = mesh.cells_xyz.len() - 1;
    let n_vertices = mesh.vertices_xyz.len() - 1;
    let n_edges = mesh.edges_xyz.len() - 1;
    let mut file = begin_compact_mpas_netcdf_file(
        output,
        n_cells,
        n_vertices,
        n_edges,
        sphere_radius,
        write_ocean_diagnostics,
        None,
        container,
    )?;
    stream_compact_edge_weights_to_netcdf(&mut file, &mesh, None)?;
    finish_compact_mpas_netcdf_file_owned(
        file,
        mesh,
        sphere_radius,
        write_ocean_diagnostics,
        output,
    )
}

fn add_mpas_netcdf_header(
    output: &Path,
    n_cells: usize,
    n_vertices: usize,
    n_edges: usize,
    container: MpasNetcdfFormat,
) -> io::Result<netcdf::FileMut> {
    let mut file = crate::create_netcdf_with_options(output, mpas_netcdf_create_options(container))
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("nCells", n_cells)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("nVertices", n_vertices)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("nEdges", n_edges)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("maxEdges", 10)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("maxEdges2", 20)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("TWO", 2).map_err(netcdf_to_io_error)?;
    file.add_dimension("vertexDegree", 3)
        .map_err(netcdf_to_io_error)?;
    Ok(file)
}

fn write_mpas_global_attributes(
    file: &mut netcdf::FileMut,
    sphere_radius: f64,
    provenance: Option<&crate::mpas_gridfile_context::MpasGridfileContext>,
) -> io::Result<()> {
    file.add_attribute("mesh_spec", "1.0")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("on_a_sphere", "YES")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("sphere_radius", sphere_radius)
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("is_periodic", "NO")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("x_period", 0.0_f64)
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("y_period", 0.0_f64)
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("file_id", "bbdd9043")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("source", "Generated by EarthMesh")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("Conventions", "MPAS")
        .map_err(netcdf_to_io_error)?;
    if let Some(ctx) = provenance {
        ctx.write_delivery_provenance_to_open_file(file)?;
    }
    Ok(())
}

fn define_i32_var(
    file: &mut netcdf::FileMut,
    name: &str,
    dims: &[&str],
    non_empty: bool,
) -> io::Result<()> {
    let mut var = file
        .add_variable::<i32>(name, dims)
        .map_err(netcdf_to_io_error)?;
    if non_empty {
        enable_nofill(&mut var);
    }
    Ok(())
}

fn define_f64_var(
    file: &mut netcdf::FileMut,
    name: &str,
    dims: &[&str],
    non_empty: bool,
) -> io::Result<()> {
    let mut var = file
        .add_variable::<f64>(name, dims)
        .map_err(netcdf_to_io_error)?;
    if non_empty {
        enable_nofill(&mut var);
    }
    Ok(())
}

fn existing_var<'a>(
    file: &'a mut netcdf::FileMut,
    name: &str,
) -> io::Result<netcdf::VariableMut<'a>> {
    file.variable_mut(name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing pre-defined MPAS NetCDF variable {name}"),
        )
    })
}

fn put_existing_scaled_f64_1d_owned(
    file: &mut netcdf::FileMut,
    name: &str,
    mut values: Vec<f64>,
    scale: f64,
) -> io::Result<()> {
    if values.len() <= 1 {
        return Ok(());
    }
    if scale != 1.0 {
        values[1..].par_iter_mut().for_each(|v| *v *= scale);
    }
    let mut var = existing_var(file, name)?;
    put_f64_1d(&mut var, &values[1..])
}

fn put_existing_scaled_f64_fixed_rows_owned<const W: usize>(
    file: &mut netcdf::FileMut,
    name: &str,
    mut rows: Vec<[f64; W]>,
    scale: f64,
) -> io::Result<()> {
    if rows.len() <= 1 || W == 0 {
        return Ok(());
    }
    if scale != 1.0 {
        rows[1..].par_iter_mut().for_each(|row| {
            for v in row.iter_mut() {
                *v *= scale;
            }
        });
    }
    let mut var = existing_var(file, name)?;
    put_f64_fixed_rows(&mut var, &rows[1..])
}

pub(crate) fn begin_compact_mpas_netcdf_file(
    output: &Path,
    n_cells: usize,
    n_vertices: usize,
    n_edges: usize,
    sphere_radius: f64,
    write_ocean_diagnostics: bool,
    provenance: Option<&crate::mpas_gridfile_context::MpasGridfileContext>,
    container: MpasNetcdfFormat,
) -> io::Result<netcdf::FileMut> {
    usize_to_i32("indexToCellID", n_cells)?;
    usize_to_i32("indexToVertexID", n_vertices)?;
    usize_to_i32("indexToEdgeID", n_edges)?;
    crate::ensure_parent_dir(output)?;

    let mut file = add_mpas_netcdf_header(output, n_cells, n_vertices, n_edges, container)?;
    let has_cells = n_cells > 0;
    let has_vertices = n_vertices > 0;
    let has_edges = n_edges > 0;

    define_i32_var(&mut file, "indexToCellID", &["nCells"], has_cells)?;
    for name in ["latCell", "lonCell", "xCell", "yCell", "zCell"] {
        define_f64_var(&mut file, name, &["nCells"], has_cells)?;
    }
    define_i32_var(&mut file, "indexToVertexID", &["nVertices"], has_vertices)?;
    for name in ["latVertex", "lonVertex", "xVertex", "yVertex", "zVertex"] {
        define_f64_var(&mut file, name, &["nVertices"], has_vertices)?;
    }
    define_i32_var(&mut file, "indexToEdgeID", &["nEdges"], has_edges)?;
    for name in ["latEdge", "lonEdge", "xEdge", "yEdge", "zEdge"] {
        define_f64_var(&mut file, name, &["nEdges"], has_edges)?;
    }
    define_i32_var(&mut file, "nEdgesOnCell", &["nCells"], has_cells)?;
    for name in ["cellsOnCell", "verticesOnCell", "edgesOnCell"] {
        define_i32_var(&mut file, name, &["nCells", "maxEdges"], has_cells)?;
    }
    for name in ["cellsOnVertex", "edgesOnVertex"] {
        define_i32_var(
            &mut file,
            name,
            &["nVertices", "vertexDegree"],
            has_vertices,
        )?;
    }
    define_i32_var(&mut file, "boundaryVertex", &["nVertices"], has_vertices)?;
    for name in ["cellsOnEdge", "verticesOnEdge"] {
        define_i32_var(&mut file, name, &["nEdges", "TWO"], has_edges)?;
    }
    define_i32_var(&mut file, "nEdgesOnEdge", &["nEdges"], has_edges)?;
    define_i32_var(
        &mut file,
        "edgesOnEdge",
        &["nEdges", "maxEdges2"],
        has_edges,
    )?;
    define_f64_var(&mut file, "areaCell", &["nCells"], has_cells)?;
    define_f64_var(&mut file, "areaTriangle", &["nVertices"], has_vertices)?;
    define_f64_var(
        &mut file,
        "kiteAreasOnVertex",
        &["nVertices", "vertexDegree"],
        has_vertices,
    )?;
    for name in ["dvEdge", "dcEdge", "angleEdge"] {
        define_f64_var(&mut file, name, &["nEdges"], has_edges)?;
    }
    define_f64_var(
        &mut file,
        "weightsOnEdge",
        &["nEdges", "maxEdges2"],
        has_edges,
    )?;
    define_f64_var(&mut file, "meshDensity", &["nCells"], has_cells)?;
    if write_ocean_diagnostics {
        define_f64_var(&mut file, "cellQuality", &["nCells"], has_cells)?;
        define_f64_var(&mut file, "gridSpacing", &["nCells"], has_cells)?;
        define_f64_var(&mut file, "triangleQuality", &["nVertices"], has_vertices)?;
        define_f64_var(
            &mut file,
            "triangleAngleQuality",
            &["nVertices"],
            has_vertices,
        )?;
        define_i32_var(&mut file, "obtuseTriangle", &["nVertices"], has_vertices)?;
    }
    define_f64_var(&mut file, "nominalMinDc", &[], false)?;
    define_f64_var(&mut file, "error_segment", &["nEdges"], has_edges)?;
    write_mpas_global_attributes(&mut file, sphere_radius, provenance)?;
    if container == MpasNetcdfFormat::Cdf5 {
        file.enddef().map_err(netcdf_to_io_error)?;
    }
    Ok(file)
}

struct WeightChunkBuf {
    start: usize,
    end: usize,
    n: Vec<u8>,
    e: Vec<[i32; 20]>,
    w: Vec<[f64; 20]>,
    err: Vec<f64>,
}

impl WeightChunkBuf {
    fn new(capacity_rows: usize) -> Self {
        Self {
            start: 0,
            end: 0,
            n: vec![0u8; capacity_rows],
            e: vec![[0i32; 20]; capacity_rows],
            w: vec![[0.0f64; 20]; capacity_rows],
            err: vec![0.0f64; capacity_rows],
        }
    }
}

fn fill_weight_chunk(
    parent: &CompactMpasMesh,
    subset_maps: Option<&SubsetMaps>,
    start: usize,
    end: usize,
    buf: &mut WeightChunkBuf,
) -> io::Result<()> {
    let len = end - start;
    buf.start = start;
    buf.end = end;
    (start..end)
        .into_par_iter()
        .zip(buf.n[..len].par_iter_mut())
        .zip(buf.e[..len].par_iter_mut())
        .zip(buf.w[..len].par_iter_mut())
        .zip(buf.err[..len].par_iter_mut())
        .try_for_each(
            |((((out_idx, n_out), e_out), w_out), err_out)| -> io::Result<()> {
                let parent_edge = subset_maps.map_or(out_idx + 1, |maps| maps.kept_edges[out_idx]);
                let (nw, mut eoe, mut woe, err) = earthmesh_mesh::compute_compact_edge_weights_row(
                    parent_edge,
                    &parent.area_cell,
                    &parent.angle_edge,
                    &parent.dc_edge,
                    &parent.dv_edge,
                    &parent.kite_areas_on_vertex,
                    &parent.edges_on_cell,
                    &parent.cells_on_vertex,
                    &parent.cells_on_edge,
                    &parent.vertices_on_cell,
                    &parent.vertices_on_edge,
                    &parent.n_edges_on_cell,
                )
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "failed to compute MPAS weightsOnEdge payload",
                    )
                })?;
                let mut nw = nw;
                if let Some(maps) = subset_maps {
                    let is_boundary = parent.cells_on_edge[parent_edge].iter().any(|&c| {
                        c == 0 || maps.new_cell.get(c as usize).copied().unwrap_or(0) == 0
                    });
                    if is_boundary {
                        nw = 0;
                        eoe = [0; 20];
                        woe = [0.0; 20];
                    } else {
                        let mut comp_eoe = [0i32; 20];
                        let mut comp_woe = [0.0f64; 20];
                        let mut count = 0usize;
                        for slot in 0..(nw.max(0) as usize).min(20) {
                            let mapped = remap_id(eoe[slot], &maps.new_edge);
                            if mapped != 0 {
                                comp_eoe[count] = mapped;
                                comp_woe[count] = woe[slot];
                                count += 1;
                            }
                        }
                        eoe = comp_eoe;
                        woe = comp_woe;
                        nw = count as i32;
                    }
                }
                *n_out = nw as u8;
                *e_out = eoe;
                *w_out = woe;
                *err_out = err;
                Ok(())
            },
        )
}

fn write_weight_chunk(
    file: &mut netcdf::FileMut,
    buf: &WeightChunkBuf,
    n_edges_on_edge: &mut [u8],
) -> io::Result<()> {
    let len = buf.end - buf.start;
    n_edges_on_edge[buf.start..buf.end].copy_from_slice(&buf.n[..len]);
    existing_var(file, "edgesOnEdge")?
        .put_values(buf.e[..len].as_flattened(), (buf.start..buf.end, ..))
        .map_err(netcdf_to_io_error)?;
    existing_var(file, "weightsOnEdge")?
        .put_values(buf.w[..len].as_flattened(), (buf.start..buf.end, ..))
        .map_err(netcdf_to_io_error)?;
    existing_var(file, "error_segment")?
        .put_values(&buf.err[..len], buf.start..buf.end)
        .map_err(netcdf_to_io_error)?;
    Ok(())
}

pub(crate) fn stream_compact_edge_weights_to_netcdf(
    file: &mut netcdf::FileMut,
    parent: &CompactMpasMesh,
    subset_maps: Option<&SubsetMaps>,
) -> io::Result<()> {
    let n_edges = subset_maps.map_or_else(
        || parent.cells_on_edge.len().saturating_sub(1),
        |maps| maps.kept_edges.len(),
    );
    if n_edges == 0 {
        return Ok(());
    }
    let chunk_max = MPAS_WEIGHT_STREAM_CHUNK_ROWS.min(n_edges);
    let mut n_edges_on_edge = vec![0u8; n_edges];

    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut compute_ms: u128 = 0;
    let mut write_ms: u128 = 0;

    if n_edges <= MPAS_WEIGHT_STREAM_CHUNK_ROWS {
        let mut buf = WeightChunkBuf::new(chunk_max);
        let t0 = Instant::now();
        fill_weight_chunk(parent, subset_maps, 0, n_edges, &mut buf)?;
        compute_ms += t0.elapsed().as_millis();
        let t1 = Instant::now();
        write_weight_chunk(file, &buf, &mut n_edges_on_edge)?;
        write_ms += t1.elapsed().as_millis();
    } else {
        let compute_ms_atomic = std::sync::atomic::AtomicU64::new(0);
        let compute_ms_ref = &compute_ms_atomic;
        std::thread::scope(|scope| -> io::Result<()> {
            let (filled_tx, filled_rx) = sync_channel::<io::Result<WeightChunkBuf>>(1);
            let (free_tx, free_rx) = sync_channel::<WeightChunkBuf>(2);
            let _ = free_tx.send(WeightChunkBuf::new(chunk_max));
            let _ = free_tx.send(WeightChunkBuf::new(chunk_max));

            scope.spawn(move || {
                for start in (0..n_edges).step_by(MPAS_WEIGHT_STREAM_CHUNK_ROWS) {
                    let end = (start + MPAS_WEIGHT_STREAM_CHUNK_ROWS).min(n_edges);
                    let Ok(mut buf) = free_rx.recv() else {
                        break;
                    };
                    let t0 = Instant::now();
                    if let Err(err) = fill_weight_chunk(parent, subset_maps, start, end, &mut buf) {
                        let _ = filled_tx.send(Err(err));
                        break;
                    }
                    compute_ms_ref.fetch_add(
                        u64::try_from(t0.elapsed().as_millis()).unwrap_or(u64::MAX),
                        std::sync::atomic::Ordering::Relaxed,
                    );
                    if filled_tx.send(Ok(buf)).is_err() {
                        break;
                    }
                }
            });

            let write_result: io::Result<()> = (|| {
                while let Ok(item) = filled_rx.recv() {
                    let buf = item?;
                    let t1 = Instant::now();
                    write_weight_chunk(file, &buf, &mut n_edges_on_edge)?;
                    write_ms += t1.elapsed().as_millis();
                    let _ = free_tx.send(buf);
                }
                Ok(())
            })();
            // Drop both channel handles before returning so the producer wakes on early write error.
            drop(free_tx);
            drop(filled_rx);
            write_result
        })?;
        compute_ms = u128::from(compute_ms_atomic.load(std::sync::atomic::Ordering::Relaxed));
    }

    {
        let mut var = existing_var(file, "nEdgesOnEdge")?;
        let mut n_buf = Vec::with_capacity(NETCDF_WRITE_1D_CHUNK_ROWS.min(n_edges));
        let t1 = Instant::now();
        for start in (0..n_edges).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
            let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(n_edges);
            n_buf.clear();
            n_buf.extend(n_edges_on_edge[start..end].iter().map(|&n| i32::from(n)));
            var.put_values(&n_buf, start..end)
                .map_err(netcdf_to_io_error)?;
        }
        write_ms += t1.elapsed().as_millis();
    }
    if timing_enabled {
        eprintln!(
            "earthmesh_delivery: cmrc_timing phase=mpas_stream_weights_detail compute_ms={compute_ms} write_ms={write_ms}{}",
            crate::format_cmrc_memory_suffix()
        );
    }
    Ok(())
}

fn log_mpas_nc_subphase(timing_enabled: bool, phase: &str, started: &mut Instant) {
    if timing_enabled {
        eprintln!(
            "earthmesh_delivery: cmrc_timing phase={phase} elapsed_ms={}{}",
            started.elapsed().as_millis(),
            crate::format_cmrc_memory_suffix()
        );
        *started = Instant::now();
    }
}

fn put_lonlat_radians_owned(
    file: &mut netcdf::FileMut,
    lat_name: &str,
    lon_name: &str,
    lonlat: Vec<earthmesh_mesh::LonLatDegrees>,
) -> io::Result<()> {
    if lonlat.len() <= 1 {
        return Ok(());
    }
    let slice = &lonlat[1..];
    let mut buf = vec![0.0f64; NETCDF_WRITE_1D_CHUNK_ROWS.min(slice.len())];
    {
        let mut var = existing_var(file, lat_name)?;
        for start in (0..slice.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
            let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(slice.len());
            let out = &mut buf[..end - start];
            out.par_iter_mut()
                .zip(&slice[start..end])
                .for_each(|(dst, pt)| *dst = earthmesh_core::deg_to_rad(pt.lat_degrees));
            var.put_values(out, start..end)
                .map_err(netcdf_to_io_error)?;
        }
    }
    {
        let mut var = existing_var(file, lon_name)?;
        for start in (0..slice.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
            let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(slice.len());
            let out = &mut buf[..end - start];
            out.par_iter_mut()
                .zip(&slice[start..end])
                .for_each(|(dst, pt)| {
                    let mut lon_degrees = pt.lon_degrees;
                    if lon_degrees < 0.0 {
                        lon_degrees += 360.0;
                    }
                    *dst = earthmesh_core::deg_to_rad(lon_degrees);
                });
            var.put_values(out, start..end)
                .map_err(netcdf_to_io_error)?;
        }
    }
    Ok(())
}

fn put_xyz_scaled_owned(
    file: &mut netcdf::FileMut,
    x_name: &str,
    y_name: &str,
    z_name: &str,
    points: Vec<earthmesh_mesh::CartesianPoint>,
    scale: f64,
) -> io::Result<()> {
    if points.len() <= 1 {
        return Ok(());
    }
    let slice = &points[1..];
    let mut buf = vec![0.0f64; NETCDF_WRITE_1D_CHUNK_ROWS.min(slice.len())];
    for (axis, name) in [(0usize, x_name), (1usize, y_name), (2usize, z_name)] {
        let mut var = existing_var(file, name)?;
        for start in (0..slice.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
            let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(slice.len());
            let out = &mut buf[..end - start];
            out.par_iter_mut()
                .zip(&slice[start..end])
                .for_each(|(dst, pt)| {
                    let component = match axis {
                        0 => pt.x,
                        1 => pt.y,
                        _ => pt.z,
                    };
                    *dst = component * scale;
                });
            var.put_values(out, start..end)
                .map_err(netcdf_to_io_error)?;
        }
    }
    Ok(())
}

pub(crate) fn write_compact_mpas_non_weight_fields_and_drop(
    file: &mut netcdf::FileMut,
    mesh: &mut CompactMpasMesh,
    sphere_radius: f64,
    write_ocean_diagnostics: bool,
) -> io::Result<()> {
    let n_cells = mesh.cells_on_cell.len().saturating_sub(1);
    let n_vertices = mesh.cells_on_vertex.len().saturating_sub(1);
    let n_edges = mesh.cells_on_edge.len().saturating_sub(1);
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut sub_started = Instant::now();

    {
        let mut var = existing_var(file, "indexToCellID")?;
        put_one_to_n_i32_chunked(&mut var, n_cells)?;
    }
    put_lonlat_radians_owned(
        file,
        "latCell",
        "lonCell",
        std::mem::take(&mut mesh.cell_lonlat),
    )?;
    put_xyz_scaled_owned(
        file,
        "xCell",
        "yCell",
        "zCell",
        std::mem::take(&mut mesh.cells_xyz),
        sphere_radius,
    )?;

    {
        let mut var = existing_var(file, "indexToVertexID")?;
        put_one_to_n_i32_chunked(&mut var, n_vertices)?;
    }
    put_lonlat_radians_owned(
        file,
        "latVertex",
        "lonVertex",
        std::mem::take(&mut mesh.vertex_lonlat),
    )?;
    put_xyz_scaled_owned(
        file,
        "xVertex",
        "yVertex",
        "zVertex",
        std::mem::take(&mut mesh.vertices_xyz),
        sphere_radius,
    )?;

    {
        let mut var = existing_var(file, "indexToEdgeID")?;
        put_one_to_n_i32_chunked(&mut var, n_edges)?;
    }
    put_lonlat_radians_owned(
        file,
        "latEdge",
        "lonEdge",
        std::mem::take(&mut mesh.edge_lonlat),
    )?;
    put_xyz_scaled_owned(
        file,
        "xEdge",
        "yEdge",
        "zEdge",
        std::mem::take(&mut mesh.edges_xyz),
        sphere_radius,
    )?;
    log_mpas_nc_subphase(timing_enabled, "mpas_nc_coords", &mut sub_started);

    if write_ocean_diagnostics {
        write_mpas_ocean_quality_fields_slices_impl(
            file,
            sphere_radius,
            &mesh.n_edges_on_cell,
            &mesh.edges_on_cell,
            &mesh.edges_on_vertex,
            &mesh.dc_edge,
            &mesh.dv_edge,
        )?;
        log_mpas_nc_subphase(timing_enabled, "mpas_nc_ocean_diag", &mut sub_started);
    }

    {
        let cells_on_cell = std::mem::take(&mut mesh.cells_on_cell);
        let mut var = existing_var(file, "cellsOnCell")?;
        put_i32_fixed_rows(&mut var, &cells_on_cell[1..])?;
    }
    {
        let cells_on_vertex = &mesh.cells_on_vertex[1..];
        {
            let mut var = existing_var(file, "cellsOnVertex")?;
            put_i32_fixed_rows(&mut var, cells_on_vertex)?;
        }
        let boundary_vertex = cells_on_vertex
            .par_iter()
            .map(|row| i32::from(row.iter().filter(|cell| **cell > 0).count() == 1))
            .collect::<Vec<_>>();
        let mut var = existing_var(file, "boundaryVertex")?;
        put_i32_1d(&mut var, &boundary_vertex)?;
    }
    {
        let edges_on_vertex = std::mem::take(&mut mesh.edges_on_vertex);
        let mut var = existing_var(file, "edgesOnVertex")?;
        put_i32_fixed_rows(&mut var, &edges_on_vertex[1..])?;
    }

    let area_scale = sphere_radius * sphere_radius;
    put_existing_scaled_f64_1d_owned(
        file,
        "areaTriangle",
        std::mem::take(&mut mesh.area_triangle),
        area_scale,
    )?;
    put_existing_scaled_f64_1d_owned(
        file,
        "meshDensity",
        std::mem::take(&mut mesh.mesh_density),
        1.0,
    )?;
    existing_var(file, "nominalMinDc")?
        .put_values(&[mesh.nominal_min_dc * sphere_radius], ..)
        .map_err(netcdf_to_io_error)?;
    log_mpas_nc_subphase(
        timing_enabled,
        "mpas_nc_early_non_weights",
        &mut sub_started,
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_weight_input_fields_and_close(
    mut file: netcdf::FileMut,
    n_cells: usize,
    n_vertices: usize,
    n_edges: usize,
    n_edges_on_cell: Vec<i32>,
    vertices_on_cell: Vec<[i32; 10]>,
    edges_on_cell: Vec<[i32; 10]>,
    cells_on_edge: Vec<[i32; 2]>,
    vertices_on_edge: Vec<[i32; 2]>,
    area_cell: Vec<f64>,
    kite_areas_on_vertex: Vec<[f64; 3]>,
    dv_edge: Vec<f64>,
    dc_edge: Vec<f64>,
    angle_edge: Vec<f64>,
    sphere_radius: f64,
    output: &Path,
) -> io::Result<MpasMeshWriteReport> {
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut sub_started = Instant::now();

    {
        let mut var = existing_var(&mut file, "nEdgesOnCell")?;
        put_i32_1d(&mut var, &n_edges_on_cell[1..])?;
    }
    drop(n_edges_on_cell);
    {
        let mut var = existing_var(&mut file, "verticesOnCell")?;
        put_i32_fixed_rows(&mut var, &vertices_on_cell[1..])?;
    }
    drop(vertices_on_cell);
    {
        let mut var = existing_var(&mut file, "edgesOnCell")?;
        put_i32_fixed_rows(&mut var, &edges_on_cell[1..])?;
    }
    drop(edges_on_cell);
    {
        let mut var = existing_var(&mut file, "cellsOnEdge")?;
        put_i32_fixed_rows(&mut var, &cells_on_edge[1..])?;
    }
    drop(cells_on_edge);
    {
        let mut var = existing_var(&mut file, "verticesOnEdge")?;
        put_i32_fixed_rows(&mut var, &vertices_on_edge[1..])?;
    }
    drop(vertices_on_edge);
    log_mpas_nc_subphase(timing_enabled, "mpas_nc_connectivity", &mut sub_started);

    let area_scale = sphere_radius * sphere_radius;
    put_existing_scaled_f64_1d_owned(&mut file, "areaCell", area_cell, area_scale)?;
    put_existing_scaled_f64_fixed_rows_owned(
        &mut file,
        "kiteAreasOnVertex",
        kite_areas_on_vertex,
        area_scale,
    )?;
    put_existing_scaled_f64_1d_owned(&mut file, "dvEdge", dv_edge, sphere_radius)?;
    put_existing_scaled_f64_1d_owned(&mut file, "dcEdge", dc_edge, sphere_radius)?;
    put_existing_scaled_f64_1d_owned(&mut file, "angleEdge", angle_edge, 1.0)?;
    log_mpas_nc_subphase(timing_enabled, "mpas_nc_metrics", &mut sub_started);

    file.close().map_err(netcdf_to_io_error)?;
    log_mpas_nc_subphase(timing_enabled, "mpas_nc_close", &mut sub_started);

    Ok(MpasMeshWriteReport {
        output: output.to_path_buf(),
        n_cells,
        n_vertices,
        n_edges,
    })
}

pub(crate) fn finish_compact_mpas_weight_inputs_owned(
    file: netcdf::FileMut,
    mut mesh: CompactMpasMesh,
    sphere_radius: f64,
    output: &Path,
) -> io::Result<MpasMeshWriteReport> {
    mesh.cells_on_vertex = Vec::new();
    let n_cells = mesh.n_edges_on_cell.len().saturating_sub(1);
    let n_vertices = mesh.kite_areas_on_vertex.len().saturating_sub(1);
    let n_edges = mesh.cells_on_edge.len().saturating_sub(1);
    write_weight_input_fields_and_close(
        file,
        n_cells,
        n_vertices,
        n_edges,
        mesh.n_edges_on_cell,
        mesh.vertices_on_cell,
        mesh.edges_on_cell,
        mesh.cells_on_edge,
        mesh.vertices_on_edge,
        mesh.area_cell,
        mesh.kite_areas_on_vertex,
        mesh.dv_edge,
        mesh.dc_edge,
        mesh.angle_edge,
        sphere_radius,
        output,
    )
}

pub(crate) fn finish_compact_mpas_netcdf_file_owned(
    mut file: netcdf::FileMut,
    mut mesh: CompactMpasMesh,
    sphere_radius: f64,
    write_ocean_diagnostics: bool,
    output: &Path,
) -> io::Result<MpasMeshWriteReport> {
    validate_compact_mpas_mesh(&mesh)?;
    let n_cells = mesh.cells_xyz.len().saturating_sub(1);
    let n_vertices = mesh.vertices_xyz.len().saturating_sub(1);
    let n_edges = mesh.edges_xyz.len().saturating_sub(1);
    write_compact_mpas_non_weight_fields_and_drop(
        &mut file,
        &mut mesh,
        sphere_radius,
        write_ocean_diagnostics,
    )?;
    mesh.cells_on_vertex = Vec::new();
    write_weight_input_fields_and_close(
        file,
        n_cells,
        n_vertices,
        n_edges,
        mesh.n_edges_on_cell,
        mesh.vertices_on_cell,
        mesh.edges_on_cell,
        mesh.cells_on_edge,
        mesh.vertices_on_edge,
        mesh.area_cell,
        mesh.kite_areas_on_vertex,
        mesh.dv_edge,
        mesh.dc_edge,
        mesh.angle_edge,
        sphere_radius,
        output,
    )
}

fn write_mpas_mesh_netcdf_with_radius(
    output: impl AsRef<Path>,
    mesh: &MpasMesh,
    sphere_radius: f64,
    write_ocean_diagnostics: bool,
    container: MpasNetcdfFormat,
) -> io::Result<MpasMeshWriteReport> {
    validate_mpas_mesh(mesh)?;
    let output = output.as_ref();
    let n_cells = mesh.x_cell.len() - 1;
    let n_vertices = mesh.x_vertex.len() - 1;
    let n_edges = mesh.x_edge.len() - 1;

    let mut file = begin_compact_mpas_netcdf_file(
        output,
        n_cells,
        n_vertices,
        n_edges,
        sphere_radius,
        write_ocean_diagnostics,
        None,
        container,
    )?;

    put_one_to_n_i32_chunked(&mut existing_var(&mut file, "indexToCellID")?, n_cells)?;
    put_f64_1d(
        &mut existing_var(&mut file, "latCell")?,
        &mesh.lat_cell[1..],
    )?;
    put_f64_1d(
        &mut existing_var(&mut file, "lonCell")?,
        &mesh.lon_cell[1..],
    )?;
    put_existing_scaled_f64_1d_slice(&mut file, "xCell", &mesh.x_cell[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "yCell", &mesh.y_cell[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "zCell", &mesh.z_cell[1..], sphere_radius)?;
    put_one_to_n_i32_chunked(&mut existing_var(&mut file, "indexToVertexID")?, n_vertices)?;
    put_f64_1d(
        &mut existing_var(&mut file, "latVertex")?,
        &mesh.lat_vertex[1..],
    )?;
    put_f64_1d(
        &mut existing_var(&mut file, "lonVertex")?,
        &mesh.lon_vertex[1..],
    )?;
    put_existing_scaled_f64_1d_slice(&mut file, "xVertex", &mesh.x_vertex[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "yVertex", &mesh.y_vertex[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "zVertex", &mesh.z_vertex[1..], sphere_radius)?;
    put_one_to_n_i32_chunked(&mut existing_var(&mut file, "indexToEdgeID")?, n_edges)?;
    put_f64_1d(
        &mut existing_var(&mut file, "latEdge")?,
        &mesh.lat_edge[1..],
    )?;
    put_f64_1d(
        &mut existing_var(&mut file, "lonEdge")?,
        &mesh.lon_edge[1..],
    )?;
    put_existing_scaled_f64_1d_slice(&mut file, "xEdge", &mesh.x_edge[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "yEdge", &mesh.y_edge[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "zEdge", &mesh.z_edge[1..], sphere_radius)?;
    put_i32_1d(
        &mut existing_var(&mut file, "nEdgesOnCell")?,
        &mesh.n_edges_on_cell[1..],
    )?;
    put_existing_i32_matrix_rows(&mut file, "cellsOnCell", &mesh.cells_on_cell[1..])?;
    put_existing_i32_matrix_rows(&mut file, "verticesOnCell", &mesh.vertices_on_cell[1..])?;
    put_existing_i32_matrix_rows(&mut file, "edgesOnCell", &mesh.edges_on_cell[1..])?;
    put_existing_i32_matrix_rows(&mut file, "cellsOnVertex", &mesh.cells_on_vertex[1..])?;
    put_existing_i32_matrix_rows(&mut file, "edgesOnVertex", &mesh.edges_on_vertex[1..])?;
    // Match the checked MPAS-Ocean SOMA published meshes: two surviving cells
    // keep boundaryVertex=0; only a single surviving cell marks the vertex 1.
    let boundary_vertex = mesh.cells_on_vertex[1..]
        .par_iter()
        .map(|row| i32::from(row.iter().filter(|cell| **cell > 0).count() == 1))
        .collect::<Vec<_>>();
    put_i32_1d(
        &mut existing_var(&mut file, "boundaryVertex")?,
        &boundary_vertex,
    )?;
    put_i32_fixed_rows(
        &mut existing_var(&mut file, "cellsOnEdge")?,
        &mesh.cells_on_edge[1..],
    )?;
    put_i32_fixed_rows(
        &mut existing_var(&mut file, "verticesOnEdge")?,
        &mesh.vertices_on_edge[1..],
    )?;
    put_i32_1d(
        &mut existing_var(&mut file, "nEdgesOnEdge")?,
        &mesh.n_edges_on_edge[1..],
    )?;
    put_existing_i32_matrix_rows(&mut file, "edgesOnEdge", &mesh.edges_on_edge[1..])?;
    let area_scale = sphere_radius * sphere_radius;
    put_existing_scaled_f64_1d_slice(&mut file, "areaCell", &mesh.area_cell[1..], area_scale)?;
    put_existing_scaled_f64_1d_slice(
        &mut file,
        "areaTriangle",
        &mesh.area_triangle[1..],
        area_scale,
    )?;
    put_existing_scaled_f64_matrix_rows(
        &mut file,
        "kiteAreasOnVertex",
        &mesh.kite_areas_on_vertex[1..],
        area_scale,
    )?;
    put_existing_scaled_f64_1d_slice(&mut file, "dvEdge", &mesh.dv_edge[1..], sphere_radius)?;
    put_existing_scaled_f64_1d_slice(&mut file, "dcEdge", &mesh.dc_edge[1..], sphere_radius)?;
    put_f64_1d(
        &mut existing_var(&mut file, "angleEdge")?,
        &mesh.angle_edge[1..],
    )?;
    put_existing_scaled_f64_matrix_rows(
        &mut file,
        "weightsOnEdge",
        &mesh.weights_on_edge[1..],
        1.0,
    )?;
    put_f64_1d(
        &mut existing_var(&mut file, "meshDensity")?,
        &mesh.mesh_density[1..],
    )?;
    if write_ocean_diagnostics {
        write_mpas_ocean_quality_fields_slices_impl(
            &mut file,
            sphere_radius,
            &mesh.n_edges_on_cell,
            &mesh.edges_on_cell,
            &mesh.edges_on_vertex,
            &mesh.dc_edge,
            &mesh.dv_edge,
        )?;
    }
    existing_var(&mut file, "nominalMinDc")?
        .put_values(&[mesh.nominal_min_dc * sphere_radius], ..)
        .map_err(netcdf_to_io_error)?;
    put_f64_1d(
        &mut existing_var(&mut file, "error_segment")?,
        &mesh.error_segment[1..],
    )?;

    file.close().map_err(netcdf_to_io_error)?;

    Ok(MpasMeshWriteReport {
        output: output.to_path_buf(),
        n_cells,
        n_vertices,
        n_edges,
    })
}

#[allow(clippy::too_many_arguments)]
fn write_mpas_ocean_quality_fields_slices_impl<E1: AsRef<[i32]> + Sync, E2: AsRef<[i32]> + Sync>(
    file: &mut netcdf::FileMut,
    sphere_radius: f64,
    n_edges_on_cell: &[i32],
    edges_on_cell: &[E1],
    edges_on_vertex: &[E2],
    dc_edge: &[f64],
    dv_edge: &[f64],
) -> io::Result<()> {
    let (cell_quality, grid_spacing): (Vec<f64>, Vec<f64>) = (1..edges_on_cell.len())
        .into_par_iter()
        .map(|cell| {
            let count = usize::try_from(n_edges_on_cell[cell]).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("n_edges_on_cell[{cell}] must not be negative"),
                )
            })?;
            let row = edges_on_cell[cell].as_ref();
            if count > row.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("n_edges_on_cell[{cell}] exceeds edges_on_cell row width"),
                ));
            }
            let mut min_dv = f64::MAX;
            let mut max_dv = 0.0_f64;
            let mut dc_sum = 0.0;
            for &edge_id in &row[..count] {
                let edge = mpas_edge_index(edge_id, dv_edge.len(), "edges_on_cell")?;
                min_dv = min_dv.min(dv_edge[edge]);
                max_dv = max_dv.max(dv_edge[edge]);
                dc_sum += dc_edge[edge];
            }
            let cq = if max_dv > 0.0 { min_dv / max_dv } else { 0.0 };
            let gs = if count > 0 {
                (dc_sum / count as f64) * sphere_radius
            } else {
                0.0
            };
            Ok((cq, gs))
        })
        .collect::<io::Result<Vec<_>>>()?
        .into_iter()
        .unzip();

    let vert_metrics = edges_on_vertex[1..]
        .par_iter()
        .map(|row| {
            let mut lengths = [0.0; 3];
            let mut count = 0;
            for &edge_id in row.as_ref().iter().filter(|edge_id| **edge_id > 0) {
                let edge = mpas_edge_index(edge_id, dc_edge.len(), "edges_on_vertex")?;
                lengths[count] = dc_edge[edge];
                count += 1;
            }
            let active = &lengths[..count];
            let min_dc = active.iter().copied().fold(f64::MAX, f64::min);
            let max_dc = active.iter().copied().fold(0.0_f64, f64::max);
            let tq = if max_dc > 0.0 { min_dc / max_dc } else { 0.0 };

            let (taq, obtuse) = if count == 3 {
                let [a, b, c] = lengths;
                if a <= 0.0 || b <= 0.0 || c <= 0.0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "MPAS-Ocean triangle edge lengths must be positive",
                    ));
                }
                // Match MPAS-Tools mesh_converter exactly, including its historical
                // b*c numerator term for angle2, so diagnostics compare bit-for-bit.
                let angles = [
                    ((b * b + c * c - a * a) / (2.0 * b * c))
                        .clamp(-1.0, 1.0)
                        .acos(),
                    ((a * a + c * c - b * c) / (2.0 * a * c))
                        .clamp(-1.0, 1.0)
                        .acos(),
                    ((a * a + b * b - c * c) / (2.0 * a * b))
                        .clamp(-1.0, 1.0)
                        .acos(),
                ];
                let min_angle = angles.iter().copied().fold(f64::MAX, f64::min);
                let max_angle = angles.iter().copied().fold(0.0_f64, f64::max);
                (
                    min_angle / max_angle,
                    i32::from(max_angle > std::f64::consts::FRAC_PI_2),
                )
            } else {
                (1.0, 0)
            };
            Ok((tq, taq, obtuse))
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut triangle_quality = Vec::with_capacity(vert_metrics.len());
    let mut triangle_angle_quality = Vec::with_capacity(vert_metrics.len());
    let mut obtuse_triangle = Vec::with_capacity(vert_metrics.len());
    for (tq, taq, obtuse) in vert_metrics {
        triangle_quality.push(tq);
        triangle_angle_quality.push(taq);
        obtuse_triangle.push(obtuse);
    }

    {
        let mut var = existing_var(file, "cellQuality")?;
        put_f64_1d(&mut var, &cell_quality)?;
    }
    {
        let mut var = existing_var(file, "gridSpacing")?;
        put_f64_1d(&mut var, &grid_spacing)?;
    }
    {
        let mut var = existing_var(file, "triangleQuality")?;
        put_f64_1d(&mut var, &triangle_quality)?;
    }
    {
        let mut var = existing_var(file, "triangleAngleQuality")?;
        put_f64_1d(&mut var, &triangle_angle_quality)?;
    }
    let mut var = existing_var(file, "obtuseTriangle")?;
    put_i32_1d(&mut var, &obtuse_triangle)
}

fn mpas_edge_index(edge_id: i32, len: usize, field: &str) -> io::Result<usize> {
    let edge = usize::try_from(edge_id).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{field} contains negative edge id {edge_id}"),
        )
    })?;
    if edge == 0 || edge >= len {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{field} contains invalid edge id {edge_id}"),
        ));
    }
    Ok(edge)
}

fn put_existing_i32_matrix_rows(
    file: &mut netcdf::FileMut,
    name: &str,
    rows: &[Vec<i32>],
) -> io::Result<()> {
    if rows.is_empty() {
        return Ok(());
    }
    let width = crate::matrix_width(name, rows)?;
    if width == 0 {
        return Ok(());
    }
    let mut var = existing_var(file, name)?;
    let mut buf = Vec::with_capacity(MPAS_WRITE_CHUNK_ROWS.min(rows.len()) * width);
    for start in (0..rows.len()).step_by(MPAS_WRITE_CHUNK_ROWS) {
        let end = (start + MPAS_WRITE_CHUNK_ROWS).min(rows.len());
        buf.clear();
        for row in &rows[start..end] {
            buf.extend_from_slice(row);
        }
        var.put_values(&buf, (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

fn put_existing_scaled_f64_1d_slice(
    file: &mut netcdf::FileMut,
    name: &str,
    values: &[f64],
    scale: f64,
) -> io::Result<()> {
    let mut var = existing_var(file, name)?;
    if scale == 1.0 {
        return put_f64_1d(&mut var, values);
    }
    if values.is_empty() {
        return Ok(());
    }
    let mut buf = Vec::with_capacity(MPAS_WRITE_CHUNK_ROWS.min(values.len()));
    for start in (0..values.len()).step_by(MPAS_WRITE_CHUNK_ROWS) {
        let end = (start + MPAS_WRITE_CHUNK_ROWS).min(values.len());
        buf.clear();
        buf.extend(values[start..end].iter().map(|value| value * scale));
        var.put_values(&buf, start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

fn put_existing_scaled_f64_matrix_rows(
    file: &mut netcdf::FileMut,
    name: &str,
    rows: &[Vec<f64>],
    scale: f64,
) -> io::Result<()> {
    if rows.is_empty() {
        return Ok(());
    }
    let width = crate::f64_matrix_width(name, rows)?;
    if width == 0 {
        return Ok(());
    }
    let mut var = existing_var(file, name)?;
    let mut buf = Vec::with_capacity(MPAS_WRITE_CHUNK_ROWS.min(rows.len()) * width);
    for start in (0..rows.len()).step_by(MPAS_WRITE_CHUNK_ROWS) {
        let end = (start + MPAS_WRITE_CHUNK_ROWS).min(rows.len());
        buf.clear();
        for row in &rows[start..end] {
            if scale == 1.0 {
                buf.extend_from_slice(row);
            } else {
                buf.extend(row.iter().map(|value| value * scale));
            }
        }
        var.put_values(&buf, (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        build_compact_mpas_mesh_from_unstructured_one_based,
        build_mpas_mesh_from_unstructured_one_based,
        mpas_graph_info_writer::{write_compact_mpas_graph_info, write_mpas_graph_info},
        mpas_subset::{
            subset_compact_mpas_mesh_with_maps_owned, subset_mpas_mesh_in_cell_order_owned,
        },
        LonLatPoint, UnstructuredMesh,
    };
    use std::time::{SystemTime, UNIX_EPOCH};

    fn closed_fixture_mesh() -> UnstructuredMesh {
        // Regular spherical tetrahedron (all four primal faces strictly non-inverted;
        // each dual vertex sits at the antipode of the opposite cell center).
        const TET_LAT: f64 = 35.264_389_682_754_654;
        UnstructuredMesh {
            m_points: vec![
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint {
                    lon: 45.0,
                    lat: -TET_LAT,
                },
                LonLatPoint {
                    lon: -45.0,
                    lat: TET_LAT,
                },
                LonLatPoint {
                    lon: 135.0,
                    lat: TET_LAT,
                },
                LonLatPoint {
                    lon: -135.0,
                    lat: -TET_LAT,
                },
            ],
            w_points: vec![
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint {
                    lon: 45.0,
                    lat: TET_LAT,
                },
                LonLatPoint {
                    lon: -45.0,
                    lat: -TET_LAT,
                },
                LonLatPoint {
                    lon: 135.0,
                    lat: -TET_LAT,
                },
                LonLatPoint {
                    lon: -135.0,
                    lat: TET_LAT,
                },
            ],
            m_to_w: vec![
                [1, 1, 1],
                [1, 1, 1],
                [2, 3, 4],
                [2, 3, 5],
                [2, 4, 5],
                [3, 4, 5],
            ],
            w_to_m: vec![
                vec![1],
                vec![1],
                vec![2, 3, 4],
                vec![2, 3, 5],
                vec![2, 4, 5],
                vec![3, 4, 5],
            ],
            n_w_to_m: vec![1, 1, 3, 3, 3, 3],
        }
    }

    fn assert_netcdf_bit_exact(a: &Path, b: &Path) {
        let fa = netcdf::open(a).unwrap();
        let fb = netcdf::open(b).unwrap();
        let attrs_a: Vec<(String, netcdf::AttributeValue)> = fa
            .attributes()
            .map(|att| (att.name().to_string(), att.value().unwrap()))
            .collect();
        let attrs_b: Vec<(String, netcdf::AttributeValue)> = fb
            .attributes()
            .map(|att| (att.name().to_string(), att.value().unwrap()))
            .collect();
        assert_eq!(attrs_a.len(), attrs_b.len());
        for (name, val_a) in &attrs_a {
            let val_b = &attrs_b
                .iter()
                .find(|(other, _)| other == name)
                .unwrap_or_else(|| panic!("missing global attr {name}"))
                .1;
            assert_eq!(val_a, val_b, "global attribute mismatch for {name}");
        }
        let names_a: Vec<String> = fa.variables().map(|v| v.name()).collect();
        let names_b: Vec<String> = fb.variables().map(|v| v.name()).collect();
        assert_eq!(names_a, names_b);
        for name in &names_a {
            let va = fa.variable(name).unwrap();
            let vb = fb.variable(name).unwrap();
            assert_eq!(va.dimensions().len(), vb.dimensions().len(), "{name}");
            let is_int = matches!(va.vartype(), netcdf::types::NcVariableType::Int(_));
            if is_int {
                assert_eq!(
                    va.get_values::<i32, _>(..).unwrap(),
                    vb.get_values::<i32, _>(..).unwrap(),
                    "int mismatch in {name}"
                );
            } else {
                let da = va.get_values::<f64, _>(..).unwrap();
                let db = vb.get_values::<f64, _>(..).unwrap();
                assert_eq!(da.len(), db.len(), "len mismatch in {name}");
                for (i, (x, y)) in da.iter().zip(&db).enumerate() {
                    assert_eq!(x.to_bits(), y.to_bits(), "bit mismatch in {name}[{i}]");
                }
            }
        }
    }

    #[test]
    fn compact_mpas_build_subset_and_write_match_reference_bit_for_bit() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_compact_mpas_parity_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap_or_default()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        let mesh = closed_fixture_mesh();
        let cellwidth = vec![100.0; mesh.w_points.len()];

        let ref_mpas =
            build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3).unwrap();
        let cmp_mpas =
            build_compact_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3).unwrap();

        let ref_nc = root.join("ref.nc4");
        let cmp_nc = root.join("cmp.nc4");
        write_mpas_mesh_netcdf(&ref_nc, &ref_mpas).unwrap();
        write_compact_mpas_mesh_netcdf_owned(&cmp_nc, cmp_mpas.clone()).unwrap();
        assert_netcdf_bit_exact(&ref_nc, &cmp_nc);

        let ref_graph = root.join("ref_graph.info");
        let cmp_graph = root.join("cmp_graph.info");
        write_mpas_graph_info(
            &ref_graph,
            10,
            &ref_mpas.cells_on_cell,
            &ref_mpas.cells_on_edge,
            &ref_mpas.n_edges_on_cell,
        )
        .unwrap();
        write_compact_mpas_graph_info(
            &cmp_graph,
            10,
            &cmp_mpas.cells_on_cell,
            &cmp_mpas.cells_on_edge,
            &cmp_mpas.n_edges_on_cell,
        )
        .unwrap();
        assert_eq!(
            std::fs::read(&ref_graph).unwrap(),
            std::fs::read(&cmp_graph).unwrap()
        );

        let subset_cells = [2usize, 3, 4];
        let ref_sub = subset_mpas_mesh_in_cell_order_owned(ref_mpas, &subset_cells).unwrap();
        let ref_ocean = root.join("ref_ocean.nc4");
        write_mpas_ocean_mesh_netcdf(&ref_ocean, &ref_sub).unwrap();

        let maps =
            crate::mpas_subset::compute_compact_subset_maps(&cmp_mpas, &subset_cells).unwrap();
        let cmp_ocean = root.join("cmp_ocean.nc4");
        let mut nc_file = begin_compact_mpas_netcdf_file(
            &cmp_ocean,
            maps.kept_cells.len(),
            maps.kept_vertices.len(),
            maps.kept_edges.len(),
            MPAS_OCEAN_SPHERE_RADIUS_METERS,
            true,
            None,
            MpasNetcdfFormat::Netcdf4,
        )
        .unwrap();
        stream_compact_edge_weights_to_netcdf(&mut nc_file, &cmp_mpas, Some(&maps)).unwrap();
        let cmp_sub = subset_compact_mpas_mesh_with_maps_owned(cmp_mpas.clone(), &maps).unwrap();
        finish_compact_mpas_netcdf_file_owned(
            nc_file,
            cmp_sub,
            MPAS_OCEAN_SPHERE_RADIUS_METERS,
            true,
            &cmp_ocean,
        )
        .unwrap();
        assert_netcdf_bit_exact(&ref_ocean, &cmp_ocean);

        let cmp_early = root.join("cmp_early.nc4");
        let mut early_mpas = cmp_mpas;
        validate_compact_mpas_mesh(&early_mpas).unwrap();
        let mut early_nc = begin_compact_mpas_netcdf_file(
            &cmp_early,
            early_mpas.cells_xyz.len() - 1,
            early_mpas.vertices_xyz.len() - 1,
            early_mpas.edges_xyz.len() - 1,
            1.0,
            false,
            None,
            MpasNetcdfFormat::Netcdf4,
        )
        .unwrap();
        write_compact_mpas_non_weight_fields_and_drop(&mut early_nc, &mut early_mpas, 1.0, false)
            .unwrap();
        stream_compact_edge_weights_to_netcdf(&mut early_nc, &early_mpas, None).unwrap();
        finish_compact_mpas_weight_inputs_owned(early_nc, early_mpas, 1.0, &cmp_early).unwrap();
        assert_netcdf_bit_exact(&ref_nc, &cmp_early);

        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn cdf5_mpas_writers_match_netcdf4_bit_for_bit_with_cdf5_magic() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_mpas_cdf5_parity_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap_or_default()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        let mesh = closed_fixture_mesh();
        let cellwidth = vec![100.0; mesh.w_points.len()];

        let ref_mpas =
            build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3).unwrap();
        let cmp_mpas =
            build_compact_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3).unwrap();
        let simple =
            crate::build_mpas_simple_mesh_from_unstructured_one_based(&mesh, &cellwidth).unwrap();

        let ref_full = root.join("full.nc4");
        let cdf5_full = root.join("full.nc");
        write_mpas_mesh_netcdf(&ref_full, &ref_mpas).unwrap();
        write_mpas_mesh_netcdf_with_format(&cdf5_full, &ref_mpas, MpasNetcdfFormat::Cdf5).unwrap();
        assert!(std::fs::read(&cdf5_full).unwrap().starts_with(b"CDF\x05"));
        assert_netcdf_bit_exact(&ref_full, &cdf5_full);

        let cdf5_compact = root.join("compact.nc");
        write_compact_mpas_mesh_netcdf_with_radius(
            &cdf5_compact,
            cmp_mpas,
            1.0,
            false,
            MpasNetcdfFormat::Cdf5,
        )
        .unwrap();
        assert!(std::fs::read(&cdf5_compact)
            .unwrap()
            .starts_with(b"CDF\x05"));
        assert_netcdf_bit_exact(&ref_full, &cdf5_compact);

        let ref_ocean = root.join("ocean.nc4");
        let cdf5_ocean = root.join("ocean.nc");
        write_mpas_ocean_mesh_netcdf(&ref_ocean, &ref_mpas).unwrap();
        write_mpas_ocean_mesh_netcdf_with_format(&cdf5_ocean, &ref_mpas, MpasNetcdfFormat::Cdf5)
            .unwrap();
        assert!(std::fs::read(&cdf5_ocean).unwrap().starts_with(b"CDF\x05"));
        assert_netcdf_bit_exact(&ref_ocean, &cdf5_ocean);

        let ref_simple = root.join("simple.nc4");
        let cdf5_simple = root.join("simple.nc");
        crate::write_mpas_simple_mesh_netcdf(&ref_simple, &simple).unwrap();
        crate::write_mpas_simple_mesh_netcdf_with_format(
            &cdf5_simple,
            &simple,
            MpasNetcdfFormat::Cdf5,
        )
        .unwrap();
        assert!(std::fs::read(&cdf5_simple).unwrap().starts_with(b"CDF\x05"));
        assert_netcdf_bit_exact(&ref_simple, &cdf5_simple);

        std::fs::remove_dir_all(&root).unwrap();
    }
}
