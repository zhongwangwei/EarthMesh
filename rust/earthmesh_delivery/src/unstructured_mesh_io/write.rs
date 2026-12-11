use std::io;
use std::path::Path;

use crate::mesh_conversion_support::enable_nofill;
use crate::{
    lat_values, lon_values, netcdf_to_io_error, unstructured_dimc, validate_unstructured_mesh,
    GridfileMetadataSlices, UnstructuredMesh, UnstructuredMeshWriteReport,
};

use super::rows::{flatten_m_to_w, flatten_w_to_m};

const WRITE_CHUNK_ROWS: usize = 262_144;

fn write_f64_points_chunked(
    file: &mut netcdf::FileMut,
    name: &str,
    dim: &str,
    points: &[crate::LonLatPoint],
    extract: fn(&[crate::LonLatPoint]) -> Vec<f64>,
) -> io::Result<()> {
    let mut var = file
        .add_variable::<f64>(name, &[dim])
        .map_err(netcdf_to_io_error)?;
    if !points.is_empty() {
        enable_nofill(&mut var);
    }
    for start in (0..points.len()).step_by(WRITE_CHUNK_ROWS) {
        let end = (start + WRITE_CHUNK_ROWS).min(points.len());
        var.put_values(&extract(&points[start..end]), start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub fn write_unstructured_mesh_netcdf(
    output: impl AsRef<Path>,
    mesh: &UnstructuredMesh,
) -> io::Result<UnstructuredMeshWriteReport> {
    write_unstructured_mesh_netcdf_with_metadata(output, mesh, Default::default())
}

pub fn write_unstructured_mesh_netcdf_with_refine_levels(
    output: impl AsRef<Path>,
    mesh: &UnstructuredMesh,
    m_refine_level: Option<&[i32]>,
    w_refine_level: Option<&[i32]>,
) -> io::Result<UnstructuredMeshWriteReport> {
    write_unstructured_mesh_netcdf_with_metadata(
        output,
        mesh,
        GridfileMetadataSlices {
            m_refine_level,
            w_refine_level,
            ..Default::default()
        },
    )
}

pub fn write_unstructured_mesh_netcdf_with_metadata(
    output: impl AsRef<Path>,
    mesh: &UnstructuredMesh,
    metadata: GridfileMetadataSlices<'_>,
) -> io::Result<UnstructuredMeshWriteReport> {
    validate_unstructured_mesh(mesh)?;
    if let Some(context) = metadata.mpas {
        context.validate(mesh.w_points.len())?;
    }
    if let Some(context) = metadata.hfield {
        context.validate()?;
    }
    if let Some(sites) = metadata.open_boundary {
        sites.validate(mesh.m_points.len())?;
    }
    for (name, values) in [
        ("earthmesh_m_refine_level", metadata.m_refine_level),
        (
            "earthmesh_m_refine_level_orig",
            metadata.m_refine_level_orig,
        ),
        ("earthmesh_m_ngr", metadata.m_ngr),
    ] {
        validate_metadata_len(name, values, mesh.m_points.len())?;
    }
    for (name, values) in [
        ("earthmesh_w_refine_level", metadata.w_refine_level),
        (
            "earthmesh_w_refine_level_orig",
            metadata.w_refine_level_orig,
        ),
        ("earthmesh_w_ngr", metadata.w_ngr),
    ] {
        validate_metadata_len(name, values, mesh.w_points.len())?;
    }
    validate_metadata_len(
        "earthmesh_m_lineage",
        metadata.m_lineage,
        mesh.m_points.len(),
    )?;
    validate_metadata_len(
        "earthmesh_w_lineage",
        metadata.w_lineage,
        mesh.w_points.len(),
    )?;
    let output = output.as_ref();
    crate::ensure_parent_dir(output)?;

    let dimc = unstructured_dimc(mesh);
    let mut file = crate::create_netcdf(output).map_err(netcdf_to_io_error)?;
    file.add_dimension("sjx_points", mesh.m_points.len())
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("lbx_points", mesh.w_points.len())
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("dimb", 3).map_err(netcdf_to_io_error)?;
    file.add_dimension("dimc", dimc)
        .map_err(netcdf_to_io_error)?;

    write_f64_points_chunked(&mut file, "GLONM", "sjx_points", &mesh.m_points, lon_values)?;
    write_f64_points_chunked(&mut file, "GLATM", "sjx_points", &mesh.m_points, lat_values)?;
    write_f64_points_chunked(&mut file, "GLONW", "lbx_points", &mesh.w_points, lon_values)?;
    write_f64_points_chunked(&mut file, "GLATW", "lbx_points", &mesh.w_points, lat_values)?;
    {
        let mut var = file
            .add_variable::<i32>("itab_m%iw", &["sjx_points", "dimb"])
            .map_err(netcdf_to_io_error)?;
        if !mesh.m_to_w.is_empty() {
            enable_nofill(&mut var);
        }
        for start in (0..mesh.m_to_w.len()).step_by(WRITE_CHUNK_ROWS) {
            let end = (start + WRITE_CHUNK_ROWS).min(mesh.m_to_w.len());
            var.put_values(&flatten_m_to_w(&mesh.m_to_w[start..end]), (start..end, ..))
                .map_err(netcdf_to_io_error)?;
        }
    }
    {
        let mut var = file
            .add_variable::<i32>("itab_w%im", &["lbx_points", "dimc"])
            .map_err(netcdf_to_io_error)?;
        if dimc > 0 {
            if !mesh.w_to_m.is_empty() {
                enable_nofill(&mut var);
            }
            for start in (0..mesh.w_to_m.len()).step_by(WRITE_CHUNK_ROWS) {
                let end = (start + WRITE_CHUNK_ROWS).min(mesh.w_to_m.len());
                var.put_values(
                    &flatten_w_to_m(&mesh.w_to_m[start..end], dimc),
                    (start..end, ..),
                )
                .map_err(netcdf_to_io_error)?;
            }
        }
    }
    {
        let mut var = file
            .add_variable::<i32>("n_ngrwm", &["lbx_points"])
            .map_err(netcdf_to_io_error)?;
        if !mesh.n_w_to_m.is_empty() {
            enable_nofill(&mut var);
        }
        var.put_values(&mesh.n_w_to_m, ..)
            .map_err(netcdf_to_io_error)?;
    }
    for (name, dimension, values) in [
        (
            "earthmesh_m_refine_level",
            "sjx_points",
            metadata.m_refine_level,
        ),
        (
            "earthmesh_m_refine_level_orig",
            "sjx_points",
            metadata.m_refine_level_orig,
        ),
        ("earthmesh_m_ngr", "sjx_points", metadata.m_ngr),
        (
            "earthmesh_w_refine_level",
            "lbx_points",
            metadata.w_refine_level,
        ),
        (
            "earthmesh_w_refine_level_orig",
            "lbx_points",
            metadata.w_refine_level_orig,
        ),
        ("earthmesh_w_ngr", "lbx_points", metadata.w_ngr),
    ] {
        if let Some(values) = values {
            let mut var = file
                .add_variable::<i32>(name, &[dimension])
                .map_err(netcdf_to_io_error)?;
            if !values.is_empty() {
                enable_nofill(&mut var);
            }
            var.put_values(values, ..).map_err(netcdf_to_io_error)?;
        }
    }
    for (name, dimension, values) in [
        ("earthmesh_m_lineage", "sjx_points", metadata.m_lineage),
        ("earthmesh_w_lineage", "lbx_points", metadata.w_lineage),
    ] {
        if let Some(values) = values {
            let mut var = file
                .add_variable::<i64>(name, &[dimension])
                .map_err(netcdf_to_io_error)?;
            if !values.is_empty() {
                enable_nofill(&mut var);
            }
            var.put_values(values, ..).map_err(netcdf_to_io_error)?;
        }
    }

    if let Some(context) = metadata.mpas {
        context.write(&mut file)?;
    }
    if let Some(context) = metadata.hfield {
        context.write(&mut file)?;
    }
    if let Some(sites) = metadata.open_boundary {
        sites.write(&mut file)?;
    }
    file.close().map_err(netcdf_to_io_error)?;
    Ok(UnstructuredMeshWriteReport {
        output: output.to_path_buf(),
        sjx_points: mesh.m_points.len(),
        lbx_points: mesh.w_points.len(),
        dimc,
    })
}

fn validate_metadata_len<T>(name: &str, levels: Option<&[T]>, expected: usize) -> io::Result<()> {
    let Some(levels) = levels else {
        return Ok(());
    };
    if levels.len() == expected {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        format!("{name} length {} must equal {expected}", levels.len()),
    ))
}
