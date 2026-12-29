use std::io;
use std::path::{Path, PathBuf};

use earthmesh_project::MpasNetcdfFormat;

use crate::mesh_conversion_support::{enable_nofill, put_f64_1d};
use crate::{flatten_i32_rows, netcdf_to_io_error, validate_mpas_simple_mesh};

/// Rust data shape written by `MOD_file_preprocess.F90:MPAS_Mesh_Simple_Save`.
#[derive(Debug, Clone, PartialEq)]
pub struct MpasSimpleMesh {
    pub x_cell: Vec<f64>,
    pub y_cell: Vec<f64>,
    pub z_cell: Vec<f64>,
    pub x_vertex: Vec<f64>,
    pub y_vertex: Vec<f64>,
    pub z_vertex: Vec<f64>,
    pub cells_on_vertex: Vec<Vec<i32>>,
    pub mesh_density: Vec<f64>,
}

/// Evidence report from writing `MOD_file_preprocess.F90:MPAS_Mesh_Simple_Save` output.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MpasSimpleMeshWriteReport {
    pub output: PathBuf,
    pub n_cells: usize,
    pub n_vertices: usize,
}

/// Write the simple MPAS mesh schema produced by
/// `MOD_file_preprocess.F90:MPAS_Mesh_Simple_Save` as NetCDF-4.
pub fn write_mpas_simple_mesh_netcdf(
    output: impl AsRef<Path>,
    mesh: &MpasSimpleMesh,
) -> io::Result<MpasSimpleMeshWriteReport> {
    write_mpas_simple_mesh_netcdf_with_format(output, mesh, MpasNetcdfFormat::Netcdf4)
}

/// Write the simple MPAS mesh schema in the requested NetCDF container format.
pub fn write_mpas_simple_mesh_netcdf_with_format(
    output: impl AsRef<Path>,
    mesh: &MpasSimpleMesh,
    container: MpasNetcdfFormat,
) -> io::Result<MpasSimpleMeshWriteReport> {
    write_mpas_simple_mesh_netcdf_with_format_and_provenance(output, mesh, container, None)
}

pub(crate) fn write_mpas_simple_mesh_netcdf_with_format_and_provenance(
    output: impl AsRef<Path>,
    mesh: &MpasSimpleMesh,
    container: MpasNetcdfFormat,
    provenance: Option<&crate::mpas_gridfile_context::MpasGridfileContext>,
) -> io::Result<MpasSimpleMeshWriteReport> {
    validate_mpas_simple_mesh(mesh)?;
    let output = output.as_ref();
    crate::ensure_parent_dir(output)?;

    let n_cells = mesh.x_cell.len() - 1;
    let n_vertices = mesh.x_vertex.len() - 1;
    let has_cells = n_cells > 0;
    let has_vertices = n_vertices > 0;

    let options = crate::mpas_full_writer::mpas_netcdf_create_options(container);
    let mut file =
        crate::create_netcdf_with_options(output, options).map_err(netcdf_to_io_error)?;
    file.add_dimension("nCells", n_cells)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("nVertices", n_vertices)
        .map_err(netcdf_to_io_error)?;
    file.add_dimension("vertexDegree", 3)
        .map_err(netcdf_to_io_error)?;

    // Define every variable and attribute up front so CDF-5 stays strictly in
    // define mode until `enddef()` is called.
    for name in ["xCell", "yCell", "zCell"] {
        let mut var = file
            .add_variable::<f64>(name, &["nCells"])
            .map_err(netcdf_to_io_error)?;
        if has_cells {
            enable_nofill(&mut var);
        }
    }
    for name in ["xVertex", "yVertex", "zVertex"] {
        let mut var = file
            .add_variable::<f64>(name, &["nVertices"])
            .map_err(netcdf_to_io_error)?;
        if has_vertices {
            enable_nofill(&mut var);
        }
    }
    {
        let mut var = file
            .add_variable::<i32>("cellsOnVertex", &["nVertices", "vertexDegree"])
            .map_err(netcdf_to_io_error)?;
        if has_vertices {
            enable_nofill(&mut var);
        }
        var.put_attribute("units", "-")
            .map_err(netcdf_to_io_error)?;
        var.put_attribute("long_name", "IDs of the cells that meet at a vertex")
            .map_err(netcdf_to_io_error)?;
    }
    {
        let mut var = file
            .add_variable::<f64>("meshDensity", &["nCells"])
            .map_err(netcdf_to_io_error)?;
        if has_cells {
            enable_nofill(&mut var);
        }
    }

    file.add_attribute("on_a_sphere", "YES")
        .map_err(netcdf_to_io_error)?;
    file.add_attribute("sphere_radius", 1.0_f64)
        .map_err(netcdf_to_io_error)?;
    if let Some(ctx) = provenance {
        ctx.write_delivery_provenance_to_open_file(&mut file)?;
    }
    if container == MpasNetcdfFormat::Cdf5 {
        file.enddef().map_err(netcdf_to_io_error)?;
    }

    for (name, values) in [
        ("xCell", &mesh.x_cell[1..]),
        ("yCell", &mesh.y_cell[1..]),
        ("zCell", &mesh.z_cell[1..]),
        ("xVertex", &mesh.x_vertex[1..]),
        ("yVertex", &mesh.y_vertex[1..]),
        ("zVertex", &mesh.z_vertex[1..]),
        ("meshDensity", &mesh.mesh_density[1..]),
    ] {
        let mut var = file.variable_mut(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing pre-defined MPAS-Simple NetCDF variable {name}"),
            )
        })?;
        put_f64_1d(&mut var, values)?;
    }
    {
        let mut var = file.variable_mut("cellsOnVertex").ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing pre-defined MPAS-Simple NetCDF variable cellsOnVertex",
            )
        })?;
        let rows = &mesh.cells_on_vertex[1..];
        if !rows.is_empty() {
            var.put_values(&flatten_i32_rows(rows), (.., ..))
                .map_err(netcdf_to_io_error)?;
        }
    }

    file.close().map_err(netcdf_to_io_error)?;

    Ok(MpasSimpleMeshWriteReport {
        output: output.to_path_buf(),
        n_cells,
        n_vertices,
    })
}
