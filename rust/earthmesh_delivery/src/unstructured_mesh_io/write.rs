use std::io;
use std::path::Path;

use crate::mesh_conversion_support::{enable_nofill, put_i32_1d, put_i64_1d};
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
        put_i32_1d(&mut var, &mesh.n_w_to_m)?;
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
            put_i32_1d(&mut var, values)?;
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
            put_i64_1d(&mut var, values)?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mpas_gridfile_context::{read_mpas_gridfile_context, MpasGridfileContext};
    use crate::{
        open_netcdf, read_unstructured_mesh_netcdf, GridfileMetadataSlices, LonLatPoint,
        UnstructuredMesh,
    };

    #[test]
    fn chunked_metadata_and_mpas_context_roundtrip_exact() {
        let dir = std::env::temp_dir().join(format!(
            "earthmesh_chunked_meta_roundtrip_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("chunked_roundtrip.nc4");
        let mesh = UnstructuredMesh {
            m_points: vec![
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint { lon: 1.0, lat: 2.0 },
                LonLatPoint { lon: 3.0, lat: 4.0 },
            ],
            w_points: vec![
                LonLatPoint { lon: 0.0, lat: 0.0 },
                LonLatPoint {
                    lon: 10.0,
                    lat: 10.0,
                },
                LonLatPoint {
                    lon: 20.0,
                    lat: 20.0,
                },
            ],
            m_to_w: vec![[0, 0, 0], [1, 2, 3], [2, 3, 1]],
            w_to_m: vec![vec![0; 7], vec![1, 2, 3], vec![2, 3, 1]],
            n_w_to_m: vec![0, 3, 3],
        };
        let m_lvl = [0, 2, 1];
        let w_lvl = [0, 2, 1];
        let m_lin = [0_i64, 1_i64 << 40, (1_i64 << 40) + 7];
        let w_lin = [0_i64, 100_i64, 200_i64];
        let mpas = MpasGridfileContext::from_producer(
            &mesh,
            vec![10.0, 1.5, 3.0],
            4608,
            2,
            "test_chunked".into(),
        )
        .unwrap();

        write_unstructured_mesh_netcdf_with_metadata(
            &path,
            &mesh,
            GridfileMetadataSlices {
                m_refine_level: Some(&m_lvl),
                w_refine_level: Some(&w_lvl),
                m_lineage: Some(&m_lin),
                w_lineage: Some(&w_lin),
                mpas: Some(&mpas),
                ..Default::default()
            },
        )
        .unwrap();

        let reread = read_unstructured_mesh_netcdf(&path).unwrap();
        assert_eq!(reread, mesh);
        let reread_ctx = read_mpas_gridfile_context(&path).unwrap().unwrap();
        assert_eq!(reread_ctx.cellwidth_km, vec![10.0, 1.5, 3.0]);
        assert_eq!(reread_ctx.base_nxp, 4608);

        let file = open_netcdf(&path).unwrap();
        let got_m_lvl: Vec<i32> = file
            .variable("earthmesh_m_refine_level")
            .unwrap()
            .get_values(..)
            .unwrap();
        let got_m_lin: Vec<i64> = file
            .variable("earthmesh_m_lineage")
            .unwrap()
            .get_values(..)
            .unwrap();
        let got_w_lin: Vec<i64> = file
            .variable("earthmesh_w_lineage")
            .unwrap()
            .get_values(..)
            .unwrap();
        assert_eq!(got_m_lvl, m_lvl);
        assert_eq!(got_m_lin, m_lin);
        assert_eq!(got_w_lin, w_lin);
        drop(file);

        let chunk_path = dir.join("multi_chunk_i64.nc4");
        {
            let mut nc = crate::create_netcdf(&chunk_path).unwrap();
            nc.add_dimension("n", 5).unwrap();
            let mut var = nc.add_variable::<i64>("vals", &["n"]).unwrap();
            crate::mesh_conversion_support::put_i64_1d_chunked(
                &mut var,
                &[10_i64, -20, 1_i64 << 42, 42, 99],
                2,
            )
            .unwrap();
            nc.close().unwrap();
        }
        let nc = open_netcdf(&chunk_path).unwrap();
        let vals: Vec<i64> = nc.variable("vals").unwrap().get_values(..).unwrap();
        assert_eq!(vals, vec![10_i64, -20, 1_i64 << 42, 42, 99]);
        drop(nc);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
