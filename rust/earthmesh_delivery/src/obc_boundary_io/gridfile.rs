use std::{io, path::Path};

use crate::{netcdf_to_io_error, open_netcdf};

const OBC_ATTRIBUTE: &str = "earthmesh_fvcom_obc_order";
const BOUNDARY_SNAPPED_ATTRIBUTE: &str = "earthmesh_boundary_wall_snapped";
const BOUNDARY_SNAPPED_W_ROWS_ATTRIBUTE: &str = "earthmesh_boundary_wall_snapped_w_rows";
// Earlier writers stored the whole candidate set under the same rows attribute.
const BOUNDARY_ROWS_EXACT: &str = "earthmesh_boundary_wall_snapped_rows_exact";
const BOUNDARY_FLIPPED_EDGES_ATTRIBUTE: &str = "earthmesh_boundary_wall_flipped_edges";

/// Persist the same-run canonical OBC sequence in a newly produced gridfile.
/// An existing zero-length integer attribute is distinct from absent metadata.
pub fn write_gridfile_obc_order(gridfile: &Path, order: &[usize]) -> io::Result<()> {
    let values = order
        .iter()
        .map(|&id| {
            i32::try_from(id)
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "FVCOM OBC id exceeds i32"))
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut file = netcdf::append(gridfile).map_err(netcdf_to_io_error)?;
    file.add_attribute(OBC_ATTRIBUTE, values)
        .map_err(netcdf_to_io_error)?;
    file.close().map_err(netcdf_to_io_error)
}

/// Read boundary context owned by this gridfile, never a neighboring run's sidecar.
pub fn read_gridfile_obc_order(gridfile: &Path) -> io::Result<Option<Vec<usize>>> {
    let file = open_netcdf(gridfile).map_err(netcdf_to_io_error)?;
    let Some(attribute) = file.attribute(OBC_ATTRIBUTE) else {
        return Ok(None);
    };
    let values = match attribute.value().map_err(netcdf_to_io_error)? {
        netcdf::AttributeValue::Ints(values) => values,
        netcdf::AttributeValue::Int(value) => vec![value],
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FVCOM OBC context must be an integer attribute",
            ))
        }
    };
    values
        .into_iter()
        .map(|id| {
            usize::try_from(id).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "FVCOM OBC context contains a negative id",
                )
            })
        })
        .collect::<io::Result<Vec<_>>>()
        .map(Some)
}

/// Record whether outer boundary vertices of a clipped regional TRI mesh were
/// snapped onto the domain boundary, enabling two-tier triangle angle auditing.
pub fn write_gridfile_boundary_wall_snapped(gridfile: &Path, snapped: bool) -> io::Result<()> {
    let mut file = netcdf::append(gridfile).map_err(netcdf_to_io_error)?;
    file.add_attribute(BOUNDARY_SNAPPED_ATTRIBUTE, i32::from(snapped))
        .map_err(netcdf_to_io_error)?;
    file.close().map_err(netcdf_to_io_error)
}

/// Read whether outer boundary vertices of this gridfile were wall-snapped.
/// Returns `Ok(false)` when the attribute is absent.
pub fn read_gridfile_boundary_wall_snapped(gridfile: &Path) -> io::Result<bool> {
    let file = open_netcdf(gridfile).map_err(netcdf_to_io_error)?;
    read_wall_snapped(&file)
}

fn read_wall_snapped(file: &netcdf::File) -> io::Result<bool> {
    let Some(attribute) = file.attribute(BOUNDARY_SNAPPED_ATTRIBUTE) else {
        return Ok(false);
    };
    match attribute.value().map_err(netcdf_to_io_error)? {
        netcdf::AttributeValue::Int(value) => Ok(value != 0),
        netcdf::AttributeValue::Ints(values) => Ok(values.first().copied().unwrap_or(0) != 0),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "boundary wall snapped attribute must be an integer",
        )),
    }
}

/// Persist the exact 0-based `w_points` row indices whose outer-wall vertices
/// were actually snapped onto the regional domain boundary.
pub fn write_gridfile_boundary_wall_snapped_w_rows(
    gridfile: &Path,
    w_rows: &[usize],
) -> io::Result<()> {
    let values = w_rows
        .iter()
        .map(|&row| {
            i32::try_from(row).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "boundary snapped W row exceeds i32",
                )
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut file = netcdf::append(gridfile).map_err(netcdf_to_io_error)?;
    file.add_attribute(BOUNDARY_SNAPPED_W_ROWS_ATTRIBUTE, values)
        .map_err(netcdf_to_io_error)?;
    file.add_attribute(BOUNDARY_ROWS_EXACT, 1_i32)
        .map_err(netcdf_to_io_error)?;
    file.close().map_err(netcdf_to_io_error)
}

/// Read the exact 0-based `w_points` row indices flagged as outer-wall snapped.
/// Returns `Ok(None)` when the attribute is absent.
pub fn read_gridfile_boundary_wall_snapped_w_rows(
    gridfile: &Path,
) -> io::Result<Option<Vec<usize>>> {
    let file = open_netcdf(gridfile).map_err(netcdf_to_io_error)?;
    read_wall_rows(&file)
}

/// Automatic angle exemptions require verified final rows. A legacy flag or
/// legacy candidate list alone cannot demonstrate that a vertex reached the wall.
pub fn read_gridfile_boundary_wall_mask(
    gridfile: &Path,
    vertex_count: usize,
) -> io::Result<Option<Vec<bool>>> {
    let file = open_netcdf(gridfile).map_err(netcdf_to_io_error)?;
    if !read_wall_snapped(&file)? {
        return Ok(None);
    }
    let Some(exact) = file.attribute(BOUNDARY_ROWS_EXACT) else {
        eprintln!("earthmesh_cli: legacy boundary snap metadata, using strict triangle angles");
        return Ok(None);
    };
    if !matches!(
        exact.value().map_err(netcdf_to_io_error)?,
        netcdf::AttributeValue::Int(1)
    ) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid exact boundary row marker",
        ));
    }
    let rows = read_wall_rows(&file)?
        .filter(|rows| !rows.is_empty())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing exact boundary wall rows",
            )
        })?;
    let mut mask = vec![false; vertex_count];
    for row in rows {
        let slot = mask.get_mut(row).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "boundary wall row exceeds vertex count",
            )
        })?;
        *slot = true;
    }
    Ok(Some(mask))
}

fn read_wall_rows(file: &netcdf::File) -> io::Result<Option<Vec<usize>>> {
    let Some(attribute) = file.attribute(BOUNDARY_SNAPPED_W_ROWS_ATTRIBUTE) else {
        return Ok(None);
    };
    let values = match attribute.value().map_err(netcdf_to_io_error)? {
        netcdf::AttributeValue::Ints(values) => values,
        netcdf::AttributeValue::Int(value) => vec![value],
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "boundary wall snapped w_rows attribute must be an integer array",
            ))
        }
    };
    values
        .into_iter()
        .map(|row| {
            usize::try_from(row).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "boundary wall snapped w_rows contains a negative row index",
                )
            })
        })
        .collect::<io::Result<Vec<_>>>()
        .map(Some)
}

/// Record how many 2-2 edge flips boundary snapping committed on this gridfile.
pub fn write_gridfile_boundary_wall_flipped_edges(
    gridfile: &Path,
    flipped_edges: usize,
) -> io::Result<()> {
    let value = i32::try_from(flipped_edges).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "boundary snapped flipped edge count exceeds i32",
        )
    })?;
    let mut file = netcdf::append(gridfile).map_err(netcdf_to_io_error)?;
    file.add_attribute(BOUNDARY_FLIPPED_EDGES_ATTRIBUTE, value)
        .map_err(netcdf_to_io_error)?;
    file.close().map_err(netcdf_to_io_error)
}

/// Read how many 2-2 edge flips boundary snapping committed on this gridfile.
/// Returns `Ok(0)` when the attribute is absent.
pub fn read_gridfile_boundary_wall_flipped_edges(gridfile: &Path) -> io::Result<usize> {
    let file = open_netcdf(gridfile).map_err(netcdf_to_io_error)?;
    let Some(attribute) = file.attribute(BOUNDARY_FLIPPED_EDGES_ATTRIBUTE) else {
        return Ok(0);
    };
    let value = match attribute.value().map_err(netcdf_to_io_error)? {
        netcdf::AttributeValue::Int(value) => value,
        netcdf::AttributeValue::Ints(values) => values.first().copied().unwrap_or(0),
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "boundary wall flipped edges attribute must be an integer",
            ))
        }
    };
    usize::try_from(value).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "boundary wall flipped edges attribute must be non-negative",
        )
    })
}
