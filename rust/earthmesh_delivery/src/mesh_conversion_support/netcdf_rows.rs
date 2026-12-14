use rayon::prelude::*;
use std::io;

use crate::netcdf_to_io_error;

pub(crate) const NETCDF_WRITE_CHUNK_ROWS: usize = 262_144;
pub(crate) const NETCDF_WRITE_1D_CHUNK_ROWS: usize = 8_388_608;
const NETCDF_TARGET_CHUNK_BYTES: usize = 64 * 1024 * 1024;

pub(crate) fn enable_nofill(var: &mut netcdf::VariableMut<'_>) {
    // SAFETY: Callers write every element of `var` immediately after enabling NOFILL and before
    // any read or file close; ignoring errors keeps classic NetCDF paths working.
    let _ = unsafe { var.set_nofill() };
}

pub(crate) fn put_i8_1d(var: &mut netcdf::VariableMut<'_>, values: &[i8]) -> io::Result<()> {
    if values.is_empty() {
        return Ok(());
    }
    for start in (0..values.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(values.len());
        var.put_values(&values[start..end], start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_i32_1d(var: &mut netcdf::VariableMut<'_>, values: &[i32]) -> io::Result<()> {
    if values.is_empty() {
        return Ok(());
    }
    for start in (0..values.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(values.len());
        var.put_values(&values[start..end], start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_i64_1d_chunked(
    var: &mut netcdf::VariableMut<'_>,
    values: &[i64],
    chunk_rows: usize,
) -> io::Result<()> {
    if values.is_empty() {
        return Ok(());
    }
    for start in (0..values.len()).step_by(chunk_rows.max(1)) {
        let end = (start + chunk_rows.max(1)).min(values.len());
        var.put_values(&values[start..end], start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_i64_1d(var: &mut netcdf::VariableMut<'_>, values: &[i64]) -> io::Result<()> {
    put_i64_1d_chunked(var, values, NETCDF_WRITE_1D_CHUNK_ROWS)
}

pub(crate) fn put_f64_1d(var: &mut netcdf::VariableMut<'_>, values: &[f64]) -> io::Result<()> {
    if values.is_empty() {
        return Ok(());
    }
    for start in (0..values.len()).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(values.len());
        var.put_values(&values[start..end], start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_one_to_n_i32_chunked(
    var: &mut netcdf::VariableMut<'_>,
    n: usize,
) -> io::Result<()> {
    if n == 0 {
        return Ok(());
    }
    let mut buf = Vec::with_capacity(NETCDF_WRITE_1D_CHUNK_ROWS.min(n));
    for start in (0..n).step_by(NETCDF_WRITE_1D_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_1D_CHUNK_ROWS).min(n);
        buf.clear();
        buf.extend((start + 1..=end).map(|value| value as i32));
        var.put_values(&buf, start..end)
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_i32_fixed_rows<const W: usize>(
    var: &mut netcdf::VariableMut<'_>,
    rows: &[[i32; W]],
) -> io::Result<()> {
    if rows.is_empty() || W == 0 {
        return Ok(());
    }
    let chunk_rows = (NETCDF_TARGET_CHUNK_BYTES / (W * std::mem::size_of::<i32>())).max(1);
    for start in (0..rows.len()).step_by(chunk_rows) {
        let end = (start + chunk_rows).min(rows.len());
        var.put_values(rows[start..end].as_flattened(), (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub(crate) fn put_f64_fixed_rows<const W: usize>(
    var: &mut netcdf::VariableMut<'_>,
    rows: &[[f64; W]],
) -> io::Result<()> {
    if rows.is_empty() || W == 0 {
        return Ok(());
    }
    let chunk_rows = (NETCDF_TARGET_CHUNK_BYTES / (W * std::mem::size_of::<f64>())).max(1);
    for start in (0..rows.len()).step_by(chunk_rows) {
        let end = (start + chunk_rows).min(rows.len());
        var.put_values(rows[start..end].as_flattened(), (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub fn f64_matrix_width(name: &str, rows: &[Vec<f64>]) -> io::Result<usize> {
    let width = rows.first().map(Vec::len).unwrap_or(0);
    if rows.par_iter().any(|row| row.len() != width) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{name} rows must have uniform width"),
        ));
    }
    Ok(width)
}

pub fn matrix_width<T: Sync>(name: &str, rows: &[Vec<T>]) -> io::Result<usize> {
    let width = rows.first().map(Vec::len).unwrap_or(0);
    if rows.par_iter().any(|row| row.len() != width) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{name} rows must have uniform width"),
        ));
    }
    Ok(width)
}

pub fn flatten_i32_rows(rows: &[Vec<i32>]) -> Vec<i32> {
    rows.iter().flat_map(|row| row.iter().copied()).collect()
}

pub fn write_i32_1d(
    file: &mut netcdf::FileMut,
    name: &str,
    dim: &str,
    values: &[i32],
) -> io::Result<()> {
    let mut var = file
        .add_variable::<i32>(name, &[dim])
        .map_err(netcdf_to_io_error)?;
    if !values.is_empty() {
        enable_nofill(&mut var);
    }
    put_i32_1d(&mut var, values)
}

pub fn write_i32_matrix_rows(
    file: &mut netcdf::FileMut,
    name: &str,
    dims: &[&str],
    rows: &[Vec<i32>],
) -> io::Result<()> {
    let mut var = file
        .add_variable::<i32>(name, dims)
        .map_err(netcdf_to_io_error)?;
    if rows.is_empty() {
        return Ok(());
    }
    let width = matrix_width(name, rows)?;
    if width == 0 {
        return Ok(());
    }
    enable_nofill(&mut var);
    let mut buf = Vec::with_capacity(NETCDF_WRITE_CHUNK_ROWS.min(rows.len()) * width);
    for start in (0..rows.len()).step_by(NETCDF_WRITE_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_CHUNK_ROWS).min(rows.len());
        buf.clear();
        for row in &rows[start..end] {
            buf.extend_from_slice(row);
        }
        var.put_values(&buf, (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub fn write_i32_pair_rows(
    file: &mut netcdf::FileMut,
    name: &str,
    dims: &[&str],
    rows: &[[i32; 2]],
) -> io::Result<()> {
    let mut var = file
        .add_variable::<i32>(name, dims)
        .map_err(netcdf_to_io_error)?;
    if rows.is_empty() {
        return Ok(());
    }
    enable_nofill(&mut var);
    put_i32_fixed_rows(&mut var, rows)
}

pub fn write_f64_matrix_rows(
    file: &mut netcdf::FileMut,
    name: &str,
    dims: &[&str],
    rows: &[Vec<f64>],
) -> io::Result<()> {
    let mut var = file
        .add_variable::<f64>(name, dims)
        .map_err(netcdf_to_io_error)?;
    if rows.is_empty() {
        return Ok(());
    }
    let width = f64_matrix_width(name, rows)?;
    if width == 0 {
        return Ok(());
    }
    enable_nofill(&mut var);
    let mut buf = Vec::with_capacity(NETCDF_WRITE_CHUNK_ROWS.min(rows.len()) * width);
    for start in (0..rows.len()).step_by(NETCDF_WRITE_CHUNK_ROWS) {
        let end = (start + NETCDF_WRITE_CHUNK_ROWS).min(rows.len());
        buf.clear();
        for row in &rows[start..end] {
            buf.extend_from_slice(row);
        }
        var.put_values(&buf, (start..end, ..))
            .map_err(netcdf_to_io_error)?;
    }
    Ok(())
}

pub fn one_to_n_i32(n: usize, name: &str) -> io::Result<Vec<i32>> {
    (1..=n)
        .into_par_iter()
        .map(|value| usize_to_i32(name, value))
        .collect()
}

pub(crate) fn write_one_to_n_i32_chunked(
    file: &mut netcdf::FileMut,
    name: &str,
    dim: &str,
    n: usize,
) -> io::Result<()> {
    usize_to_i32(name, n)?;
    let mut var = file
        .add_variable::<i32>(name, &[dim])
        .map_err(netcdf_to_io_error)?;
    if n == 0 {
        return Ok(());
    }
    enable_nofill(&mut var);
    put_one_to_n_i32_chunked(&mut var, n)
}

pub fn write_f64_1d(
    file: &mut netcdf::FileMut,
    name: &str,
    dim: &str,
    values: &[f64],
) -> io::Result<()> {
    let mut var = file
        .add_variable::<f64>(name, &[dim])
        .map_err(netcdf_to_io_error)?;
    if !values.is_empty() {
        enable_nofill(&mut var);
    }
    put_f64_1d(&mut var, values)
}

pub fn i32_matrix_from_flat(
    name: &str,
    values: Vec<i32>,
    rows: usize,
    width: usize,
) -> io::Result<Vec<Vec<i32>>> {
    let expected = rows.checked_mul(width).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} dimensions {rows}x{width} overflow"),
        )
    })?;
    if values.len() != expected {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{name} contains {} values, expected {expected}",
                values.len()
            ),
        ));
    }
    Ok(rows_from_flat_i32(&values, width))
}

pub fn rows_from_flat_i32(values: &[i32], width: usize) -> Vec<Vec<i32>> {
    if width == 0 {
        return Vec::new();
    }
    values
        .par_chunks_exact(width)
        .map(|row| row.to_vec())
        .collect()
}

pub fn usize_values_to_i32(name: &str, values: &[usize]) -> io::Result<Vec<i32>> {
    values
        .par_iter()
        .map(|&value| usize_to_i32(name, value))
        .collect()
}

pub fn usize_to_i32(name: &str, value: usize) -> io::Result<i32> {
    i32::try_from(value).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{name} contains value {value} that does not fit NetCDF INT"),
        )
    })
}
