use rayon::prelude::*;
use std::io;

fn zero_based_id(name: &str, value: usize) -> io::Result<i32> {
    if value == 0 {
        return Ok(0);
    }
    i32::try_from(value - 1).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{name} contains value {value} that does not fit NetCDF INT"),
        )
    })
}

pub fn zero_based_padded_rows(
    name: &str,
    rows: &[Vec<usize>],
    width: usize,
) -> io::Result<Vec<Vec<i32>>> {
    rows.par_iter()
        .enumerate()
        .map(|(row_idx, row)| {
            if row.len() > width {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("{name} row {row_idx} width {} exceeds {width}", row.len()),
                ));
            }
            let mut output = Vec::with_capacity(width);
            for &value in row {
                output.push(zero_based_id(name, value)?);
            }
            output.resize(width, 0);
            Ok(output)
        })
        .collect()
}

pub fn zero_based_triplet_rows(name: &str, rows: &[[usize; 3]]) -> io::Result<Vec<Vec<i32>>> {
    rows.par_iter()
        .map(|row| {
            let mut out = Vec::with_capacity(3);
            for &value in row {
                out.push(zero_based_id(name, value)?);
            }
            Ok(out)
        })
        .collect()
}

pub fn zero_based_pair_rows(name: &str, rows: &[[usize; 2]]) -> io::Result<Vec<[i32; 2]>> {
    rows.par_iter()
        .map(|row| Ok([zero_based_id(name, row[0])?, zero_based_id(name, row[1])?]))
        .collect()
}

pub fn pad_f64_rows(rows: &[Vec<f64>], width: usize) -> Vec<Vec<f64>> {
    rows.par_iter()
        .map(|row| {
            let mut output = row.clone();
            output.resize(width, 0.0);
            output
        })
        .collect()
}

pub fn pad_f64_rows_in_place(mut rows: Vec<Vec<f64>>, width: usize) -> Vec<Vec<f64>> {
    rows.par_iter_mut().for_each(|row| row.resize(width, 0.0));
    rows
}

pub(crate) fn zero_based_fixed_rows<const W: usize>(
    name: &str,
    rows: &[Vec<usize>],
) -> io::Result<Vec<[i32; W]>> {
    rows.par_iter()
        .enumerate()
        .map(|(row_idx, row)| {
            if row.len() > W {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("{name} row {row_idx} width {} exceeds {W}", row.len()),
                ));
            }
            let mut output = [0i32; W];
            for (slot, &value) in row.iter().enumerate() {
                output[slot] = zero_based_id(name, value)?;
            }
            Ok(output)
        })
        .collect()
}

pub(crate) fn zero_based_fixed_triplets(
    name: &str,
    rows: &[[usize; 3]],
) -> io::Result<Vec<[i32; 3]>> {
    rows.par_iter()
        .map(|row| {
            Ok([
                zero_based_id(name, row[0])?,
                zero_based_id(name, row[1])?,
                zero_based_id(name, row[2])?,
            ])
        })
        .collect()
}
