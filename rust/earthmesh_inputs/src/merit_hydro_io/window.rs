use std::io;
use std::path::Path;

use super::types::MeritHydroWindowReport;
use crate::area_judge_threshold_inputs::{numeric_missing_values, NetcdfPacking};
use crate::{required_values_f64_any, MeritLonLatBbox};

#[derive(Clone, Copy)]
struct AxisWindow {
    start: usize,
    count: usize,
    stride: isize,
}

#[derive(Clone, Copy)]
enum MatrixOrder {
    LonLat,
    LatLon,
}

/// Read a MERIT-Hydro NetCDF tile into a bbox-selected, lon-major Rust window.
pub fn read_merit_hydro_window(
    tile_path: impl AsRef<Path>,
    bbox: MeritLonLatBbox,
    stride: usize,
) -> io::Result<MeritHydroWindowReport> {
    if stride == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "MERIT-Hydro stride must be positive",
        ));
    }
    let sampling_stride = stride;
    let stride = isize::try_from(stride).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "MERIT-Hydro stride exceeds the NetCDF index range",
        )
    })?;
    let tile = tile_path.as_ref().to_path_buf();
    let file = crate::open_netcdf(&tile).map_err(crate::netcdf_to_io_error)?;
    let lon_all = required_values_f64_any(&file, "longitude")?;
    let lat_all = required_values_f64_any(&file, "latitude")?;
    let lon_window = axis_window(&lon_all, bbox.west, bbox.east, stride)?;
    let lat_window = axis_window(&lat_all, bbox.south, bbox.north, stride)?;
    let (lon_window, lat_window) = match (lon_window, lat_window) {
        (Some(lon), Some(lat)) => (lon, lat),
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("bbox does not overlap MERIT-Hydro tile {}", tile.display()),
            ));
        }
    };

    // Read only the selected hyperslab. A production MERIT tile is large enough that
    // materialising all five full-tile matrices here can exhaust process memory.
    let dir = read_i32_window(
        &file,
        "dir",
        lon_all.len(),
        lat_all.len(),
        lon_window,
        lat_window,
    )?;
    let upa_km2 = read_f64_window(
        &file,
        "upa",
        lon_all.len(),
        lat_all.len(),
        lon_window,
        lat_window,
    )?;
    let elv_m = read_f64_window(
        &file,
        "elv",
        lon_all.len(),
        lat_all.len(),
        lon_window,
        lat_window,
    )?;
    let width_m = read_f64_window(
        &file,
        "wth",
        lon_all.len(),
        lat_all.len(),
        lon_window,
        lat_window,
    )?;
    let landtype_igbp = read_i32_window(
        &file,
        "landtype_igbp",
        lon_all.len(),
        lat_all.len(),
        lon_window,
        lat_window,
    )?;

    let tile_name = tile
        .file_name()
        .map(|name| name.to_string_lossy().to_string())
        .unwrap_or_else(|| tile.display().to_string());
    Ok(MeritHydroWindowReport {
        tile,
        tile_name,
        lon: selected_axis_values(&lon_all, lon_window),
        lat: selected_axis_values(&lat_all, lat_window),
        width: lon_window.count,
        height: lat_window.count,
        sampling_stride,
        dir,
        upa_km2,
        elv_m,
        width_m,
        landtype_igbp,
    })
}

fn axis_window(
    values: &[f64],
    low: f64,
    high: f64,
    stride: isize,
) -> io::Result<Option<AxisWindow>> {
    let matching = values
        .iter()
        .enumerate()
        .filter_map(|(index, value)| {
            (value.is_finite() && *value >= low && *value <= high).then_some(index)
        })
        .collect::<Vec<_>>();
    if matching.is_empty() {
        return Ok(None);
    }
    if matching.windows(2).any(|pair| pair[1] != pair[0] + 1) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "MERIT-Hydro coordinate selection is not a contiguous NetCDF window",
        ));
    }
    let count = matching.len().div_ceil(stride as usize);
    Ok(Some(AxisWindow {
        start: matching[0],
        count,
        stride,
    }))
}

fn selected_axis_values(values: &[f64], window: AxisWindow) -> Vec<f64> {
    (0..window.count)
        .map(|offset| values[window.start + offset * window.stride as usize])
        .collect()
}

fn read_f64_window(
    file: &netcdf::File,
    name: &str,
    lon_len: usize,
    lat_len: usize,
    lon: AxisWindow,
    lat: AxisWindow,
) -> io::Result<Vec<f64>> {
    let variable = required_variable(file, name)?;
    let order = matrix_order(name, variable.dimensions(), lon_len, lat_len)?;
    let (start, count, stride) = hyperslab(order, lon, lat);
    let values = if let Ok(values) = variable.get_values::<f64, _>((start, count, stride)) {
        values
    } else if let Ok(values) = variable.get_values::<f32, _>((start, count, stride)) {
        values.into_iter().map(f64::from).collect()
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} variable must be readable as f64 or f32"),
        ));
    };
    let missing = numeric_missing_values(&variable)?;
    let packing = NetcdfPacking::from_variable(&variable)?;
    normalize_window(
        values
            .into_iter()
            .map(|value| clean_and_unpack_merit_value(value, &missing, packing))
            .collect(),
        order,
        lon.count,
        lat.count,
        name,
    )
}

fn read_i32_window(
    file: &netcdf::File,
    name: &str,
    lon_len: usize,
    lat_len: usize,
    lon: AxisWindow,
    lat: AxisWindow,
) -> io::Result<Vec<i32>> {
    let variable = required_variable(file, name)?;
    let order = matrix_order(name, variable.dimensions(), lon_len, lat_len)?;
    let (start, count, stride) = hyperslab(order, lon, lat);
    let values = if let Ok(values) = variable.get_values::<i32, _>((start, count, stride)) {
        values
    } else if let Ok(values) = variable.get_values::<i16, _>((start, count, stride)) {
        values.into_iter().map(i32::from).collect()
    } else if let Ok(values) = variable.get_values::<i8, _>((start, count, stride)) {
        values.into_iter().map(i32::from).collect()
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} variable must be readable as i32, i16, or i8"),
        ));
    };
    let missing = numeric_missing_values(&variable)?;
    normalize_window(
        values
            .into_iter()
            .map(|value| {
                if missing.contains(&f64::from(value)) {
                    i32::MIN
                } else {
                    value
                }
            })
            .collect(),
        order,
        lon.count,
        lat.count,
        name,
    )
}

fn required_variable<'a>(file: &'a netcdf::File, name: &str) -> io::Result<netcdf::Variable<'a>> {
    file.variable(name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing {name} variable"),
        )
    })
}

fn matrix_order(
    name: &str,
    dimensions: &[netcdf::Dimension<'_>],
    lon_len: usize,
    lat_len: usize,
) -> io::Result<MatrixOrder> {
    if dimensions.len() != 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} must be 2-D"),
        ));
    }
    let names = dimensions
        .iter()
        .map(|dimension| dimension.name())
        .collect::<Vec<_>>();
    let lengths = dimensions
        .iter()
        .map(|dimension| dimension.len())
        .collect::<Vec<_>>();
    let order = if is_lon_dim(&names[0]) && is_lat_dim(&names[1]) {
        (lengths == [lon_len, lat_len]).then_some(MatrixOrder::LonLat)
    } else if is_lat_dim(&names[0]) && is_lon_dim(&names[1]) {
        (lengths == [lat_len, lon_len]).then_some(MatrixOrder::LatLon)
    } else if lon_len != lat_len && lengths == [lon_len, lat_len] {
        Some(MatrixOrder::LonLat)
    } else if lon_len != lat_len && lengths == [lat_len, lon_len] {
        Some(MatrixOrder::LatLon)
    } else {
        None
    };
    order.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{name} dimensions {:?} with lengths {:?} do not match expected longitude x latitude",
                names, lengths
            ),
        )
    })
}

fn is_lon_dim(name: &str) -> bool {
    is_axis_dim(name, &["lon", "longitude", "nlon"], "x")
}

fn is_lat_dim(name: &str) -> bool {
    is_axis_dim(name, &["lat", "latitude", "nlat"], "y")
}

fn is_axis_dim(name: &str, aliases: &[&str], short_axis: &str) -> bool {
    let normalized = name.to_ascii_lowercase();
    normalized == short_axis
        || aliases.contains(&normalized.as_str())
        || normalized
            .split(|ch: char| !ch.is_ascii_alphanumeric())
            .any(|token| aliases.contains(&token))
}

fn hyperslab(
    order: MatrixOrder,
    lon: AxisWindow,
    lat: AxisWindow,
) -> ([usize; 2], [usize; 2], [isize; 2]) {
    match order {
        MatrixOrder::LonLat => (
            [lon.start, lat.start],
            [lon.count, lat.count],
            [lon.stride, lat.stride],
        ),
        MatrixOrder::LatLon => (
            [lat.start, lon.start],
            [lat.count, lon.count],
            [lat.stride, lon.stride],
        ),
    }
}

fn normalize_window<T: Copy + Default>(
    values: Vec<T>,
    order: MatrixOrder,
    width: usize,
    height: usize,
    name: &str,
) -> io::Result<Vec<T>> {
    let expected = width.checked_mul(height).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "MERIT-Hydro window size overflow",
        )
    })?;
    if values.len() != expected {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{name} hyperslab returned {} values; expected {expected}",
                values.len()
            ),
        ));
    }
    if matches!(order, MatrixOrder::LonLat) {
        return Ok(values);
    }
    let mut transposed = vec![T::default(); expected];
    for lat in 0..height {
        for lon in 0..width {
            transposed[lon * height + lat] = values[lat * width + lon];
        }
    }
    Ok(transposed)
}

fn clean_and_unpack_merit_value(raw: f64, missing: &[f64], packing: NetcdfPacking) -> f64 {
    if !raw.is_finite() || missing.contains(&raw) {
        return f64::NAN;
    }
    let unpacked = packing.unpack(raw);
    if !unpacked.is_finite() || unpacked <= -9990.0 {
        f64::NAN
    } else {
        unpacked
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_merit_values_are_unpacked_before_physical_fill_sentinel_check() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_merit_packed_fill_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        {
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", 2).unwrap();
            file.add_dimension("latitude", 2).unwrap();

            let mut lon = file
                .add_variable::<f64>("longitude", &["longitude"])
                .unwrap();
            lon.put_values(&[100.0, 101.0], ..).unwrap();

            let mut lat = file.add_variable::<f64>("latitude", &["latitude"]).unwrap();
            lat.put_values(&[20.0, 21.0], ..).unwrap();

            for (name, raw_values) in [
                ("dir", &[1_i32, 2, 4, 8][..]),
                ("landtype_igbp", &[1_i32, 1, 17, 17][..]),
            ] {
                let mut v = file
                    .add_variable::<i32>(name, &["longitude", "latitude"])
                    .unwrap();
                v.put_values(raw_values, (.., ..)).unwrap();
            }

            for name in ["upa", "wth"] {
                let mut v = file
                    .add_variable::<f64>(name, &["longitude", "latitude"])
                    .unwrap();
                v.put_values(&[1.0, 2.0, 3.0, 4.0], (.., ..)).unwrap();
            }

            // Raw -12000 * 0.01 + 200.0 = 80.0 m (must NOT trigger <= -9990 before unpack);
            // Raw -32768 matches _FillValue (must become NaN);
            // Raw 50000 -> 700.0 m;
            // Unpacked physical -9995.0 would need raw < -1_019_500, test via unscaled/extreme raw:
            // let's check both valid packed -12000 -> 80.0 and raw _FillValue -32768 -> NaN.
            let mut elv = file
                .add_variable::<i32>("elv", &["longitude", "latitude"])
                .unwrap();
            elv.put_attribute("scale_factor", 0.01_f64).unwrap();
            elv.put_attribute("add_offset", 200.0_f64).unwrap();
            elv.put_attribute("_FillValue", -32768_i32).unwrap();
            elv.put_values(&[-12000_i32, -32768, 5000, -1_200_000], (.., ..))
                .unwrap();
        }

        let report = read_merit_hydro_window(
            &path,
            MeritLonLatBbox {
                west: 99.5,
                east: 101.5,
                south: 19.5,
                north: 21.5,
            },
            1,
        )
        .expect("read packed MERIT window");
        assert!((report.elv_m[0] - 80.0).abs() < 1e-9);
        assert!(report.elv_m[1].is_nan(), "raw _FillValue must become NaN");
        assert!((report.elv_m[2] - 250.0).abs() < 1e-9);
        assert!(
            report.elv_m[3].is_nan(),
            "physical unpacked <= -9990.0 sentinel must become NaN"
        );
        let _ = std::fs::remove_file(path);
    }
}
