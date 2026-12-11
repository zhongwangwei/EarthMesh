use crate::area_judge_threshold_inputs::{
    canonical_to_file_lon_index, contiguous_index_runs, file_longitude_index_for_degrees,
    threshold_latitude_order, threshold_longitude_coordinates, LatitudeOrder,
};
use crate::build_global_source_axes_one_based;
use crate::build_v3_data_source_descriptor;
use crate::classify_area_judge_landtype_one_based;
use crate::first_existing_dimension_len;
use crate::netcdf_to_io_error;
use crate::required_values_i8_matrix;
use crate::AreaJudgeLandtypeClass;
use crate::LandtypeDataPreprocessReport;
use crate::LonLatPoint;
use crate::V3DataSourceKind;
use earthmesh_mesh::AreaJudgeSourceBounds;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::io;
use std::path::Path;

const MAX_DENSE_LANDTYPE_CELLS: usize = 16 * 1024 * 1024;

/// A longitude-major landtype hyperslab whose bounds retain Canonical global
/// one-based source indices.
fn landtype_variable_axes<'f>(
    file: &'f netcdf::File,
    nlons_source: usize,
    nlats_source: usize,
) -> io::Result<(netcdf::Variable<'f>, bool, LatitudeOrder, Option<Vec<f64>>)> {
    let variable = file
        .variable("landtype")
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing landtype variable"))?;
    let dimensions = variable.dimensions();
    if dimensions.len() != 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "landtype must be 2-D over longitude and latitude",
        ));
    }
    let dimension_names = dimensions
        .iter()
        .map(|dimension| dimension.name())
        .collect::<Vec<_>>();
    let dimension_lengths = dimensions
        .iter()
        .map(|dimension| dimension.len())
        .collect::<Vec<_>>();
    let lon_lat_order = if dimension_lengths == [nlons_source, nlats_source] {
        true
    } else if dimension_lengths == [nlats_source, nlons_source] {
        false
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "landtype dimensions {:?} with lengths {:?} do not match expected longitude x latitude",
                dimension_names, dimension_lengths
            ),
        ));
    };
    let lon_dim_name = &dimension_names[usize::from(!lon_lat_order)];
    let lat_dim_name = &dimension_names[usize::from(lon_lat_order)];
    let latitude_order = threshold_latitude_order(file, lat_dim_name, nlats_source)?;
    let longitudes = threshold_longitude_coordinates(file, lon_dim_name, nlons_source)?;
    Ok((variable, lon_lat_order, latitude_order, longitudes))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LandtypeWindow {
    pub bounds: AreaJudgeSourceBounds,
    pub nlons: usize,
    pub nlats: usize,
    pub values: Vec<i8>,
}

impl LandtypeWindow {
    pub fn value_at_global(&self, lon_index: usize, lat_index: usize) -> Option<i8> {
        if lon_index < self.bounds.minlon_source
            || lon_index > self.bounds.maxlon_source
            || lat_index < self.bounds.maxlat_source
            || lat_index > self.bounds.minlat_source
        {
            return None;
        }
        let lon_offset = lon_index - self.bounds.minlon_source;
        let lat_offset = lat_index - self.bounds.maxlat_source;
        self.values
            .get(lon_offset * self.nlats + lat_offset)
            .copied()
    }
}

/// Dense compatibility reader matching
/// `MOD_data_preprocess.F90:data_preprocess` one-based arrays.
///
/// Production-resolution global sources must use
/// [`read_landtype_bbox_window_one_based`] or point sampling instead. This
/// function rejects rasters whose dense `Vec<Vec<i32>>` representation could
/// exhaust process memory.
pub fn read_landtype_data_preprocess_one_based(
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
) -> io::Result<LandtypeDataPreprocessReport> {
    if gridnum_perdegree == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "gridnum_perdegree must be positive for data_preprocess",
        ));
    }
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
    let dense_cells = nlons_source.checked_mul(nlats_source).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "landtype dense source cell count overflows usize",
        )
    })?;
    if dense_cells > MAX_DENSE_LANDTYPE_CELLS {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "dense landtype compatibility reader would materialize {dense_cells} source cells; limit is {MAX_DENSE_LANDTYPE_CELLS}; use read_landtype_bbox_window_one_based or point sampling for production-resolution data"
            ),
        ));
    }

    let axes = build_global_source_axes_one_based(gridnum_perdegree, nlons_source, nlats_source)?;
    let file = crate::open_netcdf(landtype_file.as_ref()).map_err(netcdf_to_io_error)?;
    let lon_dim = first_existing_dimension_len(&file, &["lon", "longitude"])?;
    let lat_dim = first_existing_dimension_len(&file, &["lat", "latitude"])?;
    if lon_dim != nlons_source {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "nlons_source from landtype_file {lon_dim} != gridnum_perdegree * 360 {nlons_source}"
            ),
        ));
    }
    if lat_dim != nlats_source {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "nlats_source from landtype_file {lat_dim} != gridnum_perdegree * 180 {nlats_source}"
            ),
        ));
    }
    let (_, _, latitude_order, longitudes) =
        landtype_variable_axes(&file, nlons_source, nlats_source)?;
    let values = required_values_i8_matrix(
        &file,
        "landtype",
        "landtype_file longitude",
        "landtype_file latitude",
        nlons_source,
        nlats_source,
    )?;
    let file_lons: Vec<usize> = (0..nlons_source)
        .map(|canon_lon| {
            canonical_to_file_lon_index(canon_lon, nlons_source, longitudes.as_deref())
        })
        .collect();
    let mut landtypes_global = vec![vec![0_i32; nlats_source + 1]; nlons_source + 1];
    let mut maxlc = 0_i32;
    for (lon_offset, &file_lon) in file_lons.iter().enumerate() {
        for lat_offset in 0..nlats_source {
            let file_lat = match latitude_order {
                LatitudeOrder::NorthToSouth => lat_offset,
                LatitudeOrder::SouthToNorth => nlats_source - 1 - lat_offset,
            };
            let value = i32::from(values[file_lon * nlats_source + file_lat]);
            landtypes_global[lon_offset + 1][lat_offset + 1] = value;
            maxlc = maxlc.max(value);
        }
    }

    Ok(LandtypeDataPreprocessReport {
        source: build_v3_data_source_descriptor(V3DataSourceKind::Landtype, landtype_file)?,
        gridnum_perdegree,
        nlons_source,
        nlats_source,
        lon_i: axes.lon_i,
        lat_i: axes.lat_i,
        lon_vertex: axes.lon_vertex,
        lat_vertex: axes.lat_vertex,
        landtypes_global,
        maxlc,
    })
}

/// Read one Canonical source-index bounding box without materialising the
/// global raster. Returned values are longitude-major for both NetCDF
/// `[longitude, latitude]` and `[latitude, longitude]` variable orders.
pub fn read_landtype_bbox_window_one_based(
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    bounds: AreaJudgeSourceBounds,
) -> io::Result<LandtypeWindow> {
    if gridnum_perdegree == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "gridnum_perdegree must be positive for landtype window reads",
        ));
    }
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
    if bounds.minlon_source == 0
        || bounds.maxlat_source == 0
        || bounds.maxlon_source < bounds.minlon_source
        || bounds.minlat_source < bounds.maxlat_source
        || bounds.maxlon_source > nlons_source
        || bounds.minlat_source > nlats_source
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "landtype window bounds lon {}..{} lat {}..{} are outside one-based source dimensions {nlons_source}x{nlats_source}",
                bounds.minlon_source,
                bounds.maxlon_source,
                bounds.maxlat_source,
                bounds.minlat_source
            ),
        ));
    }

    let file = crate::open_netcdf(landtype_file.as_ref()).map_err(netcdf_to_io_error)?;
    let lon_dim = first_existing_dimension_len(&file, &["lon", "longitude"])?;
    let lat_dim = first_existing_dimension_len(&file, &["lat", "latitude"])?;
    if lon_dim != nlons_source || lat_dim != nlats_source {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "landtype_file dimensions {lon_dim}x{lat_dim} do not match gridnum_perdegree source dimensions {nlons_source}x{nlats_source}"
            ),
        ));
    }
    let (variable, lon_lat_order, latitude_order, longitudes) =
        landtype_variable_axes(&file, nlons_source, nlats_source)?;

    let start_lat = match latitude_order {
        LatitudeOrder::NorthToSouth => bounds.maxlat_source - 1,
        LatitudeOrder::SouthToNorth => nlats_source - bounds.minlat_source,
    };
    let nlons = bounds.maxlon_source - bounds.minlon_source + 1;
    let nlats = bounds.minlat_source - bounds.maxlat_source + 1;
    let expected = nlons.checked_mul(nlats).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "landtype window cell count overflows usize",
        )
    })?;
    let file_lon_indices: Vec<usize> = ((bounds.minlon_source - 1)..bounds.maxlon_source)
        .map(|canon_lon| {
            canonical_to_file_lon_index(canon_lon, nlons_source, longitudes.as_deref())
        })
        .collect();

    let mut values = vec![0_i8; expected];
    for (out_lon_offset, run_start, run_len) in contiguous_index_runs(&file_lon_indices) {
        let raw = if lon_lat_order {
            variable
                .get_values::<i8, _>((run_start..run_start + run_len, start_lat..start_lat + nlats))
                .map_err(netcdf_to_io_error)?
        } else {
            variable
                .get_values::<i8, _>((start_lat..start_lat + nlats, run_start..run_start + run_len))
                .map_err(netcdf_to_io_error)?
        };
        let run_expected = run_len.checked_mul(nlats).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "landtype window slice count overflows usize",
            )
        })?;
        if raw.len() != run_expected {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "landtype window returned {} values, expected {run_expected}",
                    raw.len()
                ),
            ));
        }
        for local_lon in 0..run_len {
            for lat_offset in 0..nlats {
                let file_lat_offset = match latitude_order {
                    LatitudeOrder::NorthToSouth => lat_offset,
                    LatitudeOrder::SouthToNorth => nlats - 1 - lat_offset,
                };
                let src = if lon_lat_order {
                    local_lon * nlats + file_lat_offset
                } else {
                    file_lat_offset * run_len + local_lon
                };
                values[(out_lon_offset + local_lon) * nlats + lat_offset] = raw[src];
            }
        }
    }

    Ok(LandtypeWindow {
        bounds,
        nlons,
        nlats,
        values,
    })
}

/// Sample `landtype` values at mesh/grid cell centres without materialising the
/// full global source raster.
pub fn sample_landtype_values_for_points_one_based(
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    points: &[LonLatPoint],
) -> io::Result<Vec<i32>> {
    sample_landtype_values_with_whole_read_limit(
        landtype_file,
        gridnum_perdegree,
        points,
        LANDTYPE_WHOLE_READ_LIMIT_BYTES,
    )
}

// Small variables are cheaper to read once. Larger rasters stay on the
// grouped tile path, which bounds retained application memory to one tile
// plus the request/output vectors.
const LANDTYPE_WHOLE_READ_LIMIT_BYTES: usize = 256 * 1024 * 1024;

fn sample_landtype_values_with_whole_read_limit(
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    points: &[LonLatPoint],
    whole_read_limit_bytes: usize,
) -> io::Result<Vec<i32>> {
    if gridnum_perdegree == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "gridnum_perdegree must be positive for landtype sampling",
        ));
    }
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
    if axes.lon_i.len() < 3 || axes.lat_i.len() < 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "land-type axes too short to derive sampling step",
        ));
    }

    let file = crate::open_netcdf(landtype_file.as_ref()).map_err(netcdf_to_io_error)?;
    let lon_dim = first_existing_dimension_len(&file, &["lon", "longitude"])?;
    let lat_dim = first_existing_dimension_len(&file, &["lat", "latitude"])?;
    if lon_dim != nlons_source {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "nlons_source from landtype_file {lon_dim} != gridnum_perdegree * 360 {nlons_source}"
            ),
        ));
    }
    if lat_dim != nlats_source {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "nlats_source from landtype_file {lat_dim} != gridnum_perdegree * 180 {nlats_source}"
            ),
        ));
    }

    points
        .par_iter()
        .enumerate()
        .try_for_each(|(index, point)| {
            if !point.lon.is_finite() || !point.lat.is_finite() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "landtype query coordinate at index {index} must be finite, got ({}, {})",
                        point.lon, point.lat
                    ),
                ));
            }
            Ok(())
        })?;

    let (variable, lon_lat_order, latitude_order, longitudes) =
        landtype_variable_axes(&file, nlons_source, nlats_source)?;

    let lon0 = axes.lon_i[1];
    let lat0 = axes.lat_i[1];
    let dlon = axes.lon_i[2] - axes.lon_i[1];
    let dlat = axes.lat_i[2] - axes.lat_i[1];
    let file_indices_for = |point: &LonLatPoint| {
        let lon_index = match longitudes.as_deref() {
            Some(coords) => file_longitude_index_for_degrees(point.lon, coords),
            None => (((point.lon - lon0) / dlon).round() as i64).rem_euclid(nlons_source as i64)
                as usize,
        };
        let canon_lat =
            (((point.lat - lat0) / dlat).round() as i64).clamp(0, nlats_source as i64 - 1) as usize;
        let lat_index = match latitude_order {
            LatitudeOrder::NorthToSouth => canon_lat,
            LatitudeOrder::SouthToNorth => nlats_source - 1 - canon_lat,
        };
        (lon_index, lat_index)
    };

    // Grouped block reads instead of one 1-element NetCDF read per sampled cell.
    // Requests are grouped by tile, each tile is read once and dropped before
    // the next, so global point sets do not retain the full raster. 1024 cells
    // a side when the variable is not chunked.
    const LANDTYPE_TILE: usize = 1024;
    let whole_variable = if nlons_source
        .checked_mul(nlats_source)
        .is_some_and(|total| total <= whole_read_limit_bytes)
    {
        Some(
            variable
                .get_values::<i8, _>(..)
                .map_err(netcdf_to_io_error)?,
        )
    } else {
        None
    };
    if let Some(all_values) = whole_variable {
        return Ok(points
            .par_iter()
            .map(|point| {
                let (lon_index, lat_index) = file_indices_for(point);
                let offset = if lon_lat_order {
                    lon_index * nlats_source + lat_index
                } else {
                    lat_index * nlons_source + lon_index
                };
                i32::from(all_values[offset])
            })
            .collect());
    }

    // Tiles follow the variable's own compression chunks when it has them. A
    // 1024x1024 tile inside a 2880x5760 chunk made the library inflate the
    // whole chunk for every tile it holds -- its cache is smaller than one
    // chunk -- about sixteen times over; all of a mask-writing step's 31 s
    // on the global IGBP raster went there (guide 11.83).
    let chunking = variable.chunking().ok().flatten().filter(|c| c.len() == 2);
    let chunk_along = |dim: usize, limit: usize| {
        chunking
            .as_ref()
            .and_then(|c| c.get(dim).copied())
            .filter(|size| *size > 0)
            .unwrap_or(LANDTYPE_TILE)
            .min(limit)
    };
    let (lon_tile, lat_tile) = if lon_lat_order {
        (chunk_along(0, nlons_source), chunk_along(1, nlats_source))
    } else {
        (chunk_along(1, nlons_source), chunk_along(0, nlats_source))
    };
    let tile_bounds = |tile: usize, size: usize, limit: usize| {
        let start = tile * size;
        (start, size.min(limit - start))
    };
    let mut requests = BTreeMap::<(usize, usize), Vec<(usize, usize, usize)>>::new();
    for (output_index, point) in points.iter().enumerate() {
        let (lon_index, lat_index) = file_indices_for(point);
        let tile_key = (lon_index / lon_tile, lat_index / lat_tile);
        requests
            .entry(tile_key)
            .or_default()
            .push((output_index, lon_index, lat_index));
    }
    let mut sampled = vec![0; points.len()];
    for (tile_key, tile_requests) in requests {
        let (lon_start, lon_len) = tile_bounds(tile_key.0, lon_tile, nlons_source);
        let (lat_start, lat_len) = tile_bounds(tile_key.1, lat_tile, nlats_source);
        let tile = if lon_lat_order {
            variable
                .get_values::<i8, _>((
                    lon_start..lon_start + lon_len,
                    lat_start..lat_start + lat_len,
                ))
                .map_err(netcdf_to_io_error)?
        } else {
            variable
                .get_values::<i8, _>((
                    lat_start..lat_start + lat_len,
                    lon_start..lon_start + lon_len,
                ))
                .map_err(netcdf_to_io_error)?
        };
        for (output_index, lon_index, lat_index) in tile_requests {
            // `get_values` returns C order: the first extent varies slowest.
            let offset = if lon_lat_order {
                (lon_index - lon_start) * lat_len + (lat_index - lat_start)
            } else {
                (lat_index - lat_start) * lon_len + (lon_index - lon_start)
            };
            sampled[output_index] = i32::from(tile[offset]);
        }
    }
    Ok(sampled)
}

/// Sample land-type values at points and return preview/coupling surface class
/// codes: 1=LAND, 2=OCEAN. Coast classes require separate hydro/coast data.
pub fn sample_landtype_surface_class_codes_for_points_one_based(
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    points: &[LonLatPoint],
) -> io::Result<Vec<i8>> {
    sample_landtype_values_for_points_one_based(landtype_file, gridnum_perdegree, points).map(
        |values| {
            values
                .into_iter()
                .map(
                    |value| match classify_area_judge_landtype_one_based(value) {
                        AreaJudgeLandtypeClass::Land => 1,
                        AreaJudgeLandtypeClass::Ocean => 2,
                    },
                )
                .collect()
        },
    )
}

#[cfg(test)]
mod tile_tests {
    use super::*;

    /// The tiled path, with tiles taken from the variable's chunking, samples
    /// what one whole read does -- both storage orders, uneven chunks.
    #[test]
    fn chunk_aligned_tiles_sample_what_a_whole_read_does() {
        for lon_lat in [false, true] {
            let path = std::env::temp_dir().join(format!(
                "earthmesh_landtype_tiles_{}_{lon_lat}.nc",
                std::process::id()
            ));
            let _ = std::fs::remove_file(&path);
            let (nlon, nlat) = (360usize, 180usize);
            let mut state = 0x9e37_79b9_7f4a_7c15_u64;
            let mut next = move || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state
            };
            let values = (0..nlon * nlat)
                .map(|_| (next() % 17) as i8)
                .collect::<Vec<_>>();
            {
                let mut file = crate::create_netcdf(&path).unwrap();
                let dims: [&str; 2] = if lon_lat {
                    ["lon", "lat"]
                } else {
                    ["lat", "lon"]
                };
                file.add_dimension("lon", nlon).unwrap();
                file.add_dimension("lat", nlat).unwrap();
                let mut variable = file.add_variable::<i8>("landtype", &dims).unwrap();
                variable.set_chunking(&[37, 53]).unwrap();
                variable.set_compression(1, false).unwrap();
                variable.put_values(&values, (.., ..)).unwrap();
            }
            let points = (0..5000)
                .map(|_| LonLatPoint {
                    lon: (next() % 36_000) as f64 / 100.0 - 180.0,
                    lat: (next() % 17_900) as f64 / 100.0 - 89.5,
                })
                .collect::<Vec<_>>();
            let whole = sample_landtype_values_with_whole_read_limit(&path, 1, &points, usize::MAX)
                .unwrap();
            let tiled = sample_landtype_values_with_whole_read_limit(&path, 1, &points, 0).unwrap();
            assert_eq!(whole, tiled, "lon_lat={lon_lat}");
            assert!(
                whole.iter().any(|&v| v != whole[0]),
                "the fixture must vary"
            );
            let _ = std::fs::remove_file(path);
        }
    }

    #[test]
    fn landtype_readers_honor_south_to_north_and_0_to_360_axes_and_reject_non_finite_coords() {
        let path =
            std::env::temp_dir().join(format!("earthmesh_landtype_axes_{}.nc", std::process::id()));
        let _ = std::fs::remove_file(&path);
        let (nlon, nlat) = (360usize, 180usize);
        // Ascending south-to-north latitudes (-89.5..89.5) and 0..360 longitudes (0.5..359.5).
        // Encode southern hemisphere (< 0°) as 10, northern (>= 0°) as 20, and
        // western hemisphere (lon_deg >= 180 in 0..360, i.e. -180..0) adds +1 =>
        // NW (-100, +30) => 21, SW (-100, -30) => 11, NE (+100, +30) => 20, SE (+100, -30) => 10.
        let mut values = vec![0_i8; nlat * nlon];
        for lat_idx in 0..nlat {
            let lat_deg = -89.5 + lat_idx as f64;
            let base = if lat_deg < 0.0 { 10_i8 } else { 20_i8 };
            for lon_idx in 0..nlon {
                let lon_deg = 0.5 + lon_idx as f64;
                let hemi = i8::from(lon_deg >= 180.0);
                values[lat_idx * nlon + lon_idx] = base + hemi;
            }
        }
        {
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("lon", nlon).unwrap();
            file.add_dimension("lat", nlat).unwrap();
            let lons: Vec<f64> = (0..nlon).map(|i| 0.5 + i as f64).collect();
            let lats: Vec<f64> = (0..nlat).map(|j| -89.5 + j as f64).collect();
            file.add_variable::<f64>("lon", &["lon"])
                .unwrap()
                .put_values(&lons, ..)
                .unwrap();
            file.add_variable::<f64>("lat", &["lat"])
                .unwrap()
                .put_values(&lats, ..)
                .unwrap();
            let mut variable = file
                .add_variable::<i8>("landtype", &["lat", "lon"])
                .unwrap();
            variable.set_chunking(&[45, 60]).unwrap();
            variable.put_values(&values, (.., ..)).unwrap();
        }

        let points = vec![
            LonLatPoint {
                lon: -100.0,
                lat: 30.0,
            },
            LonLatPoint {
                lon: -100.0,
                lat: -30.0,
            },
            LonLatPoint {
                lon: 100.0,
                lat: 30.0,
            },
            LonLatPoint {
                lon: 100.0,
                lat: -30.0,
            },
        ];
        for limit in [usize::MAX, 0] {
            let sampled = sample_landtype_values_with_whole_read_limit(&path, 1, &points, limit)
                .expect("sample 0..360 S-to-N landtype");
            assert_eq!(sampled, vec![21, 11, 20, 10]);
        }

        // Canonical bounds covering (-100, +30) => lon_1=81 (lon=-99.5), lat_1=60 (lat=+30.5)
        // and (+100, -30) => lon_1=281 (lon=+100.5), lat_1=120 (lat=-29.5)
        let nw = read_landtype_bbox_window_one_based(
            &path,
            1,
            AreaJudgeSourceBounds {
                minlon_source: 81,
                maxlon_source: 81,
                maxlat_source: 60,
                minlat_source: 60,
            },
        )
        .expect("read NW window");
        assert_eq!(nw.value_at_global(81, 60), Some(21));

        let se = read_landtype_bbox_window_one_based(
            &path,
            1,
            AreaJudgeSourceBounds {
                minlon_source: 281,
                maxlon_source: 281,
                maxlat_source: 120,
                minlat_source: 120,
            },
        )
        .expect("read SE window");
        assert_eq!(se.value_at_global(281, 120), Some(10));

        let dense =
            read_landtype_data_preprocess_one_based(&path, 1).expect("read dense S-to-N 0..360");
        assert_eq!(dense.landtypes_global[81][60], 21);
        assert_eq!(dense.landtypes_global[81][120], 11);
        assert_eq!(dense.landtypes_global[281][60], 20);
        assert_eq!(dense.landtypes_global[281][120], 10);

        let err = sample_landtype_values_for_points_one_based(
            &path,
            1,
            &[LonLatPoint {
                lon: f64::NAN,
                lat: 0.0,
            }],
        )
        .expect_err("non-finite query coordinate must fail");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        let _ = std::fs::remove_file(path);
    }
}
