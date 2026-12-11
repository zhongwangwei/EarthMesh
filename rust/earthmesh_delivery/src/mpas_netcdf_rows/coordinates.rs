use crate::LonLatDegrees;
use rayon::prelude::*;

pub fn mpas_lat_lon_radians(points: &[LonLatDegrees]) -> (Vec<f64>, Vec<f64>) {
    points
        .par_iter()
        .map(|point| {
            let lat = earthmesh_core::deg_to_rad(point.lat_degrees);
            let mut lon_degrees = point.lon_degrees;
            if lon_degrees < 0.0 {
                lon_degrees += 360.0;
            }
            (lat, earthmesh_core::deg_to_rad(lon_degrees))
        })
        .unzip()
}
