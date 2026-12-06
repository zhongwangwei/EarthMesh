use crate::CartesianPoint;

/// Port of `MOD_grid_preprocess:arc_length`.
///
/// Computes spherical arc length from Cartesian coordinates using the haversine form.
pub fn arc_length_unit_sphere(a: CartesianPoint, b: CartesianPoint) -> f64 {
    let r_a = (a.x * a.x + a.y * a.y + a.z * a.z).sqrt();
    let r_b = (b.x * b.x + b.y * b.y + b.z * b.z).sqrt();
    if !r_a.is_finite() || !r_b.is_finite() || r_a <= f64::EPSILON || r_b <= f64::EPSILON {
        return 0.0;
    }

    let lon_a = a.y.atan2(a.x);
    let lat_a = (a.z / r_a).clamp(-1.0, 1.0).asin();
    let lon_b = b.y.atan2(b.x);
    let lat_b = (b.z / r_b).clamp(-1.0, 1.0).asin();

    let dlat_half = 0.5 * (lat_a - lat_b);
    let dlon_half = 0.5 * (lon_a - lon_b);

    let sin_dlat_half = dlat_half.sin();
    let sin_dlon_half = dlon_half.sin();
    let term1 = sin_dlat_half * sin_dlat_half;
    let term2 = lat_b.cos() * lat_a.cos() * sin_dlon_half * sin_dlon_half;

    let arg = (term1 + term2).max(0.0).sqrt().clamp(0.0, 1.0);
    r_a * 2.0 * arg.asin()
}

/// Port of `MOD_grid_preprocess:triangle_signed_area_sphere`.
///
/// Despite the Canonical name, the l'Huilier implementation returns a
/// non-negative spherical excess for the three input points. It deliberately
/// reuses `arc_length_unit_sphere` for its edge lengths.
pub fn spherical_triangle_area_unit(points: [CartesianPoint; 3]) -> f64 {
    let a = arc_length_unit_sphere(points[2], points[1]);
    let b = arc_length_unit_sphere(points[2], points[0]);
    let c = arc_length_unit_sphere(points[0], points[1]);
    let semiperimeter = (a + b + c) / 2.0;
    let tan_quarter_excess = (semiperimeter / 2.0).tan()
        * ((semiperimeter - a) / 2.0).tan()
        * ((semiperimeter - b) / 2.0).tan()
        * ((semiperimeter - c) / 2.0).tan();

    4.0 * tan_quarter_excess.max(0.0).sqrt().atan()
}

fn spherical_triangle_signed_area_unit(points: [CartesianPoint; 3]) -> f64 {
    let [a, b, c] = points;
    let ux = b.x - a.x;
    let uy = b.y - a.y;
    let uz = b.z - a.z;
    let vx = c.x - a.x;
    let vy = c.y - a.y;
    let vz = c.z - a.z;
    let orientation =
        a.x * (uy * vz - uz * vy) + a.y * (uz * vx - ux * vz) + a.z * (ux * vy - uy * vx);
    spherical_triangle_area_unit(points).copysign(orientation)
}

/// Port of the MPAS kite area primitive inside `MOD_grid_preprocess:GetArea`.
///
/// For one vertex/cell pair, Canonical computes the kite as the absolute area of
/// triangle `(vertex, edge1, cell)` plus triangle `(vertex, edge2, cell)`.
pub fn spherical_kite_area_unit(
    vertex: CartesianPoint,
    edge1: CartesianPoint,
    edge2: CartesianPoint,
    cell: CartesianPoint,
) -> f64 {
    spherical_triangle_area_unit([vertex, edge1, cell]).abs()
        + spherical_triangle_area_unit([vertex, edge2, cell]).abs()
}

/// Signed spherical excess (steradians) on the unit sphere for a polygon ring.
///
/// Positive for counter-clockwise order (right-hand rule around outward normal)
/// and negative for clockwise order; pole- and dateline-safe.
pub fn spherical_polygon_signed_area_unit(vertices: &[CartesianPoint]) -> Option<f64> {
    if vertices.len() < 3 {
        return None;
    }

    let anchor = vertices[0];
    let mut area = 0.0;
    for j in 0..(vertices.len() - 2) {
        area += spherical_triangle_signed_area_unit([anchor, vertices[j + 1], vertices[j + 2]]);
    }
    area.is_finite().then_some(area)
}

/// Port of the `areaCell` fan triangulation inside `MOD_grid_preprocess:GetArea`.
///
/// Pins `verticesOnCell(1, i)` and sums oriented triangles
/// `(v1, vj+1, vj+2)` for `j = 1..num_edges-2`; taking the final absolute
/// value prevents concave cells from overcounting reverse-oriented fan pieces.
pub fn spherical_cell_area_from_vertices_unit(
    vertices: &[CartesianPoint],
    num_edges: usize,
) -> Option<f64> {
    if num_edges < 3 || num_edges > vertices.len() {
        return None;
    }

    spherical_polygon_signed_area_unit(&vertices[..num_edges]).map(f64::abs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{lonlat_degrees_to_unit_xyz, LonLatDegrees};

    #[test]
    fn centimeter_scale_triangle_at_45n_keeps_correct_signed_area_sign() {
        // ~1 cm legs at 45°N (~1.57e-9 rad ~ 9e-8 deg).
        let lat0 = 45.0_f64;
        let dlat = 1.0e-7_f64;
        let dlon = dlat / lat0.to_radians().cos();
        let a = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(10.0, lat0));
        let b = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(10.0 + dlon, lat0));
        let c = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(10.0, lat0 + dlat));

        let ccw = spherical_polygon_signed_area_unit(&[a, b, c]).unwrap();
        let cw = spherical_polygon_signed_area_unit(&[a, c, b]).unwrap();
        assert!(
            ccw > 0.0,
            "expected positive CCW area at 1cm scale, got {ccw}"
        );
        assert!(cw < 0.0, "expected negative CW area at 1cm scale, got {cw}");
    }
}
