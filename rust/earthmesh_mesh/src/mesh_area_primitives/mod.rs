use crate::CartesianPoint;
use rayon::prelude::*;

#[derive(Debug, Clone, Copy)]
pub struct PreparedArcPoint {
    r: f64,
    lon: f64,
    lat: f64,
    cos_lat: f64,
}

impl PreparedArcPoint {
    #[inline]
    pub fn from_cartesian(a: CartesianPoint) -> Self {
        let r = (a.x * a.x + a.y * a.y + a.z * a.z).sqrt();
        if !r.is_finite() || r <= f64::EPSILON {
            return Self {
                r: -1.0,
                lon: 0.0,
                lat: 0.0,
                cos_lat: 0.0,
            };
        }
        let lon = a.y.atan2(a.x);
        let lat = (a.z / r).clamp(-1.0, 1.0).asin();
        let cos_lat = lat.cos();
        Self {
            r,
            lon,
            lat,
            cos_lat,
        }
    }

    #[inline]
    pub(crate) fn radius(self) -> f64 {
        self.r
    }

    #[inline]
    pub(crate) fn is_valid(self) -> bool {
        self.r > 0.0
    }
}

/// Precompute compact spherical `(r, lon, lat, cos_lat)` coordinates for a
/// slice of Cartesian points so downstream arc-length kernels avoid repeated trig.
pub fn prepare_arc_points(points: &[CartesianPoint]) -> Vec<PreparedArcPoint> {
    if points.len() > 65_536 {
        points
            .par_iter()
            .copied()
            .map(PreparedArcPoint::from_cartesian)
            .collect()
    } else {
        points
            .iter()
            .copied()
            .map(PreparedArcPoint::from_cartesian)
            .collect()
    }
}

#[inline]
pub(crate) fn arc_unit_prepared(a: PreparedArcPoint, b: PreparedArcPoint) -> f64 {
    if !a.is_valid() || !b.is_valid() {
        return 0.0;
    }

    let dlat_half = 0.5 * (a.lat - b.lat);
    let dlon_half = 0.5 * (a.lon - b.lon);

    let sin_dlat_half = dlat_half.sin();
    let sin_dlon_half = dlon_half.sin();
    let term1 = sin_dlat_half * sin_dlat_half;
    let term2 = b.cos_lat * a.cos_lat * sin_dlon_half * sin_dlon_half;

    let arg = (term1 + term2).max(0.0).sqrt().clamp(0.0, 1.0);
    2.0 * arg.asin()
}

#[inline]
pub(crate) fn arc_length_prepared(a: PreparedArcPoint, b: PreparedArcPoint) -> f64 {
    if !a.is_valid() || !b.is_valid() {
        return 0.0;
    }
    a.r * arc_unit_prepared(a, b)
}

#[inline]
pub(crate) fn spherical_triangle_area_from_edges(a: f64, b: f64, c: f64) -> f64 {
    let semiperimeter = (a + b + c) / 2.0;
    let tan_quarter_excess = (semiperimeter / 2.0).tan()
        * ((semiperimeter - a) / 2.0).tan()
        * ((semiperimeter - b) / 2.0).tan()
        * ((semiperimeter - c) / 2.0).tan();

    4.0 * tan_quarter_excess.max(0.0).sqrt().atan()
}

#[inline]
pub(crate) fn spherical_triangle_signed_area_prepared_with_edges(
    a_cart: CartesianPoint,
    b_cart: CartesianPoint,
    c_cart: CartesianPoint,
    edge_a: f64,
    edge_b: f64,
    edge_c: f64,
) -> f64 {
    let ux = b_cart.x - a_cart.x;
    let uy = b_cart.y - a_cart.y;
    let uz = b_cart.z - a_cart.z;
    let vx = c_cart.x - a_cart.x;
    let vy = c_cart.y - a_cart.y;
    let vz = c_cart.z - a_cart.z;
    let orientation = a_cart.x * (uy * vz - uz * vy)
        + a_cart.y * (uz * vx - ux * vz)
        + a_cart.z * (ux * vy - uy * vx);
    spherical_triangle_area_from_edges(edge_a, edge_b, edge_c).copysign(orientation)
}

/// Port of `MOD_grid_preprocess:arc_length`.
///
/// Computes spherical arc length from Cartesian coordinates using the haversine form.
pub fn arc_length_unit_sphere(a: CartesianPoint, b: CartesianPoint) -> f64 {
    arc_length_prepared(
        PreparedArcPoint::from_cartesian(a),
        PreparedArcPoint::from_cartesian(b),
    )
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
    spherical_triangle_area_from_edges(a, b, c)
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

    #[test]
    fn prepared_arc_point_fits_in_thirty_two_bytes() {
        assert_eq!(std::mem::size_of::<PreparedArcPoint>(), 32);
    }

    #[test]
    fn prepared_arc_and_triangle_helpers_are_bit_exact() {
        let pts = [
            lonlat_degrees_to_unit_xyz(LonLatDegrees::new(179.9, 89.2)),
            lonlat_degrees_to_unit_xyz(LonLatDegrees::new(-179.8, 88.9)),
            lonlat_degrees_to_unit_xyz(LonLatDegrees::new(0.0, -90.0)),
            lonlat_degrees_to_unit_xyz(LonLatDegrees::new(-0.0, 0.0)),
            CartesianPoint::new(0.0, 0.0, 0.0),
        ];
        let prep: Vec<_> = pts
            .iter()
            .copied()
            .map(PreparedArcPoint::from_cartesian)
            .collect();
        for (i, &a) in pts.iter().enumerate() {
            for (j, &b) in pts.iter().enumerate() {
                assert_eq!(
                    arc_length_prepared(prep[i], prep[j]).to_bits(),
                    arc_length_unit_sphere(a, b).to_bits()
                );
            }
        }
        let tri = [pts[0], pts[1], pts[3]];
        let got_signed = spherical_triangle_signed_area_prepared_with_edges(
            tri[0],
            tri[1],
            tri[2],
            arc_length_prepared(prep[3], prep[1]),
            arc_length_prepared(prep[3], prep[0]),
            arc_length_prepared(prep[0], prep[1]),
        );
        assert_eq!(
            got_signed.to_bits(),
            spherical_triangle_signed_area_unit(tri).to_bits()
        );
    }
}
