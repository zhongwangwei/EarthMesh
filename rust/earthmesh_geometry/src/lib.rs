/// Longitude-latitude points and the regions a run is confined to or refines
/// in: shared by the input layer, which reads them, and the output layer,
/// which carves meshes to them.
pub mod coordinate_types;
/// Additive geometry safety/validation layer (flags, polygon/overlay/fraction checks).
pub mod safety;
pub use coordinate_types::{
    lat_values, lon_values, GridRegion, LonLatBounds, LonLatPoint, PreparedGridRegion,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
}

/// Earth radius in kilometers used by `MOD_Area_judge:haversine`, derived from
/// the workspace-wide canonical radius.
pub const EARTH_RADIUS_KM: f64 = earthmesh_core::EARTH_RADIUS_METERS / 1000.0;

/// Which side of an oriented spherical ring should be measured.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SphericalAreaBranch {
    /// The smaller of the two regions bounded by the ring, in `[0, 2π]`.
    Minor,
    /// The complement of [`Self::Minor`], in `[2π, 4π]` for a non-degenerate ring.
    MajorComplement,
    /// The region on the left of the directed ring, in `[0, 4π)`.
    Oriented,
    /// Signed minor area, in `[-2π, 2π]`; useful for winding checks.
    SignedMinor,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SphericalWinding {
    CounterClockwise,
    Clockwise,
    Indeterminate,
}

/// Both complement candidates for a validated directed spherical ring.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SphericalArea {
    pub signed_minor_sr: f64,
    pub minor_sr: f64,
    pub major_complement_sr: f64,
    pub oriented_left_sr: f64,
    pub winding: SphericalWinding,
}

/// Structured validation failures for spherical lon/lat polygon area.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SphericalPolygonError {
    TooFewVertices {
        found: usize,
    },
    NonFiniteCoordinate {
        vertex: usize,
    },
    LatitudeOutOfRange {
        vertex: usize,
    },
    DuplicateConsecutiveVertex {
        start_vertex: usize,
    },
    AntipodalEdge {
        start_vertex: usize,
    },
    SelfIntersection {
        first_edge: usize,
        second_edge: usize,
    },
    NonConvex {
        vertex: usize,
    },
    DegenerateArea,
    AmbiguousTriangulation {
        vertex: usize,
    },
}

impl std::fmt::Display for SphericalPolygonError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TooFewVertices { found } => {
                write!(f, "spherical polygon needs at least three vertices; found {found}")
            }
            Self::NonFiniteCoordinate { vertex } => {
                write!(f, "spherical polygon vertex {vertex} is not finite")
            }
            Self::LatitudeOutOfRange { vertex } => {
                write!(f, "spherical polygon vertex {vertex} has latitude outside [-90, 90]")
            }
            Self::DuplicateConsecutiveVertex { start_vertex } => write!(
                f,
                "spherical polygon edge {start_vertex} has duplicate endpoints"
            ),
            Self::AntipodalEdge { start_vertex } => write!(
                f,
                "spherical polygon edge {start_vertex} has antipodal endpoints and no unique geodesic"
            ),
            Self::SelfIntersection {
                first_edge,
                second_edge,
            } => write!(
                f,
                "spherical polygon edges {first_edge} and {second_edge} intersect"
            ),
            Self::NonConvex { vertex } => write!(
                f,
                "spherical polygon changes great-circle half-space at vertex {vertex}"
            ),
            Self::DegenerateArea => write!(f, "spherical polygon has no resolved surface area"),
            Self::AmbiguousTriangulation { vertex } => write!(
                f,
                "spherical polygon fan triangle ending at vertex {vertex} is ambiguous"
            ),
        }
    }
}

impl std::error::Error for SphericalPolygonError {}

/// Normalize a longitude delta in radians into [-π, π].
#[inline]
pub fn normalize_delta_lon_radians(delta: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let normalized = (delta + pi).rem_euclid(2.0 * pi) - pi;
    if normalized == -pi && delta > 0.0 {
        pi
    } else {
        normalized
    }
}

fn unit_from_lon_lat(vertex: usize, lon: f64, lat: f64) -> Result<[f64; 3], SphericalPolygonError> {
    if !lon.is_finite() || !lat.is_finite() {
        return Err(SphericalPolygonError::NonFiniteCoordinate { vertex });
    }
    if !(-90.0..=90.0).contains(&lat) {
        return Err(SphericalPolygonError::LatitudeOutOfRange { vertex });
    }
    let lon = lon.to_radians();
    let lat = lat.to_radians();
    Ok([lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()])
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

fn difference_of_products(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let left = a * b;
    let right = c * d;
    (left - right) + (a.mul_add(b, -left) - c.mul_add(d, -right))
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        difference_of_products(a[1], b[2], a[2], b[1]),
        difference_of_products(a[2], b[0], a[0], b[2]),
        difference_of_products(a[0], b[1], a[1], b[0]),
    ]
}

/// The normal of the great circle through unit vectors `a` and `b`, `a x b`,
/// computed as `a x (b - a)`. Nearby unit vectors differ exactly in floating
/// point (Sterbenz), so the normal keeps full relative precision however short
/// the arc; `a x b` taken directly cancels down to `eps / |a - b|`, and the
/// clipped vertices it places drift by `eps / |a - b|^2` of the cell -- a
/// coverage error of 1e-6 on 30 m cells (guide 11.104).
///
/// It is taken from the lexicographically smaller end, so `arc_normal(b, a)`
/// is exactly `-arc_normal(a, b)`: two cells traverse their shared edge in
/// opposite directions and must clip along one great circle, as `a x b` and
/// `b x a` -- exact negatives in IEEE arithmetic -- always did.
fn arc_normal(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    if a <= b {
        cross3(a, [b[0] - a[0], b[1] - a[1], b[2] - a[2]])
    } else {
        let normal = cross3(b, [a[0] - b[0], a[1] - b[1], a[2] - b[2]]);
        [-normal[0], -normal[1], -normal[2]]
    }
}

fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

fn angle3(a: [f64; 3], b: [f64; 3]) -> f64 {
    dot3(a, b).clamp(-1.0, 1.0).acos()
}

fn checked_spherical_polygon_units<T>(
    ring: &[T],
    coordinates: impl Copy + Fn(&T) -> (f64, f64),
) -> Result<Vec<[f64; 3]>, SphericalPolygonError> {
    let count = effective_ring_len(ring.len(), |index| {
        let (lon, lat) = coordinates(&ring[index]);
        unit_from_lon_lat(index, lon, lat)
    })?;
    (0..count)
        .map(|index| {
            let (lon, lat) = coordinates(&ring[index]);
            unit_from_lon_lat(index, lon, lat)
        })
        .collect()
}

fn same_unit_vertex(left: [f64; 3], right: [f64; 3]) -> bool {
    left.into_iter()
        .zip(right)
        .all(|(left, right)| (left - right).abs() <= 4.0 * f64::EPSILON)
}

fn effective_ring_len(
    original_len: usize,
    unit_at: impl Copy + Fn(usize) -> Result<[f64; 3], SphericalPolygonError>,
) -> Result<usize, SphericalPolygonError> {
    if original_len < 3 {
        return Err(SphericalPolygonError::TooFewVertices {
            found: original_len,
        });
    }
    let mut count = original_len;
    if count > 1 && same_unit_vertex(unit_at(0)?, unit_at(count - 1)?) {
        count -= 1;
    }
    if count < 3 {
        Err(SphericalPolygonError::TooFewVertices { found: count })
    } else {
        Ok(count)
    }
}

fn raw_spherical_polygon_excess_by_index(
    original_len: usize,
    unit_at: impl Copy + Fn(usize) -> Result<[f64; 3], SphericalPolygonError>,
) -> Result<f64, SphericalPolygonError> {
    let count = effective_ring_len(original_len, unit_at)?;
    for index in 0..count {
        let next = if index + 1 == count { 0 } else { index + 1 };
        let a = unit_at(index)?;
        let b = unit_at(next)?;
        let edge_dot = dot3(a, b);
        if same_unit_vertex(a, b) {
            return Err(SphericalPolygonError::DuplicateConsecutiveVertex {
                start_vertex: index,
            });
        }
        if edge_dot <= -1.0 + 1.0e-14 {
            return Err(SphericalPolygonError::AntipodalEdge {
                start_vertex: index,
            });
        }
    }

    let anchor = unit_at(0)?;
    let mut raw = 0.0;
    for index in 1..count - 1 {
        let b = unit_at(index)?;
        let c = unit_at(index + 1)?;
        let numerator = dot3(
            anchor,
            cross3(
                [b[0] - anchor[0], b[1] - anchor[1], b[2] - anchor[2]],
                [c[0] - anchor[0], c[1] - anchor[1], c[2] - anchor[2]],
            ),
        );
        let denominator = 1.0 + dot3(anchor, b) + dot3(b, c) + dot3(c, anchor);
        if numerator.abs() <= 64.0 * f64::EPSILON && denominator.abs() <= 64.0 * f64::EPSILON {
            return Err(SphericalPolygonError::AmbiguousTriangulation { vertex: index + 1 });
        }
        let excess = 2.0 * numerator.atan2(denominator);
        if !excess.is_finite() {
            return Err(SphericalPolygonError::AmbiguousTriangulation { vertex: index + 1 });
        }
        raw += excess;
    }
    Ok(raw)
}

fn raw_spherical_polygon_excess_from_units(
    vertices: &[[f64; 3]],
) -> Result<f64, SphericalPolygonError> {
    raw_spherical_polygon_excess_by_index(vertices.len(), |index| Ok(vertices[index]))
}

/// Whether ring edges `first` and `second` (not adjacent) share a point.
fn ring_edges_touch_with_normals(
    vertices: &[[f64; 3]],
    first: usize,
    second: usize,
    normal1: [f64; 3],
    normal2: [f64; 3],
) -> bool {
    let on_minor_arc = |point: [f64; 3], start: [f64; 3], end: [f64; 3]| {
        let min_dot = dot3(start, end) - 1.0e-7;
        if dot3(point, start) < min_dot || dot3(point, end) < min_dot {
            return false;
        }
        let total = angle3(start, end);
        (angle3(start, point) + angle3(point, end) - total).abs() <= 1.0e-10
    };
    let n = vertices.len();
    let first_next = if first + 1 == n { 0 } else { first + 1 };
    let second_next = if second + 1 == n { 0 } else { second + 1 };
    let intersections = cross3(normal1, normal2);
    let intersection_norm = norm3(intersections);
    if intersection_norm > 64.0 * f64::EPSILON {
        let candidate = [
            intersections[0] / intersection_norm,
            intersections[1] / intersection_norm,
            intersections[2] / intersection_norm,
        ];
        [candidate, [-candidate[0], -candidate[1], -candidate[2]]]
            .into_iter()
            .any(|point| {
                on_minor_arc(point, vertices[first], vertices[first_next])
                    && on_minor_arc(point, vertices[second], vertices[second_next])
            })
    } else {
        [vertices[first], vertices[first_next]]
            .into_iter()
            .any(|point| on_minor_arc(point, vertices[second], vertices[second_next]))
            || [vertices[second], vertices[second_next]]
                .into_iter()
                .any(|point| on_minor_arc(point, vertices[first], vertices[first_next]))
    }
}

/// Whether ring edges `first` and `second` (not adjacent) share a point.
fn ring_edges_touch(vertices: &[[f64; 3]], first: usize, second: usize) -> bool {
    let n = vertices.len();
    let first_next = if first + 1 == n { 0 } else { first + 1 };
    let second_next = if second + 1 == n { 0 } else { second + 1 };
    let normal1 = arc_normal(vertices[first], vertices[first_next]);
    let normal2 = arc_normal(vertices[second], vertices[second_next]);
    ring_edges_touch_with_normals(vertices, first, second, normal1, normal2)
}

/// The first pair of non-adjacent ring edges that share a point, in the
/// order `(first, second)` with `first < second`.
///
/// Every pair was tested, which a basin outline of 130,000 vertices turned
/// into 8.5e9 tests and hours of `acos`. A pair can only touch within about
/// 1e-5 radians -- the tolerance on the arc test allows no more -- so each
/// edge is boxed (chord, plus the arc's sagitta, plus a 1e-4 margin), boxes
/// are swept along x, and only pairs whose boxes overlap are tested exactly.
/// The first touching pair is the same one the full scan finds.
fn ring_has_self_intersection(vertices: &[[f64; 3]]) -> Option<(usize, usize)> {
    let n = vertices.len();
    if n <= 12 {
        let mut normals = [[0.0f64; 3]; 12];
        let mut valid_normal = [false; 12];
        let mut edge_dots = [0.0f64; 12];
        for e in 0..n {
            let next = if e + 1 == n { 0 } else { e + 1 };
            let a = vertices[e];
            let b = vertices[next];
            edge_dots[e] = dot3(a, b);
            let c = cross3(a, b);
            let cn = norm3(c);
            if cn > 1.0e-6 {
                normals[e] = [c[0] / cn, c[1] / cn, c[2] / cn];
                valid_normal[e] = true;
            } else {
                normals[e] = c;
            }
        }
        for first in 0..n {
            let first_next = first + 1;
            let n1 = normals[first];
            let valid1 = valid_normal[first];
            for second in (first + 2)..n {
                if first == 0 && second + 1 == n {
                    continue;
                }
                let second_next = if second + 1 == n { 0 } else { second + 1 };
                if valid1 && edge_dots[second] > -0.99 {
                    let d0 = dot3(n1, vertices[second]);
                    let d1 = dot3(n1, vertices[second_next]);
                    if (d0 > 1.0e-7 && d1 > 1.0e-7) || (d0 < -1.0e-7 && d1 < -1.0e-7) {
                        continue;
                    }
                }
                let n2 = normals[second];
                if valid_normal[second] && edge_dots[first] > -0.99 {
                    let e0 = dot3(n2, vertices[first]);
                    let e1 = dot3(n2, vertices[first_next]);
                    if (e0 > 1.0e-7 && e1 > 1.0e-7) || (e0 < -1.0e-7 && e1 < -1.0e-7) {
                        continue;
                    }
                }
                if ring_edges_touch_with_normals(vertices, first, second, n1, n2) {
                    return Some((first, second));
                }
            }
        }
        return None;
    }
    let boxes: Vec<([f64; 3], [f64; 3])> = (0..n)
        .map(|edge| {
            let (a, b) = (vertices[edge], vertices[(edge + 1) % n]);
            let half = 0.5 * angle3(a, b);
            let pad = (1.0 - half.cos()) + 1.0e-4;
            let mut low = [0.0; 3];
            let mut high = [0.0; 3];
            for k in 0..3 {
                low[k] = a[k].min(b[k]) - pad;
                high[k] = a[k].max(b[k]) + pad;
            }
            (low, high)
        })
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| boxes[i].0[0].total_cmp(&boxes[j].0[0]).then(i.cmp(&j)));
    let mut active: Vec<usize> = Vec::new();
    let mut first_pair: Option<(usize, usize)> = None;
    for &edge in &order {
        let (low, high) = boxes[edge];
        active.retain(|&other| boxes[other].1[0] >= low[0]);
        for &other in &active {
            let (other_low, other_high) = boxes[other];
            if other_low[1] > high[1]
                || other_high[1] < low[1]
                || other_low[2] > high[2]
                || other_high[2] < low[2]
            {
                continue;
            }
            let (first, second) = (edge.min(other), edge.max(other));
            if (first + 1) % n == second || (second + 1) % n == first {
                continue;
            }
            if first_pair.is_some_and(|pair| pair <= (first, second)) {
                continue;
            }
            if ring_edges_touch(vertices, first, second) {
                first_pair = Some((first, second));
            }
        }
        active.push(edge);
    }
    first_pair
}

fn raw_spherical_polygon_excess(ring: &[Point]) -> Result<f64, SphericalPolygonError> {
    let mut stack = [[0.0; 3]; 16];
    let heap: Vec<[f64; 3]>;
    let vertices: &[[f64; 3]] = if ring.len() <= stack.len() {
        let count = effective_ring_len(ring.len(), |index| {
            let point = ring[index];
            unit_from_lon_lat(index, point.x, point.y)
        })?;
        for index in 0..count {
            let point = ring[index];
            stack[index] = unit_from_lon_lat(index, point.x, point.y)?;
        }
        &stack[..count]
    } else {
        heap = checked_spherical_polygon_units(ring, |point| (point.x, point.y))?;
        &heap
    };
    if let Some((first_edge, second_edge)) = ring_has_self_intersection(vertices) {
        return Err(SphericalPolygonError::SelfIntersection {
            first_edge,
            second_edge,
        });
    }
    raw_spherical_polygon_excess_from_units(vertices)
}

fn normalized_signed_minor_excess(raw: f64) -> Result<f64, SphericalPolygonError> {
    if !raw.is_finite() {
        return Err(SphericalPolygonError::DegenerateArea);
    }
    let half_sphere = 2.0 * std::f64::consts::PI;
    let full_sphere = 2.0 * half_sphere;
    let signed_minor = if (-half_sphere..=half_sphere).contains(&raw) {
        raw
    } else {
        let normalized = (raw + half_sphere).rem_euclid(full_sphere) - half_sphere;
        if normalized == -half_sphere && raw > 0.0 {
            half_sphere
        } else {
            normalized
        }
    };
    if signed_minor == 0.0 {
        Err(SphericalPolygonError::DegenerateArea)
    } else {
        Ok(signed_minor)
    }
}

/// Fast signed-minor spherical excess for a ring that has already been checked
/// for simplicity by the caller.
///
/// This keeps the hot path O(n): it validates coordinates and invalid geodesic
/// edges, detects ambiguous fan triangles, and performs the same `4π` branch
/// normalization as [`try_spherical_polygon_area`], but deliberately skips the
/// O(n²) self-intersection scan. Use [`try_spherical_polygon_area`] when taking
/// untrusted polygon input.
pub fn try_spherical_polygon_signed_minor_excess_fast<T>(
    ring: &[T],
    coordinates: impl Copy + Fn(&T) -> (f64, f64),
) -> Result<f64, SphericalPolygonError> {
    let unit_at = |index: usize| {
        let (lon, lat) = coordinates(&ring[index]);
        unit_from_lon_lat(index, lon, lat)
    };
    normalized_signed_minor_excess(raw_spherical_polygon_excess_by_index(ring.len(), unit_at)?)
}

fn try_spherical_polygon_area_from_excess(
    raw: f64,
) -> Result<SphericalArea, SphericalPolygonError> {
    if raw == 0.0 {
        return Err(SphericalPolygonError::DegenerateArea);
    }
    let half_sphere = 2.0 * std::f64::consts::PI;
    let full_sphere = 2.0 * half_sphere;
    let signed_minor = normalized_signed_minor_excess(raw)?;
    let minor = signed_minor.abs();
    Ok(SphericalArea {
        signed_minor_sr: signed_minor,
        minor_sr: minor,
        major_complement_sr: full_sphere - minor,
        oriented_left_sr: raw.rem_euclid(full_sphere),
        winding: if signed_minor > 0.0 {
            SphericalWinding::CounterClockwise
        } else if signed_minor < 0.0 {
            SphericalWinding::Clockwise
        } else {
            SphericalWinding::Indeterminate
        },
    })
}

/// Validate a directed ring and return both spherical complement candidates.
pub fn try_spherical_polygon_area(ring: &[Point]) -> Result<SphericalArea, SphericalPolygonError> {
    try_spherical_polygon_area_from_excess(raw_spherical_polygon_excess(ring)?)
}

/// Same as [`try_spherical_polygon_area`], reading pre-normalized unit-sphere
/// vertices directly to avoid re-running spherical trigonometry on shared vertices.
pub fn try_spherical_polygon_area_from_units(
    vertices: &[[f64; 3]],
) -> Result<SphericalArea, SphericalPolygonError> {
    let count = effective_ring_len(vertices.len(), |index| Ok(vertices[index]))?;
    let ring = &vertices[..count];
    if let Some((first_edge, second_edge)) = ring_has_self_intersection(ring) {
        return Err(SphericalPolygonError::SelfIntersection {
            first_edge,
            second_edge,
        });
    }
    try_spherical_polygon_area_from_excess(raw_spherical_polygon_excess_from_units(ring)?)
}

/// Validated spherical excess on the unit sphere, in steradians.
pub fn try_spherical_polygon_excess(
    ring: &[Point],
    branch: SphericalAreaBranch,
) -> Result<f64, SphericalPolygonError> {
    let area = try_spherical_polygon_area(ring)?;
    Ok(match branch {
        SphericalAreaBranch::Minor => area.minor_sr,
        SphericalAreaBranch::MajorComplement => area.major_complement_sr,
        SphericalAreaBranch::Oriented => area.oriented_left_sr,
        SphericalAreaBranch::SignedMinor => area.signed_minor_sr,
    })
}

fn normalize3(vector: [f64; 3]) -> Option<[f64; 3]> {
    let norm = norm3(vector);
    (norm > 64.0 * f64::EPSILON).then(|| [vector[0] / norm, vector[1] / norm, vector[2] / norm])
}

fn convex_clip_planes(vertices: &[[f64; 3]]) -> Result<ConvexClipPlanes, SphericalPolygonError> {
    let center = normalize3(vertices.iter().fold([0.0; 3], |sum, point| {
        [sum[0] + point[0], sum[1] + point[1], sum[2] + point[2]]
    }))
    .ok_or(SphericalPolygonError::DegenerateArea)?;
    let mut planes = Vec::with_capacity(vertices.len());
    for index in 0..vertices.len() {
        let normal = arc_normal(vertices[index], vertices[(index + 1) % vertices.len()]);
        let length = norm3(normal);
        if !length.is_finite() || length <= 0.0 {
            return Err(SphericalPolygonError::NonConvex { vertex: index });
        }
        let unit_normal = [normal[0] / length, normal[1] / length, normal[2] / length];
        let center_side = dot3(unit_normal, center);
        if !center_side.is_finite() || center_side.abs() <= 64.0 * f64::EPSILON {
            return Err(SphericalPolygonError::NonConvex { vertex: index });
        }
        let sign = center_side.signum();
        if vertices
            .iter()
            .any(|&point| sign * dot3(unit_normal, point) < -1.0e-12)
        {
            return Err(SphericalPolygonError::NonConvex { vertex: index });
        }
        planes.push((unit_normal, sign));
    }
    Ok(planes)
}

type ConvexClipPlane = ([f64; 3], f64);
type ConvexClipPlanes = Vec<ConvexClipPlane>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SphericalPointLocation {
    Outside,
    Boundary,
    Inside,
}

/// Spherical polygon with validation and per-ring geometry cached for repeated
/// overlap tests.
#[derive(Debug)]
pub struct PreparedSphericalPolygon {
    vertices: Vec<[f64; 3]>,
    minor_area_sr: f64,
    /// The longest chord between consecutive vertices: the cell's scale.
    chord_scale: f64,
    convex_planes: std::sync::OnceLock<Result<ConvexClipPlanes, SphericalPolygonError>>,
}

impl PreparedSphericalPolygon {
    /// Validate untrusted lon/lat vertices and cache the expensive unit-vector
    /// conversion and minor area.
    ///
    /// Convexity errors are stored and reported by intersection/overlap calls,
    /// matching the scalar API's historical error order.
    pub fn new(ring: &[Point]) -> Result<Self, SphericalPolygonError> {
        let vertices = checked_spherical_polygon_units(ring, |point| (point.x, point.y))?;
        if let Some((first_edge, second_edge)) = ring_has_self_intersection(&vertices) {
            return Err(SphericalPolygonError::SelfIntersection {
                first_edge,
                second_edge,
            });
        }
        let signed_area =
            normalized_signed_minor_excess(raw_spherical_polygon_excess_from_units(&vertices)?)?;
        let chord_scale = (0..vertices.len())
            .map(|index| {
                let (a, b) = (vertices[index], vertices[(index + 1) % vertices.len()]);
                norm3([b[0] - a[0], b[1] - a[1], b[2] - a[2]])
            })
            .fold(0.0, f64::max);
        Ok(Self {
            vertices,
            minor_area_sr: signed_area.abs(),
            chord_scale,
            convex_planes: std::sync::OnceLock::new(),
        })
    }

    fn convex_planes(&self) -> Result<&[ConvexClipPlane], SphericalPolygonError> {
        self.convex_planes
            .get_or_init(|| convex_clip_planes(&self.vertices))
            .as_deref()
            .map_err(|error| *error)
    }

    pub fn point_location(
        &self,
        point: Point,
    ) -> Result<SphericalPointLocation, SphericalPolygonError> {
        const TOLERANCE: f64 = 1.0e-12;
        let unit = unit_from_lon_lat(0, point.x, point.y)?;
        let mut boundary = false;
        for &(normal, sign) in self.convex_planes()? {
            let normal_len = dot3(normal, normal).sqrt();
            if normal_len <= 0.0 || !normal_len.is_finite() {
                return Err(SphericalPolygonError::DegenerateArea);
            }
            let distance = sign * dot3(normal, unit) / normal_len;
            if distance < -TOLERANCE {
                return Ok(SphericalPointLocation::Outside);
            }
            boundary |= distance.abs() <= TOLERANCE;
        }
        Ok(if boundary {
            SphericalPointLocation::Boundary
        } else {
            SphericalPointLocation::Inside
        })
    }

    /// Fraction of this compact convex cell covered by another prepared convex
    /// cell.
    pub fn overlap_fraction(
        &self,
        clip: &PreparedSphericalPolygon,
    ) -> Result<f64, SphericalPolygonError> {
        let intersection = spherical_convex_intersection_prepared_units(self, clip)?;
        if intersection.len() < 3 {
            return Ok(0.0);
        }
        let area = match raw_spherical_polygon_excess_from_units(&intersection)
            .and_then(normalized_signed_minor_excess)
        {
            Ok(area) => area.abs(),
            Err(SphericalPolygonError::DegenerateArea) => return Ok(0.0),
            Err(error) => return Err(error),
        };
        Ok((area / self.minor_area_sr).clamp(0.0, 1.0))
    }
}

fn great_circle_boundary_intersection(
    start: [f64; 3],
    end: [f64; 3],
    normal: [f64; 3],
    sign: f64,
) -> Option<[f64; 3]> {
    const BOUNDARY_TOLERANCE: f64 = 4.0 * f64::EPSILON;
    let side = |point| sign * dot3(normal, point);
    let start_side = side(start);
    let end_side = side(end);
    if start_side.abs() <= BOUNDARY_TOLERANCE {
        return Some(start);
    }
    if end_side.abs() <= BOUNDARY_TOLERANCE {
        return Some(end);
    }
    if start_side.signum() == end_side.signum() {
        return None;
    }
    let mut intersection = normalize3(cross3(arc_normal(start, end), normal))?;
    if dot3(
        intersection,
        [start[0] + end[0], start[1] + end[1], start[2] + end[2]],
    ) < 0.0
    {
        intersection = [-intersection[0], -intersection[1], -intersection[2]];
    }
    Some(intersection)
}

fn deduplicate_spherical_vertices(vertices: &mut Vec<[f64; 3]>) {
    vertices.dedup_by(|left, right| same_unit_vertex(*left, *right));
    if vertices.len() > 1
        && same_unit_vertex(vertices[0], *vertices.last().expect("non-empty vertices"))
    {
        vertices.pop();
    }
}

fn spherical_convex_intersection_prepared_units(
    subject: &PreparedSphericalPolygon,
    clip: &PreparedSphericalPolygon,
) -> Result<Vec<[f64; 3]>, SphericalPolygonError> {
    // Tolerances are sines of angular distances (the planes have unit
    // normals). Values that suit cells of kilometres are a large part of a
    // 30 m cell -- 1e-14 is 2e-9 of it, and moved its overlaps by 2e-10 --
    // so for small cells they shrink with the smaller cell, down to what the
    // arithmetic can tell apart (guide 11.105): `inside` below about 60 m,
    // `snap` below about 6 km.
    let scale = subject.chord_scale.min(clip.chord_scale);
    let inside = 1.0e-14_f64.min((8.0 * f64::EPSILON).max(1.0e-9 * scale));
    let snap = 1.0e-12_f64.min((16.0 * f64::EPSILON).max(1.0e-9 * scale));
    let mut output = subject.vertices.clone();
    let subject_planes = subject.convex_planes()?;
    let planes = clip.convex_planes()?;
    for &(normal, sign) in planes {
        let input = output;
        output = Vec::new();
        let Some(mut previous) = input.last().copied() else {
            break;
        };
        let mut previous_inside = sign * dot3(normal, previous) >= -inside;
        for current in input {
            let current_inside = sign * dot3(normal, current) >= -inside;
            if current_inside != previous_inside {
                if let Some(intersection) =
                    great_circle_boundary_intersection(previous, current, normal, sign)
                {
                    output.push(intersection);
                }
            }
            if current_inside {
                output.push(current);
            }
            previous = current;
            previous_inside = current_inside;
        }
        deduplicate_spherical_vertices(&mut output);
        if output.len() < 3 {
            return Ok(Vec::new());
        }
    }
    // Snap clipped points onto the clip's own vertices.
    for &clip_vertex in &clip.vertices {
        if subject_planes
            .iter()
            .all(|(normal, sign)| sign * dot3(*normal, clip_vertex) >= 0.0)
        {
            for point in &mut output {
                if point
                    .iter()
                    .zip(clip_vertex)
                    .all(|(point, vertex)| (*point - vertex).abs() <= snap)
                {
                    *point = clip_vertex;
                }
            }
        }
    }
    deduplicate_spherical_vertices(&mut output);
    Ok(output)
}

fn spherical_convex_intersection_units(
    subject: &[Point],
    clip: &[Point],
) -> Result<Vec<[f64; 3]>, SphericalPolygonError> {
    let subject = PreparedSphericalPolygon::new(subject)?;
    let clip = PreparedSphericalPolygon::new(clip)?;
    spherical_convex_intersection_prepared_units(&subject, &clip)
}

/// Exact great-circle half-space clipping for compact convex spherical cells.
pub fn spherical_convex_intersection(
    subject: &[Point],
    clip: &[Point],
) -> Result<Vec<Point>, SphericalPolygonError> {
    Ok(spherical_convex_intersection_units(subject, clip)?
        .into_iter()
        .map(|point| {
            Point::new(
                point[1].atan2(point[0]).to_degrees(),
                point[2].clamp(-1.0, 1.0).asin().to_degrees(),
            )
        })
        .collect())
}

/// Fraction of a compact convex `subject` cell covered by another convex cell.
pub fn spherical_convex_overlap_fraction(
    subject: &[Point],
    clip: &[Point],
) -> Result<f64, SphericalPolygonError> {
    let subject = PreparedSphericalPolygon::new(subject)?;
    let clip = PreparedSphericalPolygon::new(clip)?;
    subject.overlap_fraction(&clip)
}

/// Validated spherical lon/lat polygon area in km².
pub fn try_spherical_polygon_area_km2(
    ring: &[Point],
    branch: SphericalAreaBranch,
) -> Result<f64, SphericalPolygonError> {
    try_spherical_polygon_excess(ring, branch)
        .map(|excess| excess * EARTH_RADIUS_KM * EARTH_RADIUS_KM)
}

/// Signed minor spherical excess on the unit sphere, in steradians.
///
/// This compatibility wrapper preserves the historical `0` for short rings and
/// `NaN` for invalid geometry. New callers should use
/// [`try_spherical_polygon_excess`] to retain structured errors.
pub fn signed_spherical_polygon_excess(ring: &[Point]) -> f64 {
    if ring.len() < 3 {
        0.0
    } else {
        match try_spherical_polygon_excess(ring, SphericalAreaBranch::SignedMinor) {
            Ok(area) => area,
            Err(SphericalPolygonError::DegenerateArea) => 0.0,
            Err(_) => f64::NAN,
        }
    }
}

/// Signed spherical lon/lat polygon area in km², antimeridian-safe.
pub fn signed_spherical_polygon_area_km2(ring: &[Point]) -> f64 {
    signed_spherical_polygon_excess(ring) * EARTH_RADIUS_KM * EARTH_RADIUS_KM
}

/// Unsigned minor-branch spherical lon/lat polygon area in km².
pub fn spherical_polygon_area_km2(ring: &[Point]) -> f64 {
    signed_spherical_polygon_area_km2(ring).abs()
}

/// Port of `MOD_Area_judge:cross_product`.
#[inline]
pub fn cross_product_2d(p1: Point, p2: Point, p3: Point) -> f64 {
    (p2.x - p1.x) * (p3.y - p1.y) - (p2.y - p1.y) * (p3.x - p1.x)
}

/// Bit-exact companion to [`haversine_km`] reusing precomputed radian coordinates and `lat.cos()`.
#[inline]
pub fn haversine_km_from_rad_cos(
    lon1_rad: f64,
    lat1_rad: f64,
    cos_lat1: f64,
    lon2_rad: f64,
    lat2_rad: f64,
    cos_lat2: f64,
) -> f64 {
    let v = ((lat1_rad / 2.0 - lat2_rad / 2.0).sin().powi(2)
        + cos_lat2 * cos_lat1 * (lon1_rad / 2.0 - lon2_rad / 2.0).sin().powi(2))
    .clamp(0.0, 1.0);
    EARTH_RADIUS_KM * 2.0 * v.sqrt().atan2((1.0 - v).sqrt())
}

/// Port of `MOD_Area_judge:haversine`.
///
/// Inputs use the same convention as the Canonical `point_i(2)` arrays:
/// `x = longitude degrees`, `y = latitude degrees`. The return value is km.
pub fn haversine_km(point_i: Point, point_c: Point) -> f64 {
    let px1 = point_i.x.to_radians();
    let py1 = point_i.y.to_radians();
    let px2 = point_c.x.to_radians();
    let py2 = point_c.y.to_radians();
    haversine_km_from_rad_cos(px1, py1, py1.cos(), px2, py2, py2.cos())
}

/// Port of `MOD_Area_judge:is_point_in_circle`.
#[inline]
pub fn is_point_in_circle_km(point: Point, center: Point, center_radius_km: f64) -> bool {
    haversine_km(point, center) <= center_radius_km
}

/// Port of `MOD_Area_judge:is_point_in_convex_polygon`.
///
/// Boundary points are considered inside, matching the Canonical behavior where
/// zero cross products do not flip the sign test.
pub fn is_point_in_convex_polygon(polygon: &[Point], point: Point) -> bool {
    if polygon.len() < 3 {
        return false;
    }

    let mut prev_cross = 0.0;
    for i in 0..polygon.len() {
        let p1 = polygon[i];
        let p2 = polygon[(i + 1) % polygon.len()];
        let cross = cross_product_2d(p1, p2, point);
        if cross != 0.0 {
            if prev_cross == 0.0 {
                prev_cross = cross;
            } else if (prev_cross > 0.0) != (cross > 0.0) {
                return false;
            }
        }
    }
    true
}

pub fn polygon_area(polygon: &[Point]) -> f64 {
    if polygon.len() < 3 {
        return 0.0;
    }
    let mut total = 0.0;
    for (index, point) in polygon.iter().enumerate() {
        let next = polygon[(index + 1) % polygon.len()];
        total += point.x * next.y - next.x * point.y;
    }
    total.abs() * 0.5
}

pub fn clip_convex_polygon(subject: &[Point], clip: &[Point]) -> Vec<Point> {
    if subject.len() < 3
        || clip.len() < 3
        || polygon_area(subject) == 0.0
        || polygon_area(clip) == 0.0
    {
        return Vec::new();
    }
    let mut output = subject.to_vec();
    let clip_ccw = signed_area(clip) >= 0.0;
    for (index, edge_start) in clip.iter().enumerate() {
        let edge_end = clip[(index + 1) % clip.len()];
        let input = output;
        output = Vec::new();
        if input.is_empty() {
            break;
        }
        let mut previous = *input.last().expect("non-empty input polygon");
        for current in input {
            let current_inside = inside(current, *edge_start, edge_end, clip_ccw);
            let previous_inside = inside(previous, *edge_start, edge_end, clip_ccw);
            if current_inside {
                if !previous_inside {
                    output.push(line_intersection(previous, current, *edge_start, edge_end));
                }
                output.push(current);
            } else if previous_inside {
                output.push(line_intersection(previous, current, *edge_start, edge_end));
            }
            previous = current;
        }
    }
    output
}

/// Intersection of two simple polygons as a set of disjoint convex pieces (each a
/// triangle-pair clip). Exact for arbitrary (non-convex) simple polygons via
/// ear-clip triangulation. Empty if they do not overlap. Falls back to a single
/// convex clip if a polygon cannot be triangulated.
pub fn polygon_intersection_pieces(a: &[Point], b: &[Point]) -> Vec<Vec<Point>> {
    let (Some(a_tri), Some(b_tri)) = (triangulate_simple_polygon(a), triangulate_simple_polygon(b))
    else {
        let c = clip_convex_polygon(a, b);
        return if c.len() >= 3 && polygon_area(&c) > 0.0 {
            vec![c]
        } else {
            Vec::new()
        };
    };
    let mut pieces = Vec::new();
    for at in &a_tri {
        for bt in &b_tri {
            let c = clip_convex_polygon(at, bt);
            if c.len() >= 3 && polygon_area(&c) > 0.0 {
                pieces.push(c);
            }
        }
    }
    pieces
}

pub fn intersection_area(a: &[Point], b: &[Point]) -> f64 {
    polygon_intersection_pieces(a, b)
        .iter()
        .map(|p| polygon_area(p))
        .sum()
}

/// x-coordinate of the intersection point of two segments, if they properly cross.
fn segment_intersection_x(p1: Point, p2: Point, p3: Point, p4: Point) -> Option<f64> {
    let d1 = (p2.x - p1.x, p2.y - p1.y);
    let d2 = (p4.x - p3.x, p4.y - p3.y);
    let denom = d1.0 * d2.1 - d1.1 * d2.0;
    if denom.abs() < 1e-15 {
        return None; // parallel / collinear
    }
    let t = ((p3.x - p1.x) * d2.1 - (p3.y - p1.y) * d2.0) / denom;
    let u = ((p3.x - p1.x) * d1.1 - (p3.y - p1.y) * d1.0) / denom;
    if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
        Some(p1.x + t * d1.0)
    } else {
        None
    }
}

/// Exact area of the union of a set of polygons (overlaps counted once), via
/// vertical-slab decomposition + even-odd coverage. Slab boundaries are every
/// vertex x and every edge-edge intersection x, so within a slab the covered length
/// is linear in x and the midpoint rule is exact. Handles arbitrary non-convex
/// simple polygons and the zero-width doubled bridges used to encode close-mask
/// holes; no external GIS dependency.
pub fn polygon_union_area(polygons: &[Vec<Point>]) -> f64 {
    let polys: Vec<&Vec<Point>> = polygons.iter().filter(|p| p.len() >= 3).collect();
    if polys.is_empty() {
        return 0.0;
    }
    let mut edges: Vec<(Point, Point)> = Vec::new();
    let mut xs: Vec<f64> = Vec::new();
    for p in &polys {
        for i in 0..p.len() {
            let a = p[i];
            let b = p[(i + 1) % p.len()];
            edges.push((a, b));
            xs.push(a.x);
        }
    }
    for i in 0..edges.len() {
        for j in (i + 1)..edges.len() {
            if let Some(x) = segment_intersection_x(edges[i].0, edges[i].1, edges[j].0, edges[j].1)
            {
                xs.push(x);
            }
        }
    }
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    xs.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

    let mut area = 0.0;
    for w in xs.windows(2) {
        let (xl, xr) = (w[0], w[1]);
        let width = xr - xl;
        if width <= 1e-15 {
            continue;
        }
        let xm = 0.5 * (xl + xr);
        let mut intervals: Vec<(f64, f64)> = Vec::new();
        for p in &polys {
            let mut ys: Vec<f64> = Vec::new();
            for i in 0..p.len() {
                let a = p[i];
                let b = p[(i + 1) % p.len()];
                if (a.x < xm && xm < b.x) || (b.x < xm && xm < a.x) {
                    let t = (xm - a.x) / (b.x - a.x);
                    ys.push(a.y + t * (b.y - a.y));
                }
            }
            ys.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut k = 0;
            while k + 1 < ys.len() {
                intervals.push((ys[k], ys[k + 1]));
                k += 2;
            }
        }
        intervals.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let mut covered = 0.0;
        let mut cur: Option<(f64, f64)> = None;
        for (s, e) in intervals {
            match cur {
                None => cur = Some((s, e)),
                Some((cs, ce)) => {
                    if s <= ce {
                        cur = Some((cs, ce.max(e)));
                    } else {
                        covered += ce - cs;
                        cur = Some((s, e));
                    }
                }
            }
        }
        if let Some((cs, ce)) = cur {
            covered += ce - cs;
        }
        area += covered * width;
    }
    area
}

/// Exact common area of three even-odd polygon rings.
pub fn polygon_triple_intersection_area_even_odd(
    first: &[Point],
    second: &[Point],
    third: &[Point],
) -> f64 {
    let first = first.to_vec();
    let second = second.to_vec();
    let third = third.to_vec();
    let singles = polygon_union_area(std::slice::from_ref(&first))
        + polygon_union_area(std::slice::from_ref(&second))
        + polygon_union_area(std::slice::from_ref(&third));
    let pairs = polygon_union_area(&[first.clone(), second.clone()])
        + polygon_union_area(&[first.clone(), third.clone()])
        + polygon_union_area(&[second.clone(), third.clone()]);
    (polygon_union_area(&[first, second, third]) + singles - pairs).max(0.0)
}

/// Dissolve a set of axis-aligned boxes `(x0, y0, x1, y1)` (e.g. equal grid cells)
/// into the boundary rings of their union, via directed-edge cancellation + face
/// tracing. Shared full edges between adjacent boxes cancel (opposite directions);
/// remaining edges are traced into closed rings (outer rings CCW / positive signed
/// area, holes CW / negative). Exact + robust for a grid-aligned set (combinatorial,
/// no floating-point area test). Rings touching only at a corner are kept separate.
// The ring-tracing loops inspect `out` (out.get/find) and then mutate it (out.get_mut)
// in the same body, so they cannot be rewritten as `while let` without a borrow clash.
#[allow(clippy::while_let_loop)]
pub fn dissolve_axis_aligned_boxes(boxes: &[(f64, f64, f64, f64)]) -> Vec<Vec<Point>> {
    use std::collections::HashMap;
    type NodeKey = (i64, i64);
    type EdgeCount = HashMap<(NodeKey, NodeKey), i32>;
    let key = |x: f64, y: f64| -> NodeKey { ((x * 1e9).round() as i64, (y * 1e9).round() as i64) };
    let mut edge_count: EdgeCount = HashMap::new();
    let mut pts: HashMap<NodeKey, Point> = HashMap::new();
    let mut add_edge = |a: Point, b: Point, ec: &mut EdgeCount| {
        let (ka, kb) = (key(a.x, a.y), key(b.x, b.y));
        pts.insert(ka, a);
        pts.insert(kb, b);
        if let Some(c) = ec.get_mut(&(kb, ka)) {
            *c -= 1;
            if *c == 0 {
                ec.remove(&(kb, ka));
            }
        } else {
            *ec.entry((ka, kb)).or_insert(0) += 1;
        }
    };
    for &(x0, y0, x1, y1) in boxes {
        if x1 <= x0 || y1 <= y0 {
            continue;
        }
        add_edge(Point::new(x0, y0), Point::new(x1, y0), &mut edge_count); // bottom →
        add_edge(Point::new(x1, y0), Point::new(x1, y1), &mut edge_count); // right ↑
        add_edge(Point::new(x1, y1), Point::new(x0, y1), &mut edge_count); // top ←
        add_edge(Point::new(x0, y1), Point::new(x0, y0), &mut edge_count); // left ↓
    }

    // outgoing edges per node
    let mut out: HashMap<(i64, i64), Vec<(i64, i64)>> = HashMap::new();
    for ((a, b), c) in &edge_count {
        for _ in 0..(*c).max(0) {
            out.entry(*a).or_default().push(*b);
        }
    }

    let ang = |from: (i64, i64), to: (i64, i64)| -> f64 {
        let a = pts[&from];
        let b = pts[&to];
        (b.y - a.y).atan2(b.x - a.x)
    };
    let mut rings: Vec<Vec<Point>> = Vec::new();
    loop {
        let Some(start) = out.iter().find(|(_, v)| !v.is_empty()).map(|(k, _)| *k) else {
            break;
        };
        let mut ring_keys: Vec<(i64, i64)> = Vec::new();
        let mut cur = start;
        let mut prev: Option<(i64, i64)> = None;
        loop {
            let Some(candidates) = out.get(&cur) else {
                break;
            };
            if candidates.is_empty() {
                break;
            }
            // pick the next edge: the first one clockwise from the reverse-incoming
            // direction (left-hand boundary trace). With no incoming edge, take the
            // smallest-angle outgoing edge for determinism.
            let chosen = match prev {
                None => candidates
                    .iter()
                    .copied()
                    .min_by(|x, y| {
                        ang(cur, *x)
                            .partial_cmp(&ang(cur, *y))
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
                    .unwrap(),
                Some(p) => {
                    let rev_in = ang(cur, p);
                    *candidates
                        .iter()
                        .min_by(|x, y| {
                            let dx = (rev_in - ang(cur, **x)).rem_euclid(std::f64::consts::TAU);
                            let dy = (rev_in - ang(cur, **y)).rem_euclid(std::f64::consts::TAU);
                            // smallest positive clockwise delta (treat ~0 as full turn)
                            let norm = |d: f64| if d < 1e-9 { std::f64::consts::TAU } else { d };
                            norm(dx)
                                .partial_cmp(&norm(dy))
                                .unwrap_or(std::cmp::Ordering::Equal)
                        })
                        .unwrap()
                }
            };
            let v = out.get_mut(&cur).unwrap();
            let pos = v.iter().position(|&n| n == chosen).unwrap();
            v.remove(pos);
            ring_keys.push(cur);
            prev = Some(cur);
            cur = chosen;
            if cur == start {
                break;
            }
        }
        if ring_keys.len() >= 3 {
            rings.push(ring_keys.iter().map(|k| pts[k]).collect());
        }
    }
    rings
}

/// Signed area of a ring (positive = CCW). Useful to split union rings into outer
/// rings vs holes.
pub fn signed_ring_area(ring: &[Point]) -> f64 {
    if ring.len() < 3 {
        return 0.0;
    }
    let mut total = 0.0;
    for i in 0..ring.len() {
        let a = ring[i];
        let b = ring[(i + 1) % ring.len()];
        total += a.x * b.y - b.x * a.y;
    }
    total * 0.5
}

#[derive(Clone, Debug, PartialEq)]
pub struct OverlayMask {
    pub feature_id: String,
    pub mask_class: String,
    pub priority: u32,
    pub polygon: Vec<Point>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OverlayCellInput {
    pub cell_id: String,
    pub vertices: Vec<Point>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OverlayCellResult {
    pub cell_id: String,
    pub winning_class: String,
    pub winning_priority: u32,
    pub class_fractions: Vec<(String, f64)>,
    pub source_feature_ids: Vec<String>,
    pub quality_flags: Vec<String>,
}

pub fn overlay_cell(cell_vertices: &[Point], masks: &[OverlayMask]) -> OverlayCellResult {
    use crate::safety::GeometryQualityFlag as Flag;

    // Reject non-finite cell geometry up front: a NaN area would otherwise slip
    // past the `<= 0.0` check below and silently produce bogus fractions.
    if cell_vertices
        .iter()
        .any(|p| !p.x.is_finite() || !p.y.is_finite())
    {
        return OverlayCellResult {
            cell_id: String::new(),
            winning_class: String::new(),
            winning_priority: 0,
            class_fractions: Vec::new(),
            source_feature_ids: Vec::new(),
            quality_flags: vec![Flag::NonFiniteCoordinate.as_str().to_string()],
        };
    }

    let cell_area = polygon_area(cell_vertices);
    if !cell_area.is_finite() || cell_area <= 0.0 {
        // `polygon_area` is unsigned, so a true negative cannot occur here; keep the
        // branch defensive in case the area model changes to a signed one.
        let flag = if cell_area.is_finite() && cell_area < 0.0 {
            Flag::NegativeArea
        } else {
            Flag::ZeroAreaCell
        };
        return OverlayCellResult {
            cell_id: String::new(),
            winning_class: String::new(),
            winning_priority: 0,
            class_fractions: Vec::new(),
            source_feature_ids: Vec::new(),
            quality_flags: vec![flag.as_str().to_string()],
        };
    }

    let mut class_fractions = Vec::<(String, f64)>::new();
    let mut source_feature_ids = Vec::<String>::new();
    let mut contributing_priorities = Vec::<u32>::new();
    let mut winning_class = String::new();
    let mut winning_priority = 0_u32;

    for mask in masks {
        let overlap_area = intersection_area(cell_vertices, &mask.polygon);
        if overlap_area <= 1.0e-12 {
            continue;
        }
        let fraction = (overlap_area / cell_area).min(1.0);
        add_class_fraction(&mut class_fractions, &mask.mask_class, fraction);
        source_feature_ids.push(mask.feature_id.clone());
        contributing_priorities.push(mask.priority);
        if mask.priority >= winning_priority {
            winning_class = mask.mask_class.clone();
            winning_priority = mask.priority;
        }
    }

    if class_fractions.is_empty() {
        return OverlayCellResult {
            cell_id: String::new(),
            winning_class: "UNKNOWN".to_string(),
            winning_priority: 0,
            class_fractions: vec![("UNKNOWN".to_string(), 1.0)],
            source_feature_ids,
            quality_flags: vec![Flag::MissingMask.as_str().to_string()],
        };
    }

    for (_, fraction) in &mut class_fractions {
        *fraction = (*fraction).min(1.0);
    }

    // Ambiguous winner: two or more contributing masks tie at the max priority.
    // (A per-class fraction sum > 1 is legitimate overlap of distinct classes, not
    // an error — use `safety::validate_fraction_partition` for exclusive partitions.)
    let mut quality_flags = Vec::new();
    let tie_at_top = contributing_priorities
        .iter()
        .filter(|&&p| p == winning_priority)
        .count();
    if tie_at_top >= 2 {
        quality_flags.push(Flag::MaskOverlapConflict.as_str().to_string());
    }

    OverlayCellResult {
        cell_id: String::new(),
        winning_class,
        winning_priority,
        class_fractions,
        source_feature_ids,
        quality_flags,
    }
}

pub fn overlay_cells(cells: &[OverlayCellInput], masks: &[OverlayMask]) -> Vec<OverlayCellResult> {
    cells
        .iter()
        .map(|cell| {
            let mut result = overlay_cell(&cell.vertices, masks);
            result.cell_id = cell.cell_id.clone();
            result
        })
        .collect()
}

fn add_class_fraction(class_fractions: &mut Vec<(String, f64)>, mask_class: &str, fraction: f64) {
    if let Some((_, current)) = class_fractions
        .iter_mut()
        .find(|(existing_class, _)| existing_class == mask_class)
    {
        *current += fraction;
    } else {
        class_fractions.push((mask_class.to_string(), fraction));
    }
}

fn signed_area(polygon: &[Point]) -> f64 {
    if polygon.len() < 3 {
        return 0.0;
    }
    let mut total = 0.0;
    for (index, point) in polygon.iter().enumerate() {
        let next = polygon[(index + 1) % polygon.len()];
        total += point.x * next.y - next.x * point.y;
    }
    total * 0.5
}

fn triangulate_simple_polygon(polygon: &[Point]) -> Option<Vec<Vec<Point>>> {
    let mut vertices = normalized_polygon_vertices(polygon);
    if vertices.len() < 3 || signed_area(&vertices).abs() <= 1.0e-12 {
        return None;
    }
    if signed_area(&vertices) < 0.0 {
        vertices.reverse();
    }

    let mut triangles = Vec::<Vec<Point>>::new();
    let mut guard = 0_usize;
    while vertices.len() > 3 {
        guard += 1;
        if guard > polygon.len() * polygon.len().max(1) {
            return None;
        }
        let mut clipped_ear = false;
        for index in 0..vertices.len() {
            let previous = vertices[(index + vertices.len() - 1) % vertices.len()];
            let current = vertices[index];
            let next = vertices[(index + 1) % vertices.len()];
            if !is_convex_ccw_vertex(previous, current, next) {
                continue;
            }
            let triangle = [previous, current, next];
            if vertices.iter().enumerate().any(|(candidate_index, point)| {
                candidate_index != index
                    && candidate_index != (index + vertices.len() - 1) % vertices.len()
                    && candidate_index != (index + 1) % vertices.len()
                    && point_in_triangle_inclusive(*point, triangle)
            }) {
                continue;
            }
            triangles.push(vec![previous, current, next]);
            vertices.remove(index);
            clipped_ear = true;
            break;
        }
        if !clipped_ear {
            return None;
        }
    }
    triangles.push(vertices);
    Some(triangles)
}

fn normalized_polygon_vertices(polygon: &[Point]) -> Vec<Point> {
    let mut vertices = Vec::<Point>::new();
    for point in polygon {
        if point.x.is_finite()
            && point.y.is_finite()
            && vertices
                .last()
                .is_none_or(|last| !points_almost_equal(*last, *point))
        {
            vertices.push(*point);
        }
    }
    if vertices.len() > 1
        && points_almost_equal(
            *vertices.first().expect("non-empty vertices"),
            *vertices.last().expect("non-empty vertices"),
        )
    {
        vertices.pop();
    }
    vertices
}

fn points_almost_equal(left: Point, right: Point) -> bool {
    (left.x - right.x).abs() <= 1.0e-12 && (left.y - right.y).abs() <= 1.0e-12
}

fn is_convex_ccw_vertex(previous: Point, current: Point, next: Point) -> bool {
    cross_product_2d(previous, current, next) > 1.0e-12
}

fn point_in_triangle_inclusive(point: Point, triangle: [Point; 3]) -> bool {
    let a = cross_product_2d(triangle[0], triangle[1], point);
    let b = cross_product_2d(triangle[1], triangle[2], point);
    let c = cross_product_2d(triangle[2], triangle[0], point);
    (a >= -1.0e-12 && b >= -1.0e-12 && c >= -1.0e-12)
        || (a <= 1.0e-12 && b <= 1.0e-12 && c <= 1.0e-12)
}

fn inside(point: Point, edge_start: Point, edge_end: Point, clip_ccw: bool) -> bool {
    let cross = (edge_end.x - edge_start.x) * (point.y - edge_start.y)
        - (edge_end.y - edge_start.y) * (point.x - edge_start.x);
    if clip_ccw {
        cross >= -1.0e-12
    } else {
        cross <= 1.0e-12
    }
}

fn line_intersection(a0: Point, a1: Point, b0: Point, b1: Point) -> Point {
    let denominator = (a0.x - a1.x) * (b0.y - b1.y) - (a0.y - a1.y) * (b0.x - b1.x);
    if denominator.abs() < 1.0e-12 {
        return a1;
    }
    let a_cross = a0.x * a1.y - a0.y * a1.x;
    let b_cross = b0.x * b1.y - b0.y * b1.x;
    Point::new(
        (a_cross * (b0.x - b1.x) - (a0.x - a1.x) * b_cross) / denominator,
        (a_cross * (b0.y - b1.y) - (a0.y - a1.y) * b_cross) / denominator,
    )
}

#[cfg(test)]
mod tests {
    use super::{
        intersection_area, normalize_delta_lon_radians, polygon_area,
        polygon_triple_intersection_area_even_odd, polygon_union_area,
        signed_spherical_polygon_excess, spherical_convex_overlap_fraction,
        spherical_polygon_area_km2, try_spherical_polygon_area, try_spherical_polygon_excess,
        try_spherical_polygon_signed_minor_excess_fast, Point, PreparedSphericalPolygon,
        SphericalAreaBranch, SphericalPointLocation, SphericalPolygonError, SphericalWinding,
        EARTH_RADIUS_KM,
    };
    use super::{ring_edges_touch, ring_has_self_intersection};

    /// The full scan the sweep replaced, kept as its oracle.
    fn self_intersection_by_every_pair(vertices: &[[f64; 3]]) -> Option<(usize, usize)> {
        let n = vertices.len();
        for first in 0..n {
            for second in (first + 1)..n {
                if (first + 1) % n == second || (second + 1) % n == first {
                    continue;
                }
                if ring_edges_touch(vertices, first, second) {
                    return Some((first, second));
                }
            }
        }
        None
    }

    #[test]
    fn the_swept_self_intersection_test_finds_the_pair_every_pair_finds() {
        let unit = |lon: f64, lat: f64| {
            let (lon, lat) = (lon.to_radians(), lat.to_radians());
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
        };
        let mut seed = 12345u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut crossing = 0;
        for case in 0..60 {
            let n = 20 + case * 7;
            // Jittered stars: simple for small jitter, crossing for large.
            let jitter = if case % 2 == 0 { 0.2 } else { 2.5 };
            let ring: Vec<[f64; 3]> = (0..n)
                .map(|k| {
                    // Angular jitter over a few steps makes the ring double
                    // back on itself; small jitter keeps it simple.
                    let t = (k as f64 + jitter * (next() - 0.5) * 2.0) / n as f64
                        * std::f64::consts::TAU;
                    let r = 3.0 + 0.3 * (next() - 0.5);
                    unit(30.0 + r * t.cos(), -10.0 + r * t.sin())
                })
                .collect();
            let expected = self_intersection_by_every_pair(&ring);
            crossing += usize::from(expected.is_some());
            assert_eq!(ring_has_self_intersection(&ring), expected, "case {case}");
        }
        assert!(crossing > 5 && crossing < 55, "{crossing}");
    }
    use std::time::Instant;

    #[test]
    fn longitude_delta_normalization_handles_multiple_turns() {
        let pi = std::f64::consts::PI;
        assert_eq!(normalize_delta_lon_radians(5.0 * pi), pi);
        assert_eq!(normalize_delta_lon_radians(-5.0 * pi), -pi);
        assert!((normalize_delta_lon_radians(8.5 * pi) - 0.5 * pi).abs() < 1.0e-14);
        assert!((normalize_delta_lon_radians(-8.5 * pi) + 0.5 * pi).abs() < 1.0e-14);
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
        vec![
            Point::new(x0, y0),
            Point::new(x1, y0),
            Point::new(x1, y1),
            Point::new(x0, y1),
        ]
    }

    fn legacy_spherical_convex_intersection_units(
        subject: &[Point],
        clip: &[Point],
    ) -> Result<Vec<[f64; 3]>, SphericalPolygonError> {
        super::try_spherical_polygon_excess(subject, SphericalAreaBranch::Minor)?;
        super::try_spherical_polygon_excess(clip, SphericalAreaBranch::Minor)?;
        let mut output =
            super::checked_spherical_polygon_units(subject, |point| (point.x, point.y))?;
        let subject_planes = super::convex_clip_planes(&output)?;
        let clip_vertices =
            super::checked_spherical_polygon_units(clip, |point| (point.x, point.y))?;
        let planes = super::convex_clip_planes(&clip_vertices)?;
        for (normal, sign) in planes {
            let input = output;
            output = Vec::new();
            let Some(mut previous) = input.last().copied() else {
                break;
            };
            let mut previous_inside = sign * super::dot3(normal, previous) >= -1.0e-14;
            for current in input {
                let current_inside = sign * super::dot3(normal, current) >= -1.0e-14;
                if current_inside != previous_inside {
                    if let Some(intersection) =
                        super::great_circle_boundary_intersection(previous, current, normal, sign)
                    {
                        output.push(intersection);
                    }
                }
                if current_inside {
                    output.push(current);
                }
                previous = current;
                previous_inside = current_inside;
            }
            super::deduplicate_spherical_vertices(&mut output);
            if output.len() < 3 {
                return Ok(Vec::new());
            }
        }
        for clip_vertex in clip_vertices {
            if subject_planes
                .iter()
                .all(|(normal, sign)| sign * super::dot3(*normal, clip_vertex) >= 0.0)
            {
                for point in &mut output {
                    if point
                        .iter()
                        .zip(clip_vertex)
                        .all(|(point, vertex)| (*point - vertex).abs() <= 1.0e-12)
                    {
                        *point = clip_vertex;
                    }
                }
            }
        }
        super::deduplicate_spherical_vertices(&mut output);
        Ok(output)
    }

    fn legacy_spherical_convex_overlap_fraction(
        subject: &[Point],
        clip: &[Point],
    ) -> Result<f64, SphericalPolygonError> {
        let subject_area =
            super::try_spherical_polygon_excess(subject, SphericalAreaBranch::Minor)?;
        let intersection = legacy_spherical_convex_intersection_units(subject, clip)?;
        if intersection.len() < 3 {
            return Ok(0.0);
        }
        let area = match super::raw_spherical_polygon_excess_from_units(&intersection)
            .and_then(super::normalized_signed_minor_excess)
        {
            Ok(area) => area.abs(),
            Err(SphericalPolygonError::DegenerateArea) => return Ok(0.0),
            Err(error) => return Err(error),
        };
        Ok((area / subject_area).clamp(0.0, 1.0))
    }

    #[test]
    fn union_area_overlap_disjoint_nested_identical() {
        // overlapping half: |A|+|B|-|A∩B| = 4+4-2 = 6
        let a = rect(0.0, 0.0, 2.0, 2.0);
        let b = rect(1.0, 0.0, 3.0, 2.0);
        assert!((polygon_union_area(&[a.clone(), b.clone()]) - 6.0).abs() < 1e-9);
        // disjoint -> sum
        let far = rect(5.0, 0.0, 7.0, 2.0);
        assert!((polygon_union_area(&[a.clone(), far]) - 8.0).abs() < 1e-9);
        // identical -> single
        assert!((polygon_union_area(&[a.clone(), a.clone()]) - 4.0).abs() < 1e-9);
        // nested -> outer
        let big = rect(0.0, 0.0, 4.0, 4.0);
        let small = rect(1.0, 1.0, 3.0, 3.0);
        assert!((polygon_union_area(&[big, small]) - 16.0).abs() < 1e-9);
        // single polygon -> its own area
        assert!((polygon_union_area(&[a]) - 4.0).abs() < 1e-9);
        // empty
        assert_eq!(polygon_union_area(&[]), 0.0);
    }

    #[test]
    fn dissolve_boxes_into_union_rings() {
        use super::{dissolve_axis_aligned_boxes, signed_ring_area};
        let sum_abs =
            |rings: &[Vec<Point>]| rings.iter().map(|r| signed_ring_area(r).abs()).sum::<f64>();
        let net = |rings: &[Vec<Point>]| rings.iter().map(|r| signed_ring_area(r)).sum::<f64>();

        // single unit box
        let r = dissolve_axis_aligned_boxes(&[(0.0, 0.0, 1.0, 1.0)]);
        assert_eq!(r.len(), 1);
        assert!((signed_ring_area(&r[0]).abs() - 1.0).abs() < 1e-9);

        // 2x2 block of unit cells -> one outer ring, area 4
        let block = [
            (0.0, 0.0, 1.0, 1.0),
            (1.0, 0.0, 2.0, 1.0),
            (0.0, 1.0, 1.0, 2.0),
            (1.0, 1.0, 2.0, 2.0),
        ];
        let r = dissolve_axis_aligned_boxes(&block);
        assert_eq!(r.len(), 1, "2x2 block dissolves to one ring");
        assert!((sum_abs(&r) - 4.0).abs() < 1e-9);

        // 3x3 ring with a hole in the middle -> outer ring + hole ring, net area 8
        let mut donut = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                if i == 1 && j == 1 {
                    continue; // hole
                }
                donut.push((i as f64, j as f64, i as f64 + 1.0, j as f64 + 1.0));
            }
        }
        let r = dissolve_axis_aligned_boxes(&donut);
        assert_eq!(r.len(), 2, "donut -> outer + hole");
        assert!((net(&r) - 8.0).abs() < 1e-9, "net signed area = 9 - 1 = 8");
        // one ring CCW (+), one CW (-)
        assert!(r.iter().any(|x| signed_ring_area(x) > 0.0));
        assert!(r.iter().any(|x| signed_ring_area(x) < 0.0));
    }

    #[test]
    fn union_area_three_overlapping_squares() {
        // chain: [0,2],[1,3],[2,4] each 2x2; union spans x[0,4] fully covered y[0,2] -> 8
        let a = rect(0.0, 0.0, 2.0, 2.0);
        let b = rect(1.0, 0.0, 3.0, 2.0);
        let c = rect(2.0, 0.0, 4.0, 2.0);
        assert!((polygon_union_area(&[a, b, c]) - 8.0).abs() < 1e-9);
    }

    #[test]
    fn even_odd_triple_intersection_preserves_a_doubled_bridge_hole() {
        let bridged_donut = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(4.0, 3.0),
            Point::new(3.0, 3.0),
            Point::new(3.0, 1.0),
            Point::new(1.0, 1.0),
            Point::new(1.0, 3.0),
            Point::new(3.0, 3.0),
            Point::new(4.0, 3.0),
            Point::new(4.0, 4.0),
            Point::new(0.0, 4.0),
        ];
        assert!((polygon_union_area(std::slice::from_ref(&bridged_donut)) - 12.0).abs() < 1e-9);
        assert!(
            (polygon_triple_intersection_area_even_odd(
                &bridged_donut,
                &rect(0.0, 0.0, 2.0, 4.0),
                &rect(0.0, 0.0, 4.0, 2.0),
            ) - 3.0)
                .abs()
                < 1e-9
        );
        assert_eq!(
            polygon_triple_intersection_area_even_odd(
                &bridged_donut,
                &rect(1.25, 1.25, 2.75, 2.75),
                &rect(1.5, 1.5, 2.5, 2.5),
            ),
            0.0
        );
    }

    #[test]
    fn empty_or_short_polygons_have_zero_area() {
        assert_eq!(polygon_area(&[]), 0.0);
        assert_eq!(
            polygon_area(&[Point::new(0.0, 0.0), Point::new(1.0, 1.0)]),
            0.0
        );
    }

    fn wavy_global_ring() -> Vec<Point> {
        (0..240)
            .map(|index| {
                let lon = -180.0 + 1.5 * index as f64;
                let phase = 2.0 * std::f64::consts::PI * index as f64 / 240.0;
                Point::new(lon, -30.0 + 40.0 * (2.0 * phase).sin())
            })
            .collect()
    }

    fn rotated<T: Copy>(items: &[T], start: usize) -> Vec<T> {
        (0..items.len())
            .map(|offset| items[(start + offset) % items.len()])
            .collect()
    }

    #[test]
    fn fast_spherical_signed_minor_excess_normalizes_fan_start() {
        let ring = wavy_global_ring();
        let baseline =
            try_spherical_polygon_signed_minor_excess_fast(&ring, |point| (point.x, point.y))
                .expect("fast area");
        let full = try_spherical_polygon_area(&ring).expect("full area");
        assert!((baseline - full.signed_minor_sr).abs() < 1.0e-12);

        for start in [1, 54, 120, 186, 239] {
            let shifted = rotated(&ring, start);
            let area = try_spherical_polygon_signed_minor_excess_fast(&shifted, |point| {
                (point.x, point.y)
            })
            .unwrap_or_else(|error| panic!("fast area at start {start}: {error}"));
            assert!(
                (area - baseline).abs() < 1.0e-10,
                "same ring changed signed area at start {start}: {baseline} vs {area}"
            );
        }
    }

    #[test]
    fn fast_spherical_signed_minor_excess_rejects_ambiguous_fan_triangle() {
        let ring = [
            Point::new(0.0, 0.0),
            Point::new(90.0, 0.0),
            Point::new(180.0, 0.0),
            Point::new(0.0, 80.0),
        ];
        assert_eq!(
            try_spherical_polygon_signed_minor_excess_fast(&ring, |point| (point.x, point.y)),
            Err(SphericalPolygonError::AmbiguousTriangulation { vertex: 2 })
        );
    }

    #[test]
    fn spherical_area_handles_dateline_and_latitude() {
        let equator = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(1.0, 1.0),
            Point::new(0.0, 1.0),
        ];
        let high_lat = vec![
            Point::new(0.0, 60.0),
            Point::new(1.0, 60.0),
            Point::new(1.0, 61.0),
            Point::new(0.0, 61.0),
        ];
        let dateline = vec![
            Point::new(179.0, 0.0),
            Point::new(-179.0, 0.0),
            Point::new(-179.0, 1.0),
            Point::new(179.0, 1.0),
        ];
        let mut dateline_reversed = dateline.clone();
        dateline_reversed.reverse();

        assert!(spherical_polygon_area_km2(&equator) > spherical_polygon_area_km2(&high_lat));
        assert!(
            (spherical_polygon_area_km2(&dateline) / spherical_polygon_area_km2(&equator) - 2.0)
                .abs()
                < 0.02
        );
        assert!(
            (spherical_polygon_area_km2(&dateline)
                - spherical_polygon_area_km2(&dateline_reversed))
            .abs()
                < 1.0e-9
        );
        assert!(signed_spherical_polygon_excess(&dateline) > 0.0);
        assert!(signed_spherical_polygon_excess(&dateline_reversed) < 0.0);
        assert!(
            (signed_spherical_polygon_excess(&dateline)
                + signed_spherical_polygon_excess(&dateline_reversed))
            .abs()
                < 1.0e-15
        );
    }

    #[test]
    fn spherical_area_uses_minor_branch_for_polar_ring() {
        let mut polar = vec![
            Point::new(0.0, 80.0),
            Point::new(120.0, 80.0),
            Point::new(-120.0, 80.0),
        ];
        let unit_area = spherical_polygon_area_km2(&polar) / (EARTH_RADIUS_KM * EARTH_RADIUS_KM);
        let expected_triangle = 0.03992494515762063;

        assert!(
            (unit_area - expected_triangle).abs() < 1.0e-12,
            "unit area={unit_area}"
        );
        assert!(unit_area < 2.0 * std::f64::consts::PI);

        polar.reverse();
        let reversed = spherical_polygon_area_km2(&polar) / (EARTH_RADIUS_KM * EARTH_RADIUS_KM);
        assert!((reversed - expected_triangle).abs() < 1.0e-12);
    }

    #[test]
    fn structured_spherical_area_distinguishes_minor_major_and_orientation() {
        let mut polar = vec![
            Point::new(0.0, 80.0),
            Point::new(120.0, 80.0),
            Point::new(-120.0, 80.0),
        ];
        let minor = try_spherical_polygon_excess(&polar, SphericalAreaBranch::Minor).unwrap();
        let major =
            try_spherical_polygon_excess(&polar, SphericalAreaBranch::MajorComplement).unwrap();
        let oriented = try_spherical_polygon_excess(&polar, SphericalAreaBranch::Oriented).unwrap();
        assert!((minor - 0.03992494515762063).abs() < 1.0e-12);
        assert!((minor + major - 4.0 * std::f64::consts::PI).abs() < 1.0e-12);
        assert!((oriented - minor).abs() < 1.0e-12);
        let summary = try_spherical_polygon_area(&polar).unwrap();
        assert_eq!(summary.winding, SphericalWinding::CounterClockwise);
        assert!((summary.major_complement_sr - major).abs() < 1.0e-12);

        polar.reverse();
        let reversed = try_spherical_polygon_excess(&polar, SphericalAreaBranch::Oriented).unwrap();
        assert!((reversed - major).abs() < 1.0e-12);
        assert_eq!(
            try_spherical_polygon_area(&polar).unwrap().winding,
            SphericalWinding::Clockwise
        );
    }

    #[test]
    fn structured_spherical_area_rejects_invalid_and_antipodal_edges() {
        assert_eq!(
            try_spherical_polygon_excess(
                &[Point::new(0.0, 0.0), Point::new(1.0, 0.0)],
                SphericalAreaBranch::Minor,
            ),
            Err(SphericalPolygonError::TooFewVertices { found: 2 })
        );
        assert_eq!(
            try_spherical_polygon_excess(
                &[
                    Point::new(0.0, 0.0),
                    Point::new(f64::NAN, 0.0),
                    Point::new(0.0, 1.0),
                ],
                SphericalAreaBranch::Minor,
            ),
            Err(SphericalPolygonError::NonFiniteCoordinate { vertex: 1 })
        );
        assert_eq!(
            try_spherical_polygon_excess(
                &[
                    Point::new(0.0, 0.0),
                    Point::new(180.0, 0.0),
                    Point::new(90.0, 45.0),
                ],
                SphericalAreaBranch::Minor,
            ),
            Err(SphericalPolygonError::AntipodalEdge { start_vertex: 0 })
        );
        assert_eq!(
            try_spherical_polygon_excess(
                &[
                    Point::new(-10.0, -10.0),
                    Point::new(10.0, 10.0),
                    Point::new(-10.0, 10.0),
                    Point::new(10.0, -10.0),
                ],
                SphericalAreaBranch::Minor,
            ),
            Err(SphericalPolygonError::SelfIntersection {
                first_edge: 0,
                second_edge: 2,
            })
        );
        let degenerate = [
            Point::new(0.0, 0.0),
            Point::new(10.0, 0.0),
            Point::new(20.0, 0.0),
        ];
        assert_eq!(
            try_spherical_polygon_excess(&degenerate, SphericalAreaBranch::Minor),
            Err(SphericalPolygonError::DegenerateArea)
        );
        assert_eq!(signed_spherical_polygon_excess(&degenerate), 0.0);
    }

    #[test]
    fn prepared_spherical_overlap_matches_legacy_scalar_oracle() {
        let subjects = [
            vec![
                Point::new(-0.05814442925492627, -23.500064666250225),
                Point::new(-0.031464771249952686, -23.534108783683095),
                Point::new(0.03146477124995411, -23.534108783683095),
                Point::new(0.058144429254925564, -23.50006466625022),
                Point::new(0.031436741222662275, -23.441027570664808),
                Point::new(-0.03143674122266298, -23.441027570664804),
            ],
            vec![
                Point::new(179.25, -0.25),
                Point::new(-179.25, -0.25),
                Point::new(-179.25, 0.25),
                Point::new(179.25, 0.25),
            ],
            vec![
                Point::new(116.595651054282, 89.9381235342476),
                Point::new(180.0, 89.93810311936484),
                Point::new(-116.595651054282, 89.9381235342476),
                Point::new(-63.40434894571801, 89.9381235342476),
                Point::new(-0.0, 89.93810311936484),
                Point::new(63.40434894571801, 89.9381235342476),
            ],
        ];
        let clips = [
            rect(-0.5, -24.0, 0.0, -23.5),
            rect(0.0, -23.5, 0.5, -23.0),
            rect(179.0, -0.5, 180.0, 0.5),
            vec![
                Point::new(-180.0, 89.5),
                Point::new(-179.5, 89.5),
                Point::new(0.0, 90.0),
            ],
        ];

        for subject in &subjects {
            let prepared_subject = PreparedSphericalPolygon::new(subject).unwrap();
            for clip in &clips {
                let legacy = legacy_spherical_convex_overlap_fraction(subject, clip);
                let scalar = spherical_convex_overlap_fraction(subject, clip);
                assert_eq!(scalar, legacy, "scalar changed for {subject:?} / {clip:?}");
                if let Ok(prepared_clip) = PreparedSphericalPolygon::new(clip) {
                    assert_eq!(
                        prepared_subject.overlap_fraction(&prepared_clip),
                        legacy,
                        "prepared changed for {subject:?} / {clip:?}"
                    );
                }
            }
        }
    }

    /// Guide 11.105: the overlaps of 30 m cells add up to the cell. Jittered
    /// hexagons at random places are covered by grids of sources at random
    /// offsets; the sum stays at the `eps / size` floor of unit vectors
    /// (1.4e-11 over 300 such cases). Tolerances fixed in absolute terms on
    /// unnormalized normals left it 1.4e-4 off.
    #[test]
    fn overlaps_of_thirty_metre_cells_add_up_to_the_cell() {
        let mut seed = 987654321u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let cell = |units: &[[f64; 3]]| {
            let ring = units
                .iter()
                .map(|u| Point::new(u[1].atan2(u[0]).to_degrees(), u[2].asin().to_degrees()))
                .collect::<Vec<_>>();
            PreparedSphericalPolygon::new(&ring).unwrap()
        };
        for case in 0..300 {
            let lon = (360.0 * next() - 180.0).to_radians();
            let lat = (150.0 * next() - 75.0).to_radians();
            let origin = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            let east = [-lon.sin(), lon.cos(), 0.0];
            let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
            // Units of 30 m east and north of the origin.
            let at = |x: f64, y: f64| {
                let (x, y) = (x * 30.0 / 6.371e6, y * 30.0 / 6.371e6);
                super::normalize3([
                    origin[0] + x * east[0] + y * north[0],
                    origin[1] + x * east[1] + y * north[1],
                    origin[2] + x * east[2] + y * north[2],
                ])
                .unwrap()
            };
            let turn = next() * std::f64::consts::TAU;
            let hexagon = (0..6)
                .map(|k| {
                    let angle = turn + k as f64 * std::f64::consts::TAU / 6.0;
                    let radius = 1.0 + 0.1 * (next() - 0.5);
                    at(radius * angle.cos(), radius * angle.sin())
                })
                .collect::<Vec<_>>();
            let target = cell(&hexagon);
            let spacing = 0.5 + 0.4 * next();
            let (x0, y0) = (-1.6 - spacing * next(), -1.6 - spacing * next());
            let cells = ((3.2 + spacing) / spacing).ceil() as usize + 1;
            let lattice = (0..=cells)
                .map(|j| {
                    (0..=cells)
                        .map(|i| at(x0 + spacing * i as f64, y0 + spacing * j as f64))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let covered = (0..cells)
                .flat_map(|j| (0..cells).map(move |i| (i, j)))
                .map(|(i, j)| {
                    let source = cell(&[
                        lattice[j][i],
                        lattice[j][i + 1],
                        lattice[j + 1][i + 1],
                        lattice[j + 1][i],
                    ]);
                    target.overlap_fraction(&source).unwrap()
                })
                .sum::<f64>();
            assert!(
                (covered - 1.0).abs() <= 1.0e-10,
                "case {case}: the target is covered {covered:.15} times"
            );
        }
    }

    #[test]
    fn prepared_spherical_polygon_classifies_point_location() {
        let prepared = PreparedSphericalPolygon::new(&rect(0.0, 0.0, 1.0, 1.0)).unwrap();
        assert_eq!(
            prepared.point_location(Point::new(0.5, 0.5)).unwrap(),
            SphericalPointLocation::Inside
        );
        assert_eq!(
            prepared.point_location(Point::new(0.5, 0.0)).unwrap(),
            SphericalPointLocation::Boundary
        );
        assert_eq!(
            prepared.point_location(Point::new(2.0, 0.5)).unwrap(),
            SphericalPointLocation::Outside
        );
    }

    #[test]
    fn prepared_spherical_polygon_preserves_validation_order() {
        let concave = vec![
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(1.0, 1.0),
            Point::new(2.0, 2.0),
            Point::new(0.0, 2.0),
        ];
        let valid = rect(0.0, 0.0, 1.0, 1.0);
        let invalid_clip = vec![
            Point::new(0.0, 0.0),
            Point::new(f64::NAN, 0.0),
            Point::new(0.0, 1.0),
        ];

        let prepared_concave = PreparedSphericalPolygon::new(&concave).unwrap();
        let prepared_valid = PreparedSphericalPolygon::new(&valid).unwrap();
        assert_eq!(
            prepared_concave.overlap_fraction(&prepared_valid),
            Err(SphericalPolygonError::NonConvex { vertex: 1 })
        );
        assert_eq!(
            spherical_convex_overlap_fraction(&concave, &invalid_clip),
            Err(SphericalPolygonError::NonFiniteCoordinate { vertex: 1 })
        );
        assert_eq!(
            spherical_convex_overlap_fraction(&concave, &valid),
            Err(SphericalPolygonError::NonConvex { vertex: 1 })
        );
    }

    #[test]
    #[ignore = "release-only smoke benchmark for reused prepared spherical polygons"]
    fn prepared_spherical_overlap_reuse_benchmark() {
        let subject_points = vec![
            Point::new(-0.05814442925492627, -23.500064666250225),
            Point::new(-0.031464771249952686, -23.534108783683095),
            Point::new(0.03146477124995411, -23.534108783683095),
            Point::new(0.058144429254925564, -23.50006466625022),
            Point::new(0.031436741222662275, -23.441027570664808),
            Point::new(-0.03143674122266298, -23.441027570664804),
        ];
        let subject = PreparedSphericalPolygon::new(&subject_points).unwrap();
        let clips: Vec<Vec<Point>> = (0..200)
            .map(|index| {
                let lon = -0.5 + index as f64 * 0.005;
                rect(lon, -24.0, lon + 0.25, -23.25)
            })
            .collect();

        let scalar_started = Instant::now();
        let scalar_sum = clips
            .iter()
            .map(|clip| legacy_spherical_convex_overlap_fraction(&subject_points, clip).unwrap())
            .sum::<f64>();
        let scalar_elapsed = scalar_started.elapsed();

        let prepared_clips = clips
            .iter()
            .map(|clip| PreparedSphericalPolygon::new(clip).unwrap())
            .collect::<Vec<_>>();
        let prepared_started = Instant::now();
        let prepared_sum = prepared_clips
            .iter()
            .map(|clip| subject.overlap_fraction(clip).unwrap())
            .sum::<f64>();
        let prepared_elapsed = prepared_started.elapsed();

        assert!((scalar_sum - prepared_sum).abs() < 1.0e-12);
        eprintln!("scalar={scalar_elapsed:?} prepared_reused={prepared_elapsed:?}");
    }

    #[test]
    fn spherical_overlap_keeps_narrow_partition_slivers() {
        let coverage = |target: &[(f64, f64)], sources: &[(f64, f64, f64, f64)]| {
            let target = target
                .iter()
                .map(|&(lon, lat)| Point::new(lon, lat))
                .collect::<Vec<_>>();
            sources
                .iter()
                .map(|&(west, south, east, north)| {
                    let source = [
                        Point::new(west, south),
                        Point::new(east, south),
                        Point::new(east, north),
                        Point::new(west, north),
                    ];
                    spherical_convex_overlap_fraction(&target, &source).unwrap()
                })
                .sum::<f64>()
        };
        let low_latitude = [
            (-0.05814442925492627, -23.500064666250225),
            (-0.031464771249952686, -23.534108783683095),
            (0.03146477124995411, -23.534108783683095),
            (0.058144429254925564, -23.50006466625022),
            (0.031436741222662275, -23.441027570664808),
            (-0.03143674122266298, -23.441027570664804),
        ];
        let low_latitude_sources = [
            (-0.5, -24.0, 0.0, -23.5),
            (0.0, -24.0, 0.5, -23.5),
            (-0.5, -23.5, 0.0, -23.0),
            (0.0, -23.5, 0.5, -23.0),
        ];
        let high_latitude = [
            (-121.22806925981378, -63.487115663405426),
            (-121.24656353669106, -63.547140554187),
            (-121.12225617568596, -63.58454445058305),
            (-121.01425375158166, -63.56118347800233),
            (-120.99623637332131, -63.50112108113147),
            (-121.12033150457974, -63.46383063767627),
        ];
        let high_latitude_sources = [
            (-121.5, -64.0, -121.0, -63.5),
            (-121.0, -64.0, -120.5, -63.5),
            (-121.5, -63.5, -121.0, -63.0),
            (-121.0, -63.5, -120.5, -63.0),
        ];
        let grid_vertex = [
            (-43.07239715795721, 23.9883308622513),
            (-42.99810428014891, 23.996373690182917),
            (-42.9703838852658, 24.056793743389697),
            (-43.012751391355195, 24.109460548837014),
            (-43.087110494724854, 24.10141045178719),
            (-43.11478492077168, 24.040970851954917),
        ];
        let grid_vertex_sources = [
            (-43.5, 23.5, -43.0, 24.0),
            (-43.0, 23.5, -42.5, 24.0),
            (-43.5, 24.0, -43.0, 24.5),
            (-43.0, 24.0, -42.5, 24.5),
        ];

        for (target, sources) in [
            (&low_latitude[..], &low_latitude_sources[..]),
            (&high_latitude[..], &high_latitude_sources[..]),
            (&grid_vertex[..], &grid_vertex_sources[..]),
        ] {
            let covered = coverage(target, sources);
            assert!((covered - 1.0).abs() < 1.0e-11, "coverage={covered}");
        }

        let polar_target = [
            (116.595651054282, 89.9381235342476),
            (180.0, 89.93810311936484),
            (-116.595651054282, 89.9381235342476),
            (-63.40434894571801, 89.9381235342476),
            (-0.0, 89.93810311936484),
            (63.40434894571801, 89.9381235342476),
        ]
        .map(|(lon, lat)| Point::new(lon, lat));
        let polar_coverage = (0..720)
            .map(|index| {
                let west = -180.0 + f64::from(index) * 0.5;
                let source = [
                    Point::new(west, 89.5),
                    Point::new(west + 0.5, 89.5),
                    Point::new(0.0, 90.0),
                ];
                spherical_convex_overlap_fraction(&polar_target, &source).unwrap()
            })
            .sum::<f64>();
        assert!(
            (polar_coverage - 1.0).abs() < 1.0e-11,
            "coverage={polar_coverage}"
        );
    }

    #[test]
    fn nested_rectangle_intersection_keeps_inner_area() {
        let outer = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(4.0, 4.0),
            Point::new(0.0, 4.0),
        ];
        let inner = vec![
            Point::new(1.0, 1.0),
            Point::new(2.0, 1.0),
            Point::new(2.0, 2.0),
            Point::new(1.0, 2.0),
        ];

        assert_eq!(intersection_area(&outer, &inner), 1.0);
    }

    #[test]
    fn convex_clip_planes_accept_meter_scale_spherical_triangle() {
        let deg = (1.0 / 6_371_220.0_f64).to_degrees();
        let poly = [
            Point::new(0.0, 0.0),
            Point::new(deg, 0.0),
            Point::new(0.0, deg),
        ];
        let area = spherical_convex_overlap_fraction(&poly, &poly)
            .expect("1 m spherical triangle must not fail non-convexity scale threshold");
        assert!((area - 1.0).abs() < 1e-9);
    }
}

/// Port of `MOD_Area_judge:ray_segment_intersect`.
///
/// Canonical returns the ray start longitude as a sentinel for no intersection.
/// Rust exposes that sentinel as `None` while keeping the same intersection math.
pub fn ray_segment_intersection_lon(
    ray_start: Point,
    lat1: f64,
    lon1: f64,
    lat2: f64,
    lon2: f64,
) -> Option<f64> {
    let lon_p = ray_start.x;
    let lat_p = ray_start.y;

    // Half-open endpoint rule: a vertex lying on the ray belongs to exactly
    // one of its two incident edges, preventing a double crossing that breaks
    // even-odd parity.
    if (lat1 > lat_p) == (lat2 > lat_p) {
        return None;
    }

    let lon_intersect = lon1 + (lat_p - lat1) * (lon2 - lon1) / (lat2 - lat1);
    if lon_intersect == lon_p {
        None
    } else {
        Some(lon_intersect)
    }
}

/// Port of `MOD_Area_judge:cross_product2`.
#[inline]
pub fn cross_product_components(x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    x1 * y2 - x2 * y1
}

/// Port of `MOD_Area_judge:segments_intersect`.
///
/// This intentionally uses the strict Canonical rule (`< 0` products), so
/// endpoint touches and collinear overlaps are not intersections.
pub fn segments_intersect_strict(a1: Point, a2: Point, b1: Point, b2: Point) -> bool {
    let cp1 = cross_product_components(a2.x - a1.x, a2.y - a1.y, b1.x - a1.x, b1.y - a1.y);
    let cp2 = cross_product_components(a2.x - a1.x, a2.y - a1.y, b2.x - a1.x, b2.y - a1.y);
    let cp3 = cross_product_components(b2.x - b1.x, b2.y - b1.y, a1.x - b1.x, a1.y - b1.y);
    let cp4 = cross_product_components(b2.x - b1.x, b2.y - b1.y, a2.x - b1.x, a2.y - b1.y);
    cp1 * cp2 < 0.0 && cp3 * cp4 < 0.0
}

/// First crossing reported by `MOD_Area_judge:check_self_intersection`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AreaJudgeSelfIntersection {
    pub first_segment_id: usize,
    pub second_segment_id: usize,
    pub first_segment: [Point; 2],
    pub second_segment: [Point; 2],
}

/// Return-value wrapper for `MOD_Area_judge:check_self_intersection`.
///
/// Canonical closes the polygon by appending point 1 at `close_num + 1`, scans
/// `i = 1..close_num-2` and `j = i+2..close_num`, prints both segment ids and
/// endpoints, then stops on the first strict intersection.  Rust preserves the
/// one-based segment ids and endpoint payload as data so callers can turn it
/// into an error without terminating the process.
pub fn area_judge_first_self_intersection_one_based(
    close_points: &[Point],
) -> Option<AreaJudgeSelfIntersection> {
    let close_num = close_points.len();
    if close_num < 3 {
        return None;
    }

    for i in 0..=(close_num - 3) {
        let first_segment = [close_points[i], close_points[i + 1]];
        for j in (i + 2)..close_num {
            let second_segment = [
                close_points[j],
                if j + 1 == close_num {
                    close_points[0]
                } else {
                    close_points[j + 1]
                },
            ];
            if segments_intersect_strict(
                first_segment[0],
                first_segment[1],
                second_segment[0],
                second_segment[1],
            ) {
                return Some(AreaJudgeSelfIntersection {
                    first_segment_id: i + 1,
                    second_segment_id: j + 1,
                    first_segment,
                    second_segment,
                });
            }
        }
    }

    None
}

/// Port of `MOD_Area_judge:CheckCrossing`.
///
/// This shifts longitudes by 180 degrees when a closed polygon crosses the
/// dateline so ray-intersection intervals can be processed on a continuous axis.
pub fn shift_longitudes_for_dateline_crossing(points: &[Point]) -> Vec<Point> {
    points
        .iter()
        .map(|point| {
            let shifted_lon = if point.x < 0.0 {
                point.x + 180.0
            } else {
                point.x - 180.0
            };
            Point::new(shifted_lon, point.y)
        })
        .collect()
}

#[cfg(test)]
mod spherical_area_fast_tests {
    use super::{
        try_spherical_polygon_area, try_spherical_polygon_area_from_units, unit_from_lon_lat,
        Point, SphericalPolygonError,
    };

    fn assert_area_matches_bit_exact(ring: &[Point]) {
        let units: Vec<[f64; 3]> = ring
            .iter()
            .enumerate()
            .map(|(i, p)| unit_from_lon_lat(i, p.x, p.y).unwrap())
            .collect();
        let expected = try_spherical_polygon_area(ring);
        let actual = try_spherical_polygon_area_from_units(&units);
        match (expected, actual) {
            (Ok(a), Ok(b)) => {
                assert_eq!(a.signed_minor_sr.to_bits(), b.signed_minor_sr.to_bits());
                assert_eq!(a.minor_sr.to_bits(), b.minor_sr.to_bits());
                assert_eq!(
                    a.major_complement_sr.to_bits(),
                    b.major_complement_sr.to_bits()
                );
                assert_eq!(a.oriented_left_sr.to_bits(), b.oriented_left_sr.to_bits());
                assert_eq!(a.winding, b.winding);
            }
            (Err(ea), Err(eb)) => assert_eq!(ea, eb),
            (ea, eb) => panic!("mismatch: {ea:?} vs {eb:?}"),
        }
    }

    #[test]
    fn from_units_matches_lonlat_bit_exact_and_detects_bowtie() {
        let hex_ccw = vec![
            Point::new(1.0, 0.0),
            Point::new(0.5, 0.866),
            Point::new(-0.5, 0.866),
            Point::new(-1.0, 0.0),
            Point::new(-0.5, -0.866),
            Point::new(0.5, -0.866),
        ];
        assert_area_matches_bit_exact(&hex_ccw);
        let mut hex_cw = hex_ccw.clone();
        hex_cw.reverse();
        assert_area_matches_bit_exact(&hex_cw);
        let mut hex_closed = hex_ccw.clone();
        hex_closed.push(hex_ccw[0]);
        assert_area_matches_bit_exact(&hex_closed);

        let bowtie = vec![
            Point::new(0.0, 0.0),
            Point::new(2.0, 2.0),
            Point::new(2.0, 0.0),
            Point::new(0.0, 2.0),
        ];
        assert!(matches!(
            try_spherical_polygon_area(&bowtie),
            Err(SphericalPolygonError::SelfIntersection {
                first_edge: 0,
                second_edge: 2
            })
        ));
        assert_area_matches_bit_exact(&bowtie);

        let antipodal = vec![
            Point::new(0.0, 0.0),
            Point::new(180.0, 0.0),
            Point::new(0.0, 1.0),
        ];
        assert_area_matches_bit_exact(&antipodal);
    }

    #[test]
    fn haversine_rad_cos_and_self_intersection_hemisphere_match_reference() {
        use super::{
            haversine_km, haversine_km_from_rad_cos, ring_edges_touch, ring_has_self_intersection,
            unit_from_lon_lat,
        };
        let pairs = [
            (Point::new(113.5, 22.3), Point::new(113.5003, 22.3002)),
            (Point::new(179.99, -89.99), Point::new(-179.99, 89.99)),
            (Point::new(-180.0, 0.0), Point::new(180.0, 0.0)),
            (Point::new(0.0, 45.0), Point::new(12.345, -31.25)),
        ];
        for (a, b) in pairs {
            let expected = haversine_km(a, b);
            let lon1 = a.x.to_radians();
            let lat1 = a.y.to_radians();
            let lon2 = b.x.to_radians();
            let lat2 = b.y.to_radians();
            let actual = haversine_km_from_rad_cos(lon1, lat1, lat1.cos(), lon2, lat2, lat2.cos());
            assert_eq!(actual.to_bits(), expected.to_bits());
        }

        // Verify ring_has_self_intersection (with hemisphere early reject) matches brute-force ring_edges_touch.
        let cases = vec![
            vec![
                Point::new(0.0, 0.0),
                Point::new(0.003, 0.0),
                Point::new(0.0045, 0.0025),
                Point::new(0.003, 0.005),
                Point::new(0.0, 0.005),
                Point::new(-0.0015, 0.0025),
            ],
            vec![
                Point::new(0.0, 0.0),
                Point::new(2.0, 2.0),
                Point::new(2.0, 0.0),
                Point::new(0.0, 2.0),
                Point::new(1.0, -1.0),
            ],
            vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(1.0, 1.0),
                Point::new(0.5, 0.0),
                Point::new(0.0, 1.0),
            ],
        ];
        for ring in cases {
            let units: Vec<[f64; 3]> = ring
                .iter()
                .enumerate()
                .map(|(i, p)| unit_from_lon_lat(i, p.x, p.y).unwrap())
                .collect();
            let mut expected = None;
            'outer: for first in 0..units.len() {
                for second in (first + 2)..units.len() {
                    if first == 0 && second + 1 == units.len() {
                        continue;
                    }
                    if ring_edges_touch(&units, first, second) {
                        expected = Some((first, second));
                        break 'outer;
                    }
                }
            }
            assert_eq!(ring_has_self_intersection(&units), expected);
        }
    }
}
