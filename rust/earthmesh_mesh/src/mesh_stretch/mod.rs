//! Concentrate a spherical grid's resolution without changing its topology.
//!
//! Some model formats cannot take the degree-5/degree-7 vertex pairs every
//! local refinement introduces: ICON allows at most six edges per vertex, and
//! on a closed sphere that leaves an icosahedral grid as the only choice
//! (guide 11.76). What such a format can still take is the same grid with its
//! vertices moved -- finer toward the demand, coarser away from it, the vertex
//! count and every connection unchanged.
//!
//! The move is the Schmidt transformation the stretched global models use:
//! project from the point opposite a focus onto the plane through the focus,
//! shrink that plane by the stretch factor `c`, and project back. It is a
//! Moebius map of the sphere, so it is conformal -- every small triangle keeps
//! its angles -- and the local mesh size becomes
//! `((c^2 + 1) - (c^2 - 1) cos(psi)) / (2c)` of what it was, at angle `psi`
//! from the focus: `1/c` at the focus, `c` opposite it. One focus, smooth:
//! a demand gathered in one area is served, one spread over the globe is not,
//! and the reconciliation says so.
//!
//! A spring relaxation toward per-vertex sizes was tried first: relaxed as
//! asked, a spring network reaches only about 1.6 of a requested 2x (it cannot
//! sit at every rest length at once), and re-aiming the rest lengths to close
//! the gap folded triangles to 0-180 degrees (guide 11.79).

/// A unit vector.
type P = [f64; 3];

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: P) -> Option<P> {
    let n = dot(a, a).sqrt();
    (n.is_finite() && n > 0.0).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

/// Local mesh size after a Schmidt stretch by `factor`, relative to before,
/// at `angle` (radians) from the focus.
pub fn schmidt_local_scale(angle: f64, factor: f64) -> f64 {
    let half_sin = (0.5 * angle).sin();
    let half_cos = (0.5 * angle).cos();
    factor * half_sin * half_sin + (half_cos * half_cos) / factor
}

/// Move unit vectors `points` by the Schmidt transformation toward `focus`
/// (a unit vector) with stretch `factor >= 1`. `factor == 1` changes nothing.
pub fn schmidt_stretch(points: &mut [P], focus: P, factor: f64) {
    if !(factor.is_finite() && factor > 1.0) {
        return;
    }
    let Some(f) = unit(focus) else {
        return;
    };
    // An orthonormal frame with `f` as its pole.
    let helper = if f[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let Some(e1) = unit(cross(f, helper)) else {
        return;
    };
    let e2 = cross(f, e1);
    for point in points.iter_mut() {
        let (x, y, z) = (dot(*point, e1), dot(*point, e2), dot(*point, f));
        // Stereographic from the antipode -f; the antipode itself stays.
        if 1.0 + z <= f64::EPSILON {
            continue;
        }
        let (u, v) = (x / (1.0 + z) / factor, y / (1.0 + z) / factor);
        let r2 = u * u + v * v;
        let (nx, ny, nz) = (
            2.0 * u / (1.0 + r2),
            2.0 * v / (1.0 + r2),
            (1.0 - r2) / (1.0 + r2),
        );
        *point = [
            nx * e1[0] + ny * e2[0] + nz * f[0],
            nx * e1[1] + ny * e2[1] + nz * f[1],
            nx * e1[2] + ny * e2[2] + nz * f[2],
        ];
    }
}

/// Where to put the focus and how hard to stretch, from each vertex's target
/// depth. The factor is `2^deepest`, so the focus reaches the deepest level
/// asked, capped at `max_factor`; `None` when nothing is demanded.
///
/// The focus is the place that serves the most demand, weighted by `4^L - 1`
/// (the cells a depth-L demand adds): no factor refines a point more than
/// `asin(2^-L)` from the focus to its level L, so each demanded point counts
/// only within that reach. Among the demanded points, the one whose reach
/// takes in the most weight wins, and the focus moves to the weighted mean
/// direction of what it serves while that serves no less. A demand gathered
/// in one area lands where the plain weighted mean did. One split between
/// Tibet and the Andes put the plain mean in North Africa, where it served
/// neither, and a scattered DEM-roughness demand put it on the Kazakh steppe.
pub fn schmidt_focus_for_levels(
    points: &[P],
    levels: &[usize],
    max_factor: f64,
) -> Option<(P, f64)> {
    // (direction, weight, cosine of the reach)
    let demanded: Vec<(P, f64, f64)> = points
        .iter()
        .zip(levels)
        .filter(|&(_, &level)| level > 0)
        .filter_map(|(&point, &level)| {
            let level = level.min(16);
            let reach = (0.5f64.powi(level as i32)).asin();
            Some((unit(point)?, 4f64.powi(level as i32) - 1.0, reach.cos()))
        })
        .collect();
    let deepest = levels.iter().copied().max().unwrap_or(0);
    if deepest == 0 || demanded.is_empty() {
        return None;
    }
    // The weight a focus serves, and its weighted direction.
    let served = |focus: P| -> (f64, P) {
        let mut weight = 0.0;
        let mut sum = [0.0; 3];
        for &(point, w, reach_cos) in &demanded {
            if dot(focus, point) >= reach_cos {
                weight += w;
                for k in 0..3 {
                    sum[k] += w * point[k];
                }
            }
        }
        (weight, sum)
    };
    // Every demanded point is a candidate, thinned to a few thousand: the
    // demand is a handful of areas, and each holds many of them.
    let stride = demanded.len().div_ceil(2048).max(1);
    let mut best: Option<(f64, P, P)> = None;
    for &(candidate, _, _) in demanded.iter().step_by(stride) {
        let (weight, sum) = served(candidate);
        if best.is_none_or(|(served_weight, _, _)| weight > served_weight) {
            best = Some((weight, candidate, sum));
        }
    }
    let (mut weight, mut focus, mut sum) = best?;
    for _ in 0..8 {
        let Some(mean) = unit(sum) else {
            break;
        };
        let (mean_weight, mean_sum) = served(mean);
        if mean_weight < weight || dot(mean, focus) > 1.0 - 1.0e-15 {
            if mean_weight >= weight {
                focus = mean;
            }
            break;
        }
        (weight, focus, sum) = (mean_weight, mean, mean_sum);
    }
    let factor = 2f64.powi(deepest.min(16) as i32).min(max_factor.max(1.0));
    Some((focus, factor))
}

/// The stretch factor a demand needs, and the part of it one focus cannot
/// serve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SchmidtFactor {
    /// The smallest factor that makes every reachable demanded point at least
    /// `2^level` finer, capped.
    pub factor: f64,
    /// Demanded points no factor can serve from this focus.
    pub unreachable: usize,
    /// Individually reachable demanded points whose upper root `c_max` is
    /// exceeded by the joint `factor` required by other points.
    pub jointly_unmet: usize,
    /// The farthest of them from the focus, in degrees (0 when none); the
    /// margin is not included.
    pub farthest_unreachable_deg: f64,
    /// Whether the cap, not the demand, set the factor.
    pub capped: bool,
}

/// The smallest stretch factor `c` with `schmidt_local_scale(angle, c) <=
/// 2^-level` at every demanded point, each taken `margin` radians farther
/// from the focus than it is so the cells over its edge are served too.
///
/// `2^deepest` is enough only at the focus itself: the scale grows away from
/// it, so a demand of any extent needs more (guide 11.79). With `s = 2^-L`,
/// the condition is `c^2 (1 - cos a) - 2 s c + (1 + cos a) <= 0`, whose
/// least root is `(s - sqrt(s^2 - sin^2 a)) / (1 - cos a)`. It has no root
/// when `sin a > s`: no factor refines a point more than `asin(2^-L)` from
/// the focus to level `L` (30 degrees for level 1, 14.5 for 2, 7.2 for 3);
/// such points are counted as unreachable instead.
pub fn schmidt_factor_for_levels(
    points: &[P],
    levels: &[usize],
    focus: P,
    margin: f64,
    cap: f64,
) -> SchmidtFactor {
    let scales = levels
        .iter()
        .map(|&level| {
            if level == 0 {
                f64::INFINITY
            } else {
                2f64.powi(-(level.min(60) as i32))
            }
        })
        .collect::<Vec<_>>();
    schmidt_factor_for_scales(points, &scales, focus, margin, cap)
}

/// [`schmidt_factor_for_levels`] for any target scale: the smallest factor
/// with `schmidt_local_scale(angle, c) <= scale` at every point whose scale
/// is below 1. A mother `m` times finer than the base serves a level-`L`
/// point at scale `m / 2^L`, which is not a power of two when `m` is not;
/// a point at scale 1 or more asks nothing of the stretch.
pub fn schmidt_factor_for_scales(
    points: &[P],
    scales: &[f64],
    focus: P,
    margin: f64,
    cap: f64,
) -> SchmidtFactor {
    let mut factor = 1.0f64;
    let mut unreachable = 0usize;
    let mut farthest = 0.0f64;
    let f = unit(focus);
    for (point, &s) in points.iter().zip(scales) {
        if s.is_nan() || s >= 1.0 {
            continue;
        }
        let Some(f) = f else {
            unreachable += 1;
            continue;
        };
        let distance = dot(*point, f).clamp(-1.0, 1.0).acos();
        let angle = distance + margin.max(0.0);
        let sin = angle.sin();
        if angle >= std::f64::consts::FRAC_PI_2 || sin > s {
            unreachable += 1;
            farthest = farthest.max(distance.to_degrees());
            continue;
        }
        let disc = ((s - sin) * (s + sin)).max(0.0).sqrt();
        let needed = (1.0 + angle.cos()) / (s + disc);
        factor = factor.max(needed);
    }
    let jointly_unmet = match f {
        Some(f) => points
            .iter()
            .zip(scales)
            .filter(|(point, &s)| {
                if s.is_nan() || s >= 1.0 {
                    return false;
                }
                let angle = dot(**point, f).clamp(-1.0, 1.0).acos() + margin.max(0.0);
                let sin = angle.sin();
                if angle >= std::f64::consts::FRAC_PI_2 || sin > s {
                    return false;
                }
                let half_sin = (0.5 * angle).sin();
                if half_sin <= 0.0 {
                    return false;
                }
                let disc = ((s - sin) * (s + sin)).max(0.0).sqrt();
                let c_max = (s + disc) / (2.0 * half_sin * half_sin);
                factor > c_max && schmidt_local_scale(angle, factor) > s * (1.0 + 1e-12)
            })
            .count(),
        None => 0,
    };
    let cap = cap.max(1.0);
    SchmidtFactor {
        factor: factor.min(cap),
        unreachable,
        jointly_unmet,
        farthest_unreachable_deg: farthest,
        capped: factor > cap,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{spherical_triangle_angles_deg, MeshState, TriangularMesh};

    fn icosahedral(nxp: usize) -> (Vec<P>, Vec<[usize; 3]>) {
        let mesh = TriangularMesh::from_icosahedron(nxp, 0, 1.0, 0.25).unwrap();
        let state = MeshState::from_triangular_mesh(&mesh).unwrap();
        let points = state
            .vertices()
            .iter()
            // Placeholder slots are zero; they are in no face.
            .map(|p| unit([p.x, p.y, p.z]).unwrap_or([0.0; 3]))
            .collect::<Vec<_>>();
        let faces = state
            .active_triangle_slots()
            .map(|face| state.triangles()[face])
            .collect::<Vec<_>>();
        (points, faces)
    }

    fn edge(a: P, b: P) -> f64 {
        dot(a, b).clamp(-1.0, 1.0).acos()
    }

    /// Mean edge (radians) of the faces whose centroid lies within `within`
    /// of `centre` (or beyond it).
    fn mean_edge(points: &[P], faces: &[[usize; 3]], centre: P, within: f64, inside: bool) -> f64 {
        let (mut total, mut count) = (0.0, 0usize);
        for &[a, b, c] in faces {
            let mid = unit([
                points[a][0] + points[b][0] + points[c][0],
                points[a][1] + points[b][1] + points[c][1],
                points[a][2] + points[b][2] + points[c][2],
            ])
            .unwrap();
            if (edge(mid, centre) < within) == inside {
                total += edge(points[a], points[b])
                    + edge(points[b], points[c])
                    + edge(points[c], points[a]);
                count += 3;
            }
        }
        total / count as f64
    }

    #[test]
    fn the_stretch_is_the_factor_at_the_focus_and_its_inverse_opposite() {
        let (mut points, faces) = icosahedral(16);
        let before = points.clone();
        let focus = unit([0.3, -0.5, 0.8]).unwrap();
        let opposite = [-focus[0], -focus[1], -focus[2]];
        let near = 12f64.to_radians();
        let (focus_before, far_before) = (
            mean_edge(&before, &faces, focus, near, true),
            mean_edge(&before, &faces, opposite, near, true),
        );
        schmidt_stretch(&mut points, focus, 3.0);
        let focus_after = mean_edge(&points, &faces, focus, near / 3.0, true);
        let far_after = mean_edge(&points, &faces, opposite, near * 3.0, true);
        let at_focus = focus_after / focus_before;
        let opposite_scale = far_after / far_before;
        assert!(
            (at_focus - 1.0 / 3.0).abs() < 0.03,
            "focus scale {at_focus}"
        );
        assert!(
            (opposite_scale - 3.0).abs() < 0.3,
            "opposite scale {opposite_scale}"
        );
        assert!((schmidt_local_scale(0.0, 3.0) - 1.0 / 3.0).abs() < 1e-12);
        assert!((schmidt_local_scale(std::f64::consts::PI, 3.0) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn the_stretch_keeps_every_triangle_and_its_angles() {
        let (mut points, faces) = icosahedral(16);
        let angles = |points: &[P]| {
            faces
                .iter()
                .flat_map(|&face| spherical_triangle_angles_deg(face.map(|v| points[v])))
                .fold((180.0_f64, 0.0_f64), |(lo, hi), a| (lo.min(a), hi.max(a)))
        };
        let before = angles(&points);
        let orientation = |points: &[P], [a, b, c]: [usize; 3]| {
            let (pa, pb, pc) = (points[a], points[b], points[c]);
            dot(
                cross(
                    [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]],
                    [pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]],
                ),
                pa,
            )
        };
        let signs = faces
            .iter()
            .map(|&f| orientation(&points, f).signum())
            .collect::<Vec<_>>();
        schmidt_stretch(&mut points, unit([1.0, 1.0, 0.2]).unwrap(), 4.0);
        let after = angles(&points);
        for (&face, &sign) in faces.iter().zip(&signs) {
            assert!(
                orientation(&points, face) * sign > 0.0,
                "a triangle turned over"
            );
        }
        // Conformal: small triangles keep their angles up to the change of the
        // size field across one triangle -- about 4 degrees at a factor of 4 on
        // NXP 16 (48.3-72.0 -> 45.0-76.8), well inside the 35-85 contract.
        assert!(
            after.0 > before.0 - 6.0 && after.1 < before.1 + 6.0,
            "{before:?} -> {after:?}"
        );
        assert!(after.0 > 40.0 && after.1 < 80.0, "{after:?}");
    }

    #[test]
    fn the_focus_follows_the_deepest_demand_and_the_factor_its_depth() {
        let points = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (focus, factor) = schmidt_focus_for_levels(&points, &[2, 0, 0], 16.0).unwrap();
        assert_eq!(focus, [1.0, 0.0, 0.0]);
        assert_eq!(factor, 4.0);
        // Two level-3 demands 90 degrees apart: each reaches 7.2 degrees, so
        // the point between them serves neither. The focus takes one.
        let (focus, factor) = schmidt_focus_for_levels(&points, &[3, 3, 0], 4.0).unwrap();
        assert!(
            focus == [1.0, 0.0, 0.0] || focus == [0.0, 1.0, 0.0],
            "{focus:?}"
        );
        assert_eq!(factor, 4.0, "capped");
        assert!(schmidt_focus_for_levels(&points, &[0, 0, 0], 16.0).is_none());
    }

    #[test]
    fn the_focus_lands_on_the_larger_of_two_far_demands_not_between_them() {
        // Tibet (90E 33N) and the Andes (70W 20S), a cap of points each; the
        // Andes cap is the larger. The plain weighted mean of both lies
        // between them, where neither is in reach.
        let at = |lon: f64, lat: f64| -> P {
            let (lon, lat) = (lon.to_radians(), lat.to_radians());
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
        };
        let mut points = Vec::new();
        let mut levels = Vec::new();
        for (lon, lat, half_width, count) in [(90.0, 33.0, 4.0, 5), (-70.0, -20.0, 5.0, 7)] {
            for i in 0..count {
                for j in 0..count {
                    let step = 2.0 * half_width / (count - 1) as f64;
                    points.push(at(
                        lon - half_width + i as f64 * step,
                        lat - half_width + j as f64 * step,
                    ));
                    levels.push(2);
                }
            }
        }
        let (focus, _) = schmidt_focus_for_levels(&points, &levels, 16.0).unwrap();
        let andes = at(-70.0, -20.0);
        let angle = dot(focus, andes).clamp(-1.0, 1.0).acos().to_degrees();
        assert!(
            angle < 2.0,
            "focus {angle:.1} degrees from the Andes centre"
        );
        // A single area: the weighted mean, as before.
        let one = &points[..25];
        let (focus, _) = schmidt_focus_for_levels(one, &levels[..25], 16.0).unwrap();
        let tibet = at(90.0, 33.0);
        let angle = dot(focus, tibet).clamp(-1.0, 1.0).acos().to_degrees();
        assert!(angle < 0.5, "{angle:.2}");
    }

    #[test]
    fn the_factor_serves_the_whole_demand_not_only_the_focus() {
        let focus = [0.0, 0.0, 1.0];
        let at = |deg: f64| {
            let a = deg.to_radians();
            [a.sin(), 0.0, a.cos()]
        };
        // At the focus the old answer, 2^L, is exact.
        let f = schmidt_factor_for_levels(&[at(0.0)], &[2], focus, 0.0, 64.0);
        assert!((f.factor - 4.0).abs() < 1e-9 && f.unreachable == 0);
        // Away from it more is needed, and that factor meets the level there.
        for (deg, level) in [(3.0, 1), (10.0, 1), (5.0, 2), (3.0, 3)] {
            let f = schmidt_factor_for_levels(&[at(deg)], &[level], focus, 0.0, 1e9);
            assert!(f.factor > 2f64.powi(level as i32));
            let scale = schmidt_local_scale(deg.to_radians(), f.factor);
            assert!(
                (scale - 2f64.powi(-(level as i32))).abs() < 1e-9,
                "{deg} {level} {scale}"
            );
        }
        // Beyond asin(2^-L) nothing reaches the level.
        let f = schmidt_factor_for_levels(&[at(0.0), at(31.0)], &[1, 1], focus, 0.0, 64.0);
        assert_eq!(f.unreachable, 1);
        assert!((f.farthest_unreachable_deg - 31.0).abs() < 1e-9);
        assert!((f.factor - 2.0).abs() < 1e-9);
        // The cap bounds the answer and says so.
        let f = schmidt_factor_for_levels(&[at(29.0)], &[1], focus, 0.0, 3.0);
        assert!(f.capped && f.factor == 3.0);
        // No demand, no stretch.
        let f = schmidt_factor_for_levels(&[at(5.0)], &[0], focus, 0.0, 64.0);
        assert_eq!(f.factor, 1.0);
    }

    #[test]
    fn a_unit_factor_changes_nothing() {
        let (mut points, _) = icosahedral(4);
        let before = points.clone();
        schmidt_stretch(&mut points, [0.0, 0.0, 1.0], 1.0);
        assert_eq!(points, before);
    }

    #[test]
    fn conflicting_upper_root_reports_jointly_unmet_even_when_each_point_is_individually_reachable()
    {
        let focus = [0.0, 0.0, 1.0];
        let at = |deg: f64| {
            let a = deg.to_radians();
            [a.sin(), 0.0, a.cos()]
        };
        // Both points satisfy sin(a) <= s individually, yet level-3 at 7 deg needs a
        // factor past the upper root c_max for level-1 at 25 deg.
        let result = schmidt_factor_for_levels(&[at(7.0), at(25.0)], &[3, 1], focus, 0.0, 64.0);
        assert_eq!(result.unreachable, 0);
        assert_eq!(result.jointly_unmet, 1);
        assert!(schmidt_local_scale(25f64.to_radians(), result.factor) > 0.5);
    }

    #[test]
    fn cancellation_free_schmidt_solver_avoids_false_jointly_unmet_near_unit_scale() {
        let focus = [0.0, 0.0, 1.0];
        let at = |rad: f64| [rad.sin(), 0.0, rad.cos()];
        // Mirrors stretched_mother screening at n=198 and n=199 for an off-focus
        // point near the reach edge where small `one_minus_cos` caused severe
        // cancellation in `(s - sqrt(s^2 - sin^2)) / (1 - cos)`.
        for n in [198usize, 199, 200] {
            let ratio = n as f64 / 200.0;
            let s = ratio * 0.5;
            let spacing = (4.0 * std::f64::consts::PI / (10 * n * n + 2) as f64).sqrt();
            let margin = spacing / 2.0;
            let angle = (s * 0.999999).asin() - margin;
            let result = schmidt_factor_for_scales(
                &[at(0.0), at(angle), at(1e-6)],
                &[s, s, s],
                focus,
                margin,
                64.0,
            );
            assert_eq!(result.unreachable, 0, "n={n}");
            assert_eq!(
                result.jointly_unmet, 0,
                "n={n} got factor {}",
                result.factor
            );
            assert!(
                schmidt_local_scale(angle + margin, result.factor) <= s * (1.0 + 1e-12),
                "n={n}"
            );
        }
    }
}
