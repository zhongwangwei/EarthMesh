use super::mesh_area_primitives::{
    arc_length_prepared, spherical_triangle_area_from_edges, PreparedArcPoint,
};
use super::*;
use rayon::prelude::*;

/// Production-facing `GetArea` output with the diagnostic summary printed by
/// the Canonical routine.
#[derive(Debug, Clone, PartialEq)]
pub struct GetAreaProductionOutput {
    pub unit: GetAreaUnitOutput,
    pub reconstruction_error: AreaTriangleReconstructionError,
}

/// Production wrapper for `MOD_grid_preprocess:GetArea`.
///
/// This combines the current unit-sphere area workflow with the reconstruction
/// relative-error diagnostic that the Canonical routine prints after computing
/// `areaTriangle`.
pub fn get_area_production_one_based(
    input: GetAreaUnitInput<'_>,
) -> Option<GetAreaProductionOutput> {
    let unit = get_area_unit_one_based(input)?;
    let reconstruction_error = area_triangle_reconstruction_error_one_based(
        &unit.area_triangle,
        input.cell_points,
        input.cells_on_vertex,
    )?;

    Some(GetAreaProductionOutput {
        unit,
        reconstruction_error,
    })
}

/// Fixed-width (`10`) companion to [`get_area_production_one_based`] reading `[[u32; 10]]` rows.
pub fn get_area_production_fixed10_one_based(
    input: GetAreaUnitFixed10Input<'_>,
) -> Option<GetAreaProductionOutput> {
    let unit = get_area_unit_fixed10_one_based(input)?;
    let reconstruction_error = area_triangle_reconstruction_error_one_based(
        &unit.area_triangle,
        input.cell_points,
        input.cells_on_vertex,
    )?;

    Some(GetAreaProductionOutput {
        unit,
        reconstruction_error,
    })
}

/// Port of the `GetArea` area-triangle reconstruction error summary.
///
/// For each Canonical-indexed vertex id from `2..`, the routine recomputes the
/// triangle area from `cellsOnVertex(:, i)` cell centers and compares it with
/// the reconstructed `areaTriangle(i)`.
pub fn area_triangle_reconstruction_error_one_based(
    area_triangle: &[f64],
    cell_points: &[CartesianPoint],
    cells_on_vertex: &[[usize; 3]],
) -> Option<AreaTriangleReconstructionError> {
    if area_triangle.len() < 3 || cells_on_vertex.len() < area_triangle.len() {
        return None;
    }

    let (max_relative, sum_relative, count) = (2..area_triangle.len())
        .into_par_iter()
        .try_fold(
            || (0.0_f64, 0.0_f64, 0usize),
            |(max_rel, sum_rel, count), vertex_id| -> Option<(f64, f64, usize)> {
                let cell_ids = cells_on_vertex[vertex_id];
                if cell_ids.contains(&0) {
                    return None;
                }
                let p0 = PreparedArcPoint::from_cartesian(*cell_points.get(cell_ids[0])?);
                let p1 = PreparedArcPoint::from_cartesian(*cell_points.get(cell_ids[1])?);
                let p2 = PreparedArcPoint::from_cartesian(*cell_points.get(cell_ids[2])?);
                let exact = spherical_triangle_area_from_edges(
                    arc_length_prepared(p2, p1),
                    arc_length_prepared(p2, p0),
                    arc_length_prepared(p0, p1),
                );
                if exact == 0.0 {
                    return None;
                }
                let relative = (area_triangle[vertex_id] - exact).abs() / exact;
                Some((f64::max(max_rel, relative), sum_rel + relative, count + 1))
            },
        )
        .try_reduce(
            || (0.0_f64, 0.0_f64, 0usize),
            |(m1, s1, c1), (m2, s2, c2)| Some((f64::max(m1, m2), s1 + s2, c1 + c2)),
        )?;

    Some(AreaTriangleReconstructionError {
        max_relative,
        avg_relative: sum_relative / count as f64,
    })
}

/// Exact structural/non-degeneracy guard matching [`area_triangle_reconstruction_error_one_based`]
/// without computing expensive spherical triangle trig when vertices are clearly non-collinear.
pub fn validate_area_triangle_cells_one_based(
    area_triangle: &[f64],
    cell_points: &[CartesianPoint],
    cells_on_vertex: &[[usize; 3]],
) -> Option<()> {
    if area_triangle.len() < 3 || cells_on_vertex.len() < area_triangle.len() {
        return None;
    }

    (2..area_triangle.len())
        .into_par_iter()
        .try_for_each(|vertex_id| -> Option<()> {
            validate_cell_triplet(cells_on_vertex[vertex_id], cell_points)
        })
}

/// Compact `i32` file-indexed companion to [`validate_area_triangle_cells_one_based`]
/// (`0` = missing, positive `id` decoded as `id as usize + 1`, row offset by `trim_v`).
pub fn validate_area_triangle_cells_i32_one_based(
    area_triangle: &[f64],
    cell_points: &[CartesianPoint],
    cells_on_vertex: &[[i32; 3]],
    trim_v: usize,
) -> Option<()> {
    if area_triangle.len() < 3 || cells_on_vertex.len() + trim_v < area_triangle.len() {
        return None;
    }

    (2..area_triangle.len())
        .into_par_iter()
        .try_for_each(|vertex_id| -> Option<()> {
            let row = cells_on_vertex[vertex_id.checked_sub(trim_v)?];
            let mut ids = [0usize; 3];
            for (slot, &raw) in row.iter().enumerate() {
                ids[slot] = usize::try_from(raw)
                    .ok()
                    .filter(|&v| v > 0)
                    .map_or(0, |v| v + 1);
            }
            validate_cell_triplet(ids, cell_points)
        })
}

#[inline]
fn validate_cell_triplet(cell_ids: [usize; 3], cell_points: &[CartesianPoint]) -> Option<()> {
    if cell_ids.contains(&0) {
        return None;
    }
    let c0 = *cell_points.get(cell_ids[0])?;
    let c1 = *cell_points.get(cell_ids[1])?;
    let c2 = *cell_points.get(cell_ids[2])?;
    let ux = c1.x - c0.x;
    let uy = c1.y - c0.y;
    let uz = c1.z - c0.z;
    let vx = c2.x - c0.x;
    let vy = c2.y - c0.y;
    let vz = c2.z - c0.z;
    let cx = uy * vz - uz * vy;
    let cy = uz * vx - ux * vz;
    let cz = ux * vy - uy * vx;
    let cross_sq = cx * cx + cy * cy + cz * cz;
    if cross_sq > 1.0e-24
        && c0.x.is_finite()
        && c0.y.is_finite()
        && c0.z.is_finite()
        && c1.x.is_finite()
        && c1.y.is_finite()
        && c1.z.is_finite()
        && c2.x.is_finite()
        && c2.y.is_finite()
        && c2.z.is_finite()
    {
        return Some(());
    }
    let p0 = PreparedArcPoint::from_cartesian(c0);
    let p1 = PreparedArcPoint::from_cartesian(c1);
    let p2 = PreparedArcPoint::from_cartesian(c2);
    let exact = spherical_triangle_area_from_edges(
        arc_length_prepared(p2, p1),
        arc_length_prepared(p2, p0),
        arc_length_prepared(p0, p1),
    );
    (exact != 0.0).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::lonlat_degrees_to_unit_xyz;
    use crate::LonLatDegrees;

    #[test]
    fn validate_area_triangle_cells_matches_reconstruction_contract() {
        let p = |lon, lat| lonlat_degrees_to_unit_xyz(LonLatDegrees::new(lon, lat));
        let dummy = CartesianPoint::new(0.0, 0.0, 0.0);
        let cell_points = vec![
            dummy,
            dummy,
            p(10.0, 0.0),
            p(11.0, 0.0),
            p(10.5, 1.0),
            p(10.5, 0.0), // collinear on the equatorial great circle with vertices 2 and 3
        ];
        let area_triangle = vec![0.0, 0.0, 1.0];

        for cov in [
            [[0; 3], [0; 3], [2, 3, 4]],
            [[0; 3], [0; 3], [0, 3, 4]],
            [[0; 3], [0; 3], [2, 2, 3]],
            [[0; 3], [0; 3], [2, 3, 99]],
        ] {
            let expected =
                area_triangle_reconstruction_error_one_based(&area_triangle, &cell_points, &cov)
                    .is_some();
            let actual = validate_area_triangle_cells_one_based(&area_triangle, &cell_points, &cov)
                .is_some();
            assert_eq!(actual, expected, "mismatch for cov={cov:?}");
        }
        assert!(validate_area_triangle_cells_one_based(
            &area_triangle,
            &cell_points,
            &[[0; 3], [0; 3], [2, 3, 4]],
        )
        .is_some());
        assert!(validate_area_triangle_cells_one_based(
            &area_triangle,
            &cell_points,
            &[[0; 3], [0; 3], [2, 2, 3]],
        )
        .is_none());

        for trim_v in [0usize, 1] {
            let cov_i32: [[i32; 3]; 3] =
                [[0; 3], [0; 3], [2i32, 3, 4]].map(|r| r.map(|v| if v == 0 { 0 } else { v - 1 }));
            assert!(validate_area_triangle_cells_i32_one_based(
                &area_triangle,
                &cell_points,
                &cov_i32[trim_v..],
                trim_v,
            )
            .is_some());
        }
    }
}
