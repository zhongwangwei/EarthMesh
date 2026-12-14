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
