//! The red-green driver: mark, grow the marking until it is legal, subdivide,
//! close the seams, flip, renumber.
//!
//! Port of `MOD_refine.F90:refine_loop`. Everything it orchestrates already
//! existed kernel by kernel in this crate; what was missing was the order and
//! the bookkeeping between them, which is where the algorithm actually lives.
//!
//! The shape of a round:
//!
//! 1. Drop isolated marks -- a triangle with no marked neighbour is a single
//!    cell of refinement surrounded by coarse ground, which the transition rows
//!    cannot close cleanly and nobody asked for.
//! 2. Grow the marking. `iterB` looks outward from marked triangles, `iterC`
//!    from the polygon cells around them, `iterG` at weak concavities. Each one
//!    can add triangles, and adding triangles can make the others unhappy, so
//!    they run to a joint fixed point. **This is the step that makes an
//!    arbitrary marking legal, and it is why this path refines regions Method-C
//!    refuses**: it grows, it never rejects.
//! 3. Subdivide every marked triangle into four.
//! 4. Build transition rows outward: `max_transition_row` rounds of halving the
//!    triangles along the boundary, forward then reverse, with Lawson flips
//!    after each round to take the angles back.
//! 5. Renumber, which is what turns the sparse working tables into a mesh.

use std::io;

mod conforming;
pub use conforming::triangle_balance_marks;
mod hanging;
pub use hanging::close_hanging_vertices;

use crate::{
    refine_array_length_calculation_one_based, refine_boundary_segments_make_one_based,
    refine_delaunay_lop_one_based, refine_isreverse_judge_one_based, refine_iter_b_judge_one_based,
    refine_iter_c_judge_one_based, refine_iter_g_judge_one_based, refine_ngr_renew_one_based,
    refine_num_ref_cal_one_based, refine_onedivide_four_connection_one_based,
    refine_onedivide_four_renew_one_based, refine_onedivide_two_one_based,
    refine_sharp_concav_lop_judge_one_based, LonLatDegrees,
};

/// A triangular mesh in the tables this pipeline works in.
///
/// One-based throughout, with slot 0 unused and slot 1 the canonical
/// placeholder, matching every kernel here.
#[derive(Clone, Debug, PartialEq)]
pub struct RedGreenMesh {
    /// Original icosahedron vertices, which no refinement may consume.
    pub num_vertex: usize,
    /// Lowest cell id the refinement may touch; cells below it are original.
    pub num_center: usize,
    /// Triangle centres (`mp`).
    pub triangle_points: Vec<LonLatDegrees>,
    /// Polygon centres, which are the triangles' corners (`wp`).
    pub cell_points: Vec<LonLatDegrees>,
    /// The three cells each triangle stands on (`ngrmw`).
    pub cells_on_triangle: Vec<[usize; 3]>,
    /// The triangles around each cell (`ngrwm`).
    pub triangles_on_cell: Vec<Vec<usize>>,
    /// How many of `triangles_on_cell` are real (`n_ngrwm`).
    pub n_triangles_on_cell: Vec<usize>,
    /// Temporary green child pairs and their original red parent. Restore these
    /// before a later round; a green child is never a refinement parent.
    pub green_parents: Vec<([usize; 3], [usize; 2])>,
    /// Red subdivision depth per face (green children keep their parent's depth).
    pub refinement_levels: Vec<usize>,
}

impl RedGreenMesh {
    /// Triangle count, as the Fortran's `sjx_points`.
    pub fn triangle_count(&self) -> usize {
        self.cells_on_triangle.len().saturating_sub(1)
    }

    /// Cell count, as the Fortran's `lbx_points`.
    pub fn cell_count(&self) -> usize {
        self.cell_points.len().saturating_sub(1)
    }
}

/// How wide the transition band is and what to do with weak concavities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RedGreenSettings {
    /// `max_transition_row`: rounds of canonical dual-mode transition closure.
    /// Quality-protected triangle output closes by ancestry/edge constraints instead.
    pub max_transition_row: usize,
    /// `Istransition`: build the transition rows at all.
    ///
    /// False leaves hanging nodes, and the engine accepts it only for
    /// `mode_grid = 'tri'` -- hexagonal output is refused outright ("not
    /// Istransition can only use in the tri"). Method-C still closes in that
    /// mode; red-green does not, because these rows *are* its closure step, so
    /// the pipeline refuses the combination rather than writing a mesh with
    /// hanging nodes.
    pub build_transition_rows: bool,
    /// `weak_concav_eliminate`: absorb weak concavities by refining them out
    /// rather than carrying them through the transition rounds.
    ///
    /// In `MOD_refine.F90` this is not a switch between "handle weak
    /// concavities" and "do not". It chooses *which* of two treatments runs,
    /// and both are here:
    ///
    /// - true: `iterG` grows the marking until the concavity is refined away.
    /// - false: `iterG`'s count becomes `num_ref_weak_concav`, and the
    ///   concavity is carried through the transition rounds instead --
    ///   `weak_concav_segment_make` (line 355), the reverse judge over those
    ///   segments (447), `weak_concav_pair_special` (450) and
    ///   `weak_concav_lop_judge` (477).
    ///
    /// `false` keeps the concavity's shape rather than filling it in, which is
    /// why it is this struct's default -- but it is not free, and the cost is
    /// not visible from the shape argument alone. **A run that reaches the
    /// gridfile writer with `false` produces a cell with eight incident
    /// triangles**, one past the seven the format's `[i32; 7]` incidence rows
    /// can hold, and stops. Measured through the CLI at NXP 15, 21 and 30: all
    /// three fail with `false` and all three succeed with `true`.
    ///
    /// `RefineConfig::weak_concav_eliminate` therefore defaults to `true`, so
    /// every namelist run overrides this. The two defaults disagree on purpose:
    /// a caller who wants the concavity's shape and is not writing a gridfile
    /// can still ask for it, and has to ask.
    pub eliminate_weak_concavity: bool,
    /// `HALO`: how far inside the previous level's refined region this level
    /// must stay.
    ///
    /// A level that marks a triangle sitting in the previous level's transition
    /// band would refine ground that is still changing resolution, so
    /// `MOD_refine.F90:113-152` erodes the previous region inward this many
    /// rings and cancels any mark that falls in what it ate. Zero means no
    /// protection, which is right for a first level -- there is nothing to
    /// stay inside of.
    pub halo: usize,
    /// Use ancestry-aware, shape-checked closure for triangle output instead
    /// of the canonical dual-degree transition rows. A green child is restored
    /// to its parent before another round can refine it.
    pub protect_triangle_quality: bool,
    /// Optional absolute floor in addition to inherited red-leaf shape quality.
    /// Zero selects only the geometric floor; the CLI supplies its warning floor.
    pub min_triangle_angle_deg: f64,
    /// A fixed floor for green bisection, replacing the one derived above
    /// (half the red leaves' smallest angle, raised to `min_triangle_angle_deg`).
    /// The derived floor rejects about half the greens on a real mesh and each
    /// rejection becomes a red split that leaves new hanging nodes outward --
    /// the over-refinement of guide 11.71. `None` keeps the derived floor.
    pub green_floor_deg: Option<f64>,
}

impl Default for RedGreenSettings {
    fn default() -> Self {
        Self {
            max_transition_row: 3,
            build_transition_rows: true,
            eliminate_weak_concavity: false,
            halo: 3,
            protect_triangle_quality: false,
            min_triangle_angle_deg: 0.0,
            green_floor_deg: None,
        }
    }
}

/// Audit of the optional physical 2:1 repair on triangle output.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RedGreenBalanceReport {
    pub initial_warning_count: usize,
    pub remaining_warning_count: usize,
    pub added_triangle_count: usize,
    /// A rejected candidate leaves the pre-repair conforming mesh unchanged.
    pub rejection_reason: Option<String>,
}

/// What one round of refinement produced.
#[derive(Clone, Debug, PartialEq)]
pub struct RedGreenOutcome {
    pub balance_repair: Option<RedGreenBalanceReport>,
    pub mesh: RedGreenMesh,
    /// Final triangles descended directly from this round's red 1-to-4 splits.
    /// Transition children and boundary flips remain zero so a deeper level can
    /// erode the actual settled interior instead of guessing it from regions.
    pub interior_marks: Vec<i32>,
    /// Triangles the round split into four.
    pub refined_triangle_count: usize,
    /// Triangles the marking gained from the judge chain, over what was asked.
    pub grown_triangle_count: usize,
    /// Triangles dropped for having no marked neighbour.
    pub isolated_dropped_count: usize,
    /// Triangles dropped for lying outside the previous level's halo.
    pub halo_cancelled_count: usize,
    /// Triangles rebuilt by Lawson flips while closing the seams.
    pub flipped_triangle_count: usize,
    /// Weak concavities this round found and did not refine away, because the
    /// flag said to carry them through the transition rows. The count sizes
    /// the weak boundary-segment tables used by the green step.
    pub weak_concavity_count: usize,
    /// Where each cell of the mesh that went in ended up in the mesh that came
    /// out, indexed by its old id.
    ///
    /// A round renumbers, so anything a caller holds in the old numbering --
    /// most of all the marking, when a deeper level has to stay inside this
    /// one -- is only meaningful once it has been carried through here.
    /// Dropping it made multi-level refinement impossible to chain without
    /// rebuilding the marking from geometry each time.
    pub cell_renumbering: Vec<usize>,
}

/// Triangle-neighbour slots (`ngrmm`) in the shape the judges want.
fn triangle_neighbor_rows(mesh: &RedGreenMesh) -> io::Result<Vec<Vec<usize>>> {
    let neighbors = earthmesh_mesh::triangle_neighbors_from_cell_membership_one_based(
        &mesh.cells_on_triangle,
        &mesh.triangles_on_cell,
        &mesh.n_triangles_on_cell,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "triangle neighbours could not be derived: cell membership does not close",
        )
    })?;
    Ok(neighbors.into_iter().map(|row| row.to_vec()).collect())
}

/// Drop marks with no marked neighbour.
///
/// A lone refined triangle is not a region, it is a defect: the transition rows
/// around it meet themselves, and no criterion that asked for it meant one cell.
/// Returns how many were dropped so the caller can say so rather than silently
/// refining less than was asked.
fn drop_isolated_marks(
    num_vertex: usize,
    sjx_points: usize,
    triangle_neighbors: &[Vec<usize>],
    ref_sjx: &mut [i32],
) -> usize {
    let isolated: Vec<usize> = (num_vertex + 1..=sjx_points)
        .filter(|&triangle| ref_sjx[triangle] == 1)
        .filter(|&triangle| {
            triangle_neighbors[triangle]
                .iter()
                .all(|&neighbor| ref_sjx.get(neighbor).copied().unwrap_or(0) == 0)
        })
        .collect();
    for triangle in &isolated {
        ref_sjx[*triangle] = 0;
    }
    isolated.len()
}

fn has_refinement_interface(
    num_vertex: usize,
    triangle_neighbors: &[Vec<usize>],
    segment: &[i32],
) -> bool {
    (num_vertex + 1..segment.len()).any(|triangle| {
        segment[triangle] == 1
            && triangle_neighbors[triangle]
                .iter()
                .any(|&neighbor| segment.get(neighbor).copied().unwrap_or(0) != 1)
    })
}

fn orient_triangles_outward(
    cell_points: &[LonLatDegrees],
    cells_on_triangle: &mut [[usize; 3]],
) -> io::Result<()> {
    for (triangle, corners) in cells_on_triangle.iter_mut().enumerate().skip(2) {
        let points = corners.map(|cell| {
            cell_points
                .get(cell)
                .copied()
                .map(earthmesh_mesh::lonlat_degrees_to_unit_xyz)
        });
        let [Some(a), Some(b), Some(c)] = points else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("triangle {triangle} names a missing cell"),
            ));
        };
        match earthmesh_mesh::orientation_on_sphere(a, b, c).map_err(|error| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("triangle {triangle} orientation is ambiguous: {error}"),
            )
        })? {
            earthmesh_mesh::Sign::Positive => {}
            earthmesh_mesh::Sign::Negative => corners.swap(1, 2),
            earthmesh_mesh::Sign::Zero => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("triangle {triangle} has zero spherical orientation"),
                ));
            }
        }
    }
    Ok(())
}

/// Erode the previous level's region inward and cancel what falls outside.
///
/// Port of `MOD_refine.F90:113-152`. A cell is on the region's boundary when
/// its incident triangles are neither all marked nor all unmarked; one ring of
/// erosion clears the marks on every such cell's triangles, and `halo` rings of
/// it leave the interior the next level is allowed to touch.
///
/// Returns how many of this level's marks were cancelled, so a caller can say
/// so rather than quietly refining less than was asked.
fn cancel_marks_outside_halo(
    mesh: &RedGreenMesh,
    previous_level_marks: &[i32],
    halo: usize,
    marking: &mut [i32],
) -> io::Result<usize> {
    let sjx_points = mesh.triangle_count();
    if previous_level_marks.len() <= sjx_points {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "the previous level's marking has {} rows for {sjx_points} triangles",
                previous_level_marks.len()
            ),
        ));
    }
    let mut interior = previous_level_marks[..=sjx_points].to_vec();
    // Original vertices are never inside anything, which is what keeps a deeper
    // level from creeping onto the icosahedron's own points.
    for slot in interior.iter_mut().take(mesh.num_vertex + 1) {
        *slot = 0;
    }

    for _ in 0..halo {
        let boundary: Vec<usize> = (mesh.num_center + 1..=mesh.cell_count())
            .filter(|&cell| {
                let edges = mesh.n_triangles_on_cell[cell];
                if edges == 0 {
                    return false;
                }
                let marked = mesh.triangles_on_cell[cell][..edges]
                    .iter()
                    .filter(|&&triangle| interior.get(triangle).copied().unwrap_or(0) == 1)
                    .count();
                marked > 0 && marked < edges
            })
            .collect();
        if boundary.is_empty() {
            break;
        }
        for cell in boundary {
            let edges = mesh.n_triangles_on_cell[cell];
            for &triangle in &mesh.triangles_on_cell[cell][..edges] {
                if let Some(slot) = interior.get_mut(triangle) {
                    *slot = 0;
                }
            }
        }
    }

    let mut cancelled = 0usize;
    for triangle in mesh.num_vertex + 1..=sjx_points {
        if marking[triangle] != 0 && interior[triangle] != 1 {
            marking[triangle] = 0;
            cancelled += 1;
        }
    }
    Ok(cancelled)
}

/// One red-green refinement round.
///
/// `ref_sjx` is the marking, one entry per triangle, `1` for "split this".
/// Where it came from -- a threshold criterion, a named region, an h-field --
/// is not this function's business, which is the point: any marking is legal
/// input, and the judge chain is what makes it buildable.
pub fn refine_redgreen_round_one_based(
    mesh: &RedGreenMesh,
    ref_sjx: &[i32],
    settings: &RedGreenSettings,
) -> io::Result<RedGreenOutcome> {
    refine_redgreen_round_inside(mesh, ref_sjx, settings, None)
}

/// The same round, held inside the region a previous level refined.
///
/// `previous_level_marks` is that level's marking, one entry per triangle.
/// Seeds outside the region eroded by `settings.halo` rings are cancelled.
/// Triangle-quality closure may promote restored coarse ancestors beyond this
/// seed clearance, but never subdivides an earlier green child directly.
pub fn refine_redgreen_round_inside(
    mesh: &RedGreenMesh,
    ref_sjx: &[i32],
    settings: &RedGreenSettings,
    previous_level_marks: Option<&[i32]>,
) -> io::Result<RedGreenOutcome> {
    let sjx_points = mesh.triangle_count();
    let lbx_points = mesh.cell_count();
    if ref_sjx.len() <= sjx_points {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "the marking has {} rows for {sjx_points} triangles",
                ref_sjx.len()
            ),
        ));
    }
    if settings.max_transition_row == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "max_transition_row must be at least one",
        ));
    }

    let triangle_neighbors = triangle_neighbor_rows(mesh)?;
    let mut marking = ref_sjx.to_vec();
    let halo_cancelled_count = match previous_level_marks {
        Some(previous) => cancel_marks_outside_halo(mesh, previous, settings.halo, &mut marking)?,
        None => 0,
    };
    if settings.protect_triangle_quality {
        if !settings.build_transition_rows {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "triangular red-green refinement requires conforming closure",
            ));
        }
        return conforming::refine(
            mesh,
            &marking,
            &triangle_neighbors,
            halo_cancelled_count,
            settings.min_triangle_angle_deg,
            settings.green_floor_deg,
        );
    }
    let isolated_dropped_count = drop_isolated_marks(
        mesh.num_vertex,
        sjx_points,
        &triangle_neighbors,
        &mut marking,
    );
    let asked_for = (mesh.num_vertex + 1..=sjx_points)
        .filter(|&triangle| marking[triangle] == 1)
        .count();
    if asked_for == 0 {
        return Ok(RedGreenOutcome {
            balance_repair: None,
            mesh: mesh.clone(),
            interior_marks: vec![0; mesh.triangle_count() + 1],
            refined_triangle_count: 0,
            grown_triangle_count: 0,
            isolated_dropped_count,
            halo_cancelled_count,
            flipped_triangle_count: 0,
            weak_concavity_count: 0,
            // Nothing moved, so every cell is where it was.
            cell_renumbering: (0..=mesh.cell_count()).collect(),
        });
    }

    // `mrl_new` is the refinement state: 1 unrefined, 4 split into four, 2 a
    // transition triangle. `ref_lbx` remembers which polygon cells have a split
    // triangle beside them, which is what iterC reads.
    let mut mrl_new = vec![1i32; sjx_points + 1];
    let mut ref_lbx = vec![0i32; lbx_points + 1];
    let mut segment = marking.clone();
    let mut num_mp = vec![0usize, sjx_points];
    let mut num_wp = vec![0usize, lbx_points];

    // Applying a judge's proposal: reserve the ids its four-way splits will
    // need, then fold the proposal into the refinement state.
    #[allow(clippy::too_many_arguments)]
    fn apply_marking(
        num_vertex: usize,
        sjx_points: usize,
        cells_on_triangle: &[[usize; 3]],
        marking: &[i32],
        num_ref: usize,
        mrl_new: &mut [i32],
        ref_lbx: &mut [i32],
        num_mp: &mut Vec<usize>,
        num_wp: &mut Vec<usize>,
    ) -> io::Result<()> {
        let last_mp = *num_mp.last().expect("seeded");
        let last_wp = *num_wp.last().expect("seeded");
        num_mp.push(last_mp + 4 * num_ref);
        num_wp.push(last_wp + 3 * num_ref);
        refine_onedivide_four_connection_one_based(
            num_vertex,
            sjx_points,
            cells_on_triangle,
            marking,
            ref_lbx,
            mrl_new,
        )
    }

    apply_marking(
        mesh.num_vertex,
        sjx_points,
        &mesh.cells_on_triangle,
        &marking,
        asked_for,
        &mut mrl_new,
        &mut ref_lbx,
        &mut num_mp,
        &mut num_wp,
    )?;

    // The judge chain, to a joint fixed point. Each judge proposes triangles;
    // whatever it adds is applied and the chain restarts, because a triangle
    // added for iterB's reason can create the configuration iterC objects to.
    // Bounded because every round strictly grows a finite marking.
    let mut grown_triangle_count = 0usize;
    let mut weak_concavity_count = 0usize;
    for _ in 0..(sjx_points + 1) {
        let mut grew = false;

        loop {
            marking = refine_iter_b_judge_one_based(
                settings.max_transition_row,
                mesh.num_vertex,
                &triangle_neighbors,
                &mrl_new,
            )?;
            let added =
                refine_num_ref_cal_one_based(mesh.num_vertex, sjx_points, &marking, &mut segment)?;
            if added == 0 {
                break;
            }
            grown_triangle_count += added;
            grew = true;
            apply_marking(
                mesh.num_vertex,
                sjx_points,
                &mesh.cells_on_triangle,
                &marking,
                added,
                &mut mrl_new,
                &mut ref_lbx,
                &mut num_mp,
                &mut num_wp,
            )?;
        }

        loop {
            marking = refine_iter_c_judge_one_based(
                settings.max_transition_row,
                mesh.num_vertex,
                mesh.num_center,
                lbx_points,
                &triangle_neighbors,
                &mesh.triangles_on_cell,
                &mesh.n_triangles_on_cell,
                &mrl_new,
                &ref_lbx,
            )?;
            let added =
                refine_num_ref_cal_one_based(mesh.num_vertex, sjx_points, &marking, &mut segment)?;
            if added == 0 {
                break;
            }
            grown_triangle_count += added;
            grew = true;
            apply_marking(
                mesh.num_vertex,
                sjx_points,
                &mesh.cells_on_triangle,
                &marking,
                added,
                &mut mrl_new,
                &mut ref_lbx,
                &mut num_mp,
                &mut num_wp,
            )?;
        }

        if grew {
            continue;
        }
        // iterG runs either way. `MOD_refine.F90:229-250` does not gate the
        // judge on the flag, it forks on what the judge *found*, and gating it
        // is how the second treatment came to be missing rather than merely
        // unbuilt: with the flag off the concavities were never even counted.
        marking = refine_iter_g_judge_one_based(
            mesh.num_center,
            lbx_points,
            &mesh.triangles_on_cell,
            &mesh.n_triangles_on_cell,
            &mrl_new,
        )?;
        let weak = (mesh.num_vertex + 1..=sjx_points)
            .filter(|&triangle| marking[triangle] == 1)
            .count();
        if weak == 0 {
            // No concavity, so neither treatment has anything to do.
            break;
        }
        if !settings.eliminate_weak_concavity {
            // Carried, not absorbed: the count sizes the transition rounds'
            // weak-segment tables, and the marking stays out of `segment` on
            // purpose -- these triangles are not being split into four, they
            // are being transitioned across.
            weak_concavity_count = weak;
            break;
        }
        let added =
            refine_num_ref_cal_one_based(mesh.num_vertex, sjx_points, &marking, &mut segment)?;
        if added == 0 {
            break;
        }
        grown_triangle_count += added;
        apply_marking(
            mesh.num_vertex,
            sjx_points,
            &mesh.cells_on_triangle,
            &marking,
            added,
            &mut mrl_new,
            &mut ref_lbx,
            &mut num_mp,
            &mut num_wp,
        )?;
    }

    let refined_triangle_count = (mesh.num_vertex + 1..=sjx_points)
        .filter(|&triangle| segment[triangle] == 1)
        .count();
    let needs_transition_boundary =
        has_refinement_interface(mesh.num_vertex, &triangle_neighbors, &segment);

    // How much room the round needs, including the transition band the halo
    // sizing walks outward.
    let sizing = refine_array_length_calculation_one_based(
        settings.max_transition_row,
        mesh.num_vertex,
        mesh.num_center,
        sjx_points,
        lbx_points,
        &mrl_new,
        &triangle_neighbors,
        &mesh.cells_on_triangle,
        &mesh.triangles_on_cell,
        &mesh.n_triangles_on_cell,
        refined_triangle_count,
    )?;
    let room = sizing.halo.num_transition_row_triangles * 4;

    let mut triangle_points = mesh.triangle_points.clone();
    triangle_points.resize(sjx_points + room + 1, LonLatDegrees::new(0.0, 0.0));
    let mut cell_points = mesh.cell_points.clone();
    cell_points.resize(lbx_points + room + 1, LonLatDegrees::new(0.0, 0.0));
    let mut cells_on_triangle_new = mesh.cells_on_triangle.clone();
    cells_on_triangle_new.resize(sjx_points + room + 1, [1usize; 3]);

    let subdivision_iter = num_mp.len() - 1;
    refine_onedivide_four_renew_one_based(
        subdivision_iter,
        mesh.num_vertex,
        &num_mp,
        &num_wp,
        &mesh.cells_on_triangle,
        &segment,
        &mut triangle_points,
        &mut cell_points,
        &mut cells_on_triangle_new,
    )?;

    let mut flipped_triangle_count = 0usize;
    // Which old triangle each transition row was cut from, and which rows
    // the flips rewrote.
    let mut lineage = TransitionLineage::default();
    if settings.build_transition_rows {
        // The curve table is fixed-width with a placeholder row; the segment
        // builder wants each curve's real vertices and nothing else, so trim to
        // the recorded length. Curves shorter than a triangle are dropped
        // rather than passed on -- they are boundary fragments the halo sizing
        // could not close, and the builder rejects them one layer later with
        // less to say about where they came from.
        let curves = &sizing.boundary.curves;
        let closed_curves: Vec<Vec<usize>> = (1..=curves.num_closed_curve)
            .filter_map(|index| {
                let length = *curves.n_close_curve.get(index)?;
                let row = curves.close_curves.get(index)?;
                (length >= 3).then(|| row[..length.min(row.len())].to_vec())
            })
            .collect();
        if closed_curves.is_empty() && needs_transition_boundary {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "the refined region has no closed boundary the transition rows can follow                      ({} curve(s) found, none with three cells)",
                    curves.num_closed_curve
                ),
            ));
        }
        if needs_transition_boundary {
            (flipped_triangle_count, lineage) = close_transition_rows(
                mesh,
                settings,
                weak_concavity_count,
                &triangle_neighbors,
                &closed_curves,
                &mut mrl_new,
                &mut num_mp,
                &mut num_wp,
                &mut triangle_points,
                &mut cell_points,
                &mut cells_on_triangle_new,
            )?;
        }
    }

    let renewed = refine_ngr_renew_one_based(
        num_mp.len() - 1,
        mesh.num_vertex,
        &num_mp,
        &num_wp,
        &triangle_points,
        &cell_points,
        &cells_on_triangle_new,
        &sizing.halo.boundary_refine,
        &sizing.halo.boundary_refine_transition,
    )?;

    let mut cells_on_triangle = renewed.cells_on_triangle;
    orient_triangles_outward(&renewed.cell_points, &mut cells_on_triangle)?;
    let refinement_levels = classic_round_levels(
        mesh,
        &segment,
        &lineage,
        cells_on_triangle_new.len(),
        &renewed.triangle_mapping,
        cells_on_triangle.len(),
    );
    let mut interior_marks = vec![0i32; renewed.num_sjx + 1];
    let first_red_child = sjx_points + 1;
    let last_red_child = sjx_points + 4 * refined_triangle_count;
    for source_triangle in first_red_child..=last_red_child {
        let output_triangle = renewed.triangle_mapping[source_triangle];
        if output_triangle > 0 {
            interior_marks[output_triangle] = 1;
        }
    }
    let mut refined = RedGreenMesh {
        num_vertex: mesh.num_vertex,
        num_center: mesh.num_center,
        triangle_points: renewed.triangle_points,
        cell_points: renewed.cell_points,
        cells_on_triangle,
        triangles_on_cell: renewed.triangles_on_cell,
        n_triangles_on_cell: renewed.n_triangles_on_cell,
        green_parents: Vec::new(),
        refinement_levels,
    };
    // `OnedivideTwo` halves a transition triangle on the edge it shares with
    // one refined neighbour, the last it finds. A triangle between two blocks
    // close enough for their rows to meet has two split edges; halving one
    // leaves the other's vertex hanging, and when the neighbour it picked had
    // not split their edge, the half-edge opens on both sides. Such a
    // triangle needed a three-way closure; its missing halving is made here,
    // once the round's numbering is final (see `hanging`).
    // Without transition rows the round leaves hanging vertices by design.
    if settings.build_transition_rows {
        close_hanging_vertices(&mut refined);
        interior_marks.resize(refined.triangle_count() + 1, 0);
    }
    Ok(RedGreenOutcome {
        balance_repair: None,
        mesh: refined,
        interior_marks,
        refined_triangle_count,
        grown_triangle_count,
        isolated_dropped_count,
        halo_cancelled_count,
        flipped_triangle_count,
        weak_concavity_count,
        cell_renumbering: renewed.vertex_mapping,
    })
}

/// Red subdivision depth of every triangle a classic round wrote, from its
/// lineage: a four-way child is one deeper than the triangle it split, a
/// one-into-two transition child keeps its parent's depth (as a green child
/// does on the conforming route), and an untouched triangle keeps its own.
/// A Lawson flip deletes two triangles sharing an edge and writes the other
/// diagonal's pair to new rows, mixing their areas, so both take the deeper
/// depth -- as the conforming route's flips and the angle repair do. Unknown
/// input depths stay unknown: empty.
fn classic_round_levels(
    mesh: &RedGreenMesh,
    four_way: &[i32],
    lineage: &TransitionLineage,
    source_rows: usize,
    triangle_mapping: &[usize],
    output_rows: usize,
) -> Vec<usize> {
    let old = &mesh.refinement_levels;
    if old.len() != mesh.cells_on_triangle.len() {
        return Vec::new();
    }
    let sjx_points = mesh.triangle_count();
    let mut row_levels = vec![0usize; source_rows];
    row_levels[..old.len().min(source_rows)].copy_from_slice(&old[..old.len().min(source_rows)]);
    // Four-way children are written in ascending order of the triangle split,
    // four rows each, straight after the old triangles.
    let mut next = sjx_points + 1;
    for triangle in mesh.num_vertex + 1..=sjx_points {
        if four_way.get(triangle).copied().unwrap_or(0) == 0 {
            continue;
        }
        for row in next..next + 4 {
            if let Some(level) = row_levels.get_mut(row) {
                *level = old[triangle] + 1;
            }
        }
        next += 4;
    }
    for &(parent, children) in &lineage.split_parents {
        for row in children {
            if let Some(level) = row_levels.get_mut(row) {
                *level = old[parent];
            }
        }
    }
    // A flip replaces two triangles sharing an edge with the other diagonal
    // of the same quadrilateral, so a created pair and the consumed pair it
    // came from span the same four vertices. The consumed rows' depths are
    // known by then -- old, split, or written by an earlier round's flips.
    let quad = |a: [usize; 3], b: [usize; 3]| {
        let mut all = [a[0], a[1], a[2], b[0], b[1], b[2]];
        all.sort_unstable();
        let mut quad = [0usize; 4];
        let mut count = 0;
        for (index, &v) in all.iter().enumerate() {
            if index == 0 || v != all[index - 1] {
                if count == 4 {
                    return None;
                }
                quad[count] = v;
                count += 1;
            }
        }
        (count == 4).then_some(quad)
    };
    let shares_edge =
        |a: [usize; 3], b: [usize; 3]| a.iter().filter(|v| b.contains(v)).count() == 2;
    for round in &lineage.flips {
        // Consumed triangles meet their flip partner on an edge; index each
        // such pair by its quadrilateral.
        let mut by_edge =
            std::collections::HashMap::<(usize, usize), Vec<(usize, [usize; 3])>>::new();
        for &(row, corners) in &round.consumed {
            let [a, b, c] = corners;
            for (x, y) in [(a, b), (b, c), (c, a)] {
                by_edge
                    .entry((x.min(y), x.max(y)))
                    .or_default()
                    .push((row, corners));
            }
        }
        let mut consumed_depth = std::collections::HashMap::<[usize; 4], usize>::new();
        for pair in by_edge.values().filter(|pair| pair.len() == 2) {
            if let Some(key) = quad(pair[0].1, pair[1].1) {
                let deeper = row_levels[pair[0].0].max(row_levels[pair[1].0]);
                let entry = consumed_depth.entry(key).or_insert(deeper);
                *entry = (*entry).max(deeper);
            }
        }
        for (index, &(row, corners)) in round.created.iter().enumerate() {
            // A created triangle can border several others; its flip partner
            // is the one whose quadrilateral a consumed pair spans.
            let level = round
                .created
                .iter()
                .enumerate()
                .filter(|&(other, &(_, c))| other != index && shares_edge(corners, c))
                .find_map(|(_, &(_, partner))| {
                    quad(corners, partner).and_then(|key| consumed_depth.get(&key).copied())
                });
            if let Some(level) = level {
                row_levels[row] = level;
            }
        }
    }
    let mut levels = vec![0usize; output_rows];
    for (source, &output) in triangle_mapping.iter().enumerate() {
        if output > 0 && output < output_rows && source < source_rows {
            levels[output] = row_levels[source];
        }
    }
    levels
}

/// The green step: `max_transition_row` rounds of halving the boundary.
///
/// Each round takes one triangle off the head of every boundary segment,
/// splits it in two forward, then again in reverse where the segment's
/// orientation calls for it, and flips the sharp corners the split left. The
/// segments shorten as they are consumed, so the band walks outward one row per
/// round and stops when they are empty.
#[allow(clippy::too_many_arguments)]
fn close_transition_rows(
    mesh: &RedGreenMesh,
    settings: &RedGreenSettings,
    weak_concavity_count: usize,
    triangle_neighbors: &[Vec<usize>],
    closed_curves: &[Vec<usize>],
    mrl_new: &mut [i32],
    num_mp: &mut Vec<usize>,
    num_wp: &mut Vec<usize>,
    triangle_points: &mut [LonLatDegrees],
    cell_points: &mut [LonLatDegrees],
    cells_on_triangle_new: &mut [[usize; 3]],
) -> io::Result<(usize, TransitionLineage)> {
    let sjx_points = mesh.triangle_count();
    let mut segments = refine_boundary_segments_make_one_based(
        settings.max_transition_row,
        closed_curves,
        &mesh.triangles_on_cell,
        &mesh.n_triangles_on_cell,
        mrl_new,
    )?;
    if segments.num_bdy_refine_segment == 0 {
        return Ok((0, TransitionLineage::default()));
    }

    // `MOD_refine.F90:355`, and only when the concavities are being carried
    // rather than absorbed -- `weak_concavity_count` is zero otherwise and the
    // maker would have nothing to build from.
    let mut weak = if weak_concavity_count > 0 {
        let weak = crate::refine_weak_concav_segment_make_one_based(
            settings.max_transition_row,
            weak_concavity_count,
            &mesh.cells_on_triangle,
            &segments.bdy_refine_segment,
            &segments.n_bdy_refine_segment,
            &segments.curve_segment_ends,
        )?;
        // Canonical declares both ordinary-segment arrays `intent(inout)`.
        // Keep the same ownership transfer before any downstream consumer.
        segments
            .bdy_refine_segment
            .clone_from(&weak.bdy_refine_segment);
        segments
            .n_bdy_refine_segment
            .clone_from(&weak.n_bdy_refine_segment);
        Some(weak)
    } else {
        None
    };

    let mut sjx_child = vec![[0usize; 2]; sjx_points + 1];
    let mut lineage = TransitionLineage::default();
    let mut flipped = 0usize;

    for _ in 0..settings.max_transition_row {
        // The judge compares the segments before and after this row was
        // consumed, so the snapshot has to be taken before the heads are eaten.
        let segments_before = segments.bdy_refine_segment.clone();
        let weak_before = weak
            .as_ref()
            .map(|weak| weak.weak_concav_segment.clone())
            .unwrap_or_default();
        let mut row_marking = vec![0i32; sjx_points + 1];
        let mut row_count = 0usize;
        for index in 0..segments.num_bdy_refine_segment {
            if segments.n_bdy_refine_segment[index] == 0 {
                continue;
            }
            // A segment row is as long as the boundary there allowed, which is
            // not always the full transition width -- a short stretch of
            // boundary carries fewer rows, and reading past it is reading
            // another segment's storage.
            let row = &segments.bdy_refine_segment[index];
            for slot in 0..settings.max_transition_row {
                let triangle = row[slot];
                if triangle == 1 {
                    break;
                }
                if triangle <= sjx_points && row_marking[triangle] == 0 {
                    row_marking[triangle] = 1;
                    row_count += 1;
                }
            }
            segments.n_bdy_refine_segment[index] -= 1;
        }
        // `MOD_refine.F90:395-410`: the weak segments give up a head each round
        // too, so a concavity's band walks outward alongside the boundary's.
        if let Some(weak) = weak.as_mut() {
            for index in 0..weak.weak_concav_segment.len() {
                if weak.n_weak_concav_segment[index] == 0 {
                    continue;
                }
                for slot in 0..settings.max_transition_row {
                    let triangle = weak.weak_concav_segment[index][slot];
                    if triangle == 1 {
                        break;
                    }
                    if triangle <= sjx_points && row_marking[triangle] == 0 {
                        row_marking[triangle] = 1;
                        row_count += 1;
                    }
                }
                weak.n_weak_concav_segment[index] -= 1;
            }
        }
        if row_count == 0 {
            break;
        }

        let last_mp = *num_mp.last().expect("seeded");
        let last_wp = *num_wp.last().expect("seeded");
        num_mp.push(last_mp + 2 * row_count);
        num_wp.push(last_wp + row_count);
        refine_onedivide_two_one_based(
            num_mp.len() - 1,
            false,
            mesh.num_vertex,
            num_mp,
            num_wp,
            triangle_neighbors,
            &mesh.cells_on_triangle,
            &row_marking,
            mrl_new,
            triangle_points,
            cell_points,
            cells_on_triangle_new,
            &mut sjx_child,
        )?;
        for triangle in mesh.num_vertex + 1..=sjx_points {
            if row_marking[triangle] == 1 {
                mrl_new[triangle] = 4;
            }
        }

        // `MOD_refine.F90:446`: which triangles split the *other* way next
        // round. Without it the band only ever grows forward and the segments
        // never present their reverse side, so the row after this one has
        // nothing to halve.
        let reverse_marking = refine_isreverse_judge_one_based(
            settings.max_transition_row,
            segments.num_bdy_refine_segment,
            triangle_neighbors,
            mrl_new,
            &mut segments.bdy_refine_segment,
            &segments.n_bdy_refine_segment,
        )?;
        // `MOD_refine.F90:447`: the same judge over the weak segments, whose
        // marks join the boundary's for this round's reverse split.
        let mut reverse_marking = reverse_marking;
        if let Some(weak) = weak.as_mut() {
            let weak_reverse = refine_isreverse_judge_one_based(
                settings.max_transition_row,
                weak.num_weak_concav_segment,
                triangle_neighbors,
                mrl_new,
                &mut weak.weak_concav_segment,
                &weak.n_weak_concav_segment,
            )?;
            for triangle in mesh.num_vertex + 1..=sjx_points {
                if weak_reverse[triangle] == 1 {
                    reverse_marking[triangle] = 1;
                }
            }
        }
        let reverse_count = (mesh.num_vertex + 1..=sjx_points)
            .filter(|&triangle| reverse_marking[triangle] == 1)
            .count();
        if reverse_count > 0 {
            let last_mp = *num_mp.last().expect("seeded");
            let last_wp = *num_wp.last().expect("seeded");
            num_mp.push(last_mp + 2 * reverse_count);
            num_wp.push(last_wp + reverse_count);
            refine_onedivide_two_one_based(
                num_mp.len() - 1,
                true,
                mesh.num_vertex,
                num_mp,
                num_wp,
                triangle_neighbors,
                &mesh.cells_on_triangle,
                &reverse_marking,
                mrl_new,
                triangle_points,
                cell_points,
                cells_on_triangle_new,
                &mut sjx_child,
            )?;
            for triangle in mesh.num_vertex + 1..=sjx_points {
                if reverse_marking[triangle] == 1 {
                    mrl_new[triangle] = 4;
                }
            }
        }

        // `MOD_refine.F90:450` -- the pair pass decides which outward triangles
        // the LOP judge will pair up, so it runs first and splits them 1-to-2
        // before sharp/weak LOP runs.
        if let Some(weak) = weak.as_mut().filter(|weak| weak.num_weak_concav_pair > 0) {
            let mut pair_marking = vec![0i32; sjx_points + 1];
            crate::refine_weak_concav_pair_special_one_based(
                weak.num_weak_concav_pair,
                weak.num_ref_weak_concav,
                triangle_neighbors,
                &mesh.cells_on_triangle,
                mrl_new,
                &mut pair_marking,
                &mut weak.weak_concav_pair,
                &mut weak.weak_concav_segment,
            )?;
            let mut pair_reverse = vec![0i32; sjx_points + 1];
            let mut pair_forward = vec![0i32; sjx_points + 1];
            let mut reverse_pair_count = 0usize;
            let mut forward_pair_count = 0usize;
            for triangle in mesh.num_vertex + 1..=sjx_points {
                if pair_marking[triangle] != 1
                    || mrl_new[triangle] == 4
                    || sjx_child[triangle] != [0, 0]
                {
                    continue;
                }
                if triangle_neighbors[triangle]
                    .iter()
                    .any(|&n| mrl_new.get(n).copied() == Some(1))
                {
                    pair_reverse[triangle] = 1;
                    reverse_pair_count += 1;
                } else if triangle_neighbors[triangle]
                    .iter()
                    .any(|&n| mrl_new.get(n).copied() == Some(4))
                {
                    pair_forward[triangle] = 1;
                    forward_pair_count += 1;
                }
            }
            for (is_reverse, batch, count) in [
                (true, &pair_reverse, reverse_pair_count),
                (false, &pair_forward, forward_pair_count),
            ] {
                if count == 0 {
                    continue;
                }
                let last_mp = *num_mp.last().expect("seeded");
                let last_wp = *num_wp.last().expect("seeded");
                num_mp.push(last_mp + 2 * count);
                num_wp.push(last_wp + count);
                refine_onedivide_two_one_based(
                    num_mp.len() - 1,
                    is_reverse,
                    mesh.num_vertex,
                    num_mp,
                    num_wp,
                    triangle_neighbors,
                    &mesh.cells_on_triangle,
                    batch,
                    mrl_new,
                    triangle_points,
                    cell_points,
                    cells_on_triangle_new,
                    &mut sjx_child,
                )?;
                for triangle in mesh.num_vertex + 1..=sjx_points {
                    if batch[triangle] == 1 {
                        mrl_new[triangle] = 4;
                    }
                }
            }
        }
        // What the flips below consume and create, found by comparison: a flip
        // deletes its two rows and writes the flipped pair to two new ones.
        let before_flips = cells_on_triangle_new.to_vec();
        // Sharp corners the row left behind, taken back by Lawson flips.
        // `MOD_refine.F90:341,487` -- num_end, and one row per segment plus one
        // per weak concavity. Weak concavities are not carried here, so the
        // second term is zero, and the row count is the segment count exactly:
        // these tables are indexed by a count, not by an entity id.
        let num_end = 4.max(4 * settings.max_transition_row.saturating_sub(1));
        let mut lop_candidates = vec![1usize; 0];
        // `MOD_refine.F90:487` sizes these as (num_end, num_bdy + num_weak):
        // the weak judge writes past the boundary segments into rows of its own.
        let weak_rows = weak
            .as_ref()
            .map(|weak| weak.num_ref_weak_concav)
            .unwrap_or(0);
        let mut lop_counts = vec![0usize; segments.num_bdy_refine_segment + weak_rows];
        let mut lop_rows = vec![vec![1usize; num_end]; segments.num_bdy_refine_segment + weak_rows];
        let mut flips = 0usize;
        refine_sharp_concav_lop_judge_one_based(
            &mut flips,
            segments.num_bdy_refine_segment,
            mrl_new,
            triangle_neighbors,
            cells_on_triangle_new,
            &sjx_child,
            &segments.bdy_refine_segment,
            &segments_before,
            &segments.n_bdy_refine_segment,
            &mut lop_rows,
            &mut lop_counts,
        )?;
        // `MOD_refine.F90:477`. Each half of this judge is guarded on its own
        // count in the Fortran; the port checks both up front, so a round whose
        // concavities produced neither segments nor pairs has to be skipped
        // rather than refused.
        if let Some(weak) = weak
            .as_mut()
            .filter(|weak| weak.num_weak_concav_segment > 0 || weak.num_weak_concav_pair > 0)
        {
            crate::refine_weak_concav_lop_judge_one_based(
                &mut flips,
                segments.num_bdy_refine_segment,
                weak.num_ref_weak_concav,
                weak.num_weak_concav_segment,
                weak.num_weak_concav_pair,
                mrl_new,
                triangle_neighbors,
                cells_on_triangle_new,
                &sjx_child,
                &mut weak.weak_concav_segment,
                &weak_before,
                &weak.n_weak_concav_segment,
                &weak.weak_concav_pair,
                &mut lop_rows,
                &mut lop_counts,
            )?;
        }
        if flips > 0 {
            for (index, count) in lop_counts.iter().enumerate() {
                lop_candidates.extend_from_slice(&lop_rows[index][..(*count).min(num_end)]);
            }
            let last_mp = *num_mp.last().expect("seeded");
            let last_wp = *num_wp.last().expect("seeded");
            num_mp.push(last_mp + flips);
            num_wp.push(last_wp);
            let accepted = refine_delaunay_lop_one_based(
                num_mp.len() - 1,
                flips,
                num_mp,
                num_wp,
                triangle_points,
                cell_points,
                cells_on_triangle_new,
                &lop_candidates,
                settings.protect_triangle_quality,
            )?;
            flipped += accepted;
        }
        let mut flips_round = FlipRound::default();
        for (row, (now, was)) in cells_on_triangle_new.iter().zip(&before_flips).enumerate() {
            if now == was {
                continue;
            }
            if *now == [1, 1, 1] {
                flips_round.consumed.push((row, *was));
            } else {
                flips_round.created.push((row, *now));
            }
        }
        if !flips_round.created.is_empty() {
            lineage.flips.push(flips_round);
        }
        for (parent, children) in sjx_child.iter_mut().enumerate() {
            if *children != [0, 0] {
                lineage.split_parents.push((parent, *children));
            }
            *children = [0, 0];
        }
    }

    Ok((flipped, lineage))
}

/// Where the rows of a classic round's transition band came from.
#[derive(Default)]
struct TransitionLineage {
    /// Each one-into-two split: the old triangle and its two child rows.
    split_parents: Vec<(usize, [usize; 2])>,
    /// Per transition row round, what its Lawson flips consumed and created.
    flips: Vec<FlipRound>,
}

#[derive(Default)]
struct FlipRound {
    /// The rows the flips deleted, and their triangles as they were.
    consumed: Vec<(usize, [usize; 3])>,
    /// The rows the flips wrote, and their triangles.
    created: Vec<(usize, [usize; 3])>,
}

/// Build the red-green tables from the shared triangular mesh.
///
/// The container is named for Method-C because that is what built it, not
/// because the contents belong to Method-C: its W faces are the triangles this
/// pipeline calls `sjx`, and its M points are the polygon centres it calls `wp`
/// -- the triangles' corners. The base icosahedron and the global spring that
/// produce it are shared ground; the nesting is not, and none of it is used
/// here. A triangle has no stored coordinate, so its centre is built from its
/// three corners.
pub fn redgreen_mesh_from_triangular(
    mesh: &earthmesh_mesh::TriangularMesh,
    m_neighbors: &[earthmesh_mesh::IcosahedronMPointNeighbors],
) -> io::Result<RedGreenMesh> {
    if m_neighbors.len() < mesh.nmd + 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "M-point neighbours have {} rows for {} points",
                m_neighbors.len(),
                mesh.nmd
            ),
        ));
    }
    let cell_points: Vec<LonLatDegrees> = mesh
        .m_points
        .iter()
        .map(|point| earthmesh_mesh::xyz_to_lonlat_degrees(*point))
        .collect();

    let mut cells_on_triangle = vec![[1usize; 3]; mesh.nwd + 1];
    let mut triangle_points = vec![LonLatDegrees::new(0.0, 0.0); mesh.nwd + 1];
    for iw in 2..=mesh.nwd {
        let corners = mesh.w_faces[iw].im;
        cells_on_triangle[iw] = corners;
        let centre = crate::average_lonlat3(
            cell_points[corners[0]],
            cell_points[corners[1]],
            cell_points[corners[2]],
        )
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("W face {iw} has no representable centre"),
            )
        })?;
        triangle_points[iw] = centre;
    }

    let mut triangles_on_cell = vec![Vec::new(); mesh.nmd + 1];
    let mut n_triangles_on_cell = vec![0usize; mesh.nmd + 1];
    for im in 2..=mesh.nmd {
        let neighbors = m_neighbors[im];
        triangles_on_cell[im] = neighbors.iw[..neighbors.npoly.min(7)].to_vec();
        n_triangles_on_cell[im] = neighbors.npoly.min(7);
    }

    Ok(RedGreenMesh {
        // Slot 1 is the canonical placeholder and the only protected row on a
        // mesh this path has not refined yet.
        num_vertex: 1,
        num_center: 1,
        triangle_points,
        cell_points,
        cells_on_triangle,
        triangles_on_cell,
        n_triangles_on_cell,
        green_parents: Vec::new(),
        refinement_levels: vec![0; mesh.nwd + 1],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn icosahedron(nxp: usize) -> RedGreenMesh {
        let mesh =
            earthmesh_mesh::TriangularMesh::from_icosahedron(nxp, 0, 1.0, 0.25).expect("base mesh");
        let neighbors = mesh.m_neighbors.clone();
        redgreen_mesh_from_triangular(&mesh, &neighbors).expect("bridge")
    }

    #[test]
    fn an_unmarked_mesh_comes_back_unchanged() {
        let mesh = icosahedron(6);
        let marking = vec![0i32; mesh.triangle_count() + 1];

        let outcome =
            refine_redgreen_round_one_based(&mesh, &marking, &RedGreenSettings::default())
                .expect("nothing to do");

        assert_eq!(outcome.refined_triangle_count, 0);
        assert_eq!(outcome.mesh, mesh, "an empty marking must not move a point");
    }

    #[test]
    fn uniform_refinement_needs_no_transition_boundary() {
        let mesh = icosahedron(6);
        let mut marking = vec![1i32; mesh.triangle_count() + 1];
        marking[..=mesh.num_vertex].fill(0);

        let outcome =
            refine_redgreen_round_one_based(&mesh, &marking, &RedGreenSettings::default())
                .expect("uniform refinement has no seam to transition across");

        assert_eq!(
            outcome.refined_triangle_count,
            mesh.triangle_count() - mesh.num_vertex
        );
        assert_eq!(outcome.flipped_triangle_count, 0);
        let neighbors = earthmesh_mesh::triangle_neighbors_from_cell_membership_one_based(
            &outcome.mesh.cells_on_triangle,
            &outcome.mesh.triangles_on_cell,
            &outcome.mesh.n_triangles_on_cell,
        )
        .expect("uniformly refined mesh remains closed");
        assert!(neighbors[outcome.mesh.num_vertex + 1..]
            .iter()
            .all(|row| !row.contains(&0)));
    }

    #[test]
    fn transition_need_is_derived_from_the_refined_coarse_interface() {
        let mesh = icosahedron(6);
        let neighbors = triangle_neighbor_rows(&mesh).expect("closed mesh");
        let mut marking = vec![1i32; mesh.triangle_count() + 1];
        marking[..=mesh.num_vertex].fill(0);
        assert!(!has_refinement_interface(
            mesh.num_vertex,
            &neighbors,
            &marking
        ));

        marking[mesh.triangle_count()] = 0;
        assert!(has_refinement_interface(
            mesh.num_vertex,
            &neighbors,
            &marking
        ));
    }

    #[test]
    fn a_deeper_level_is_held_inside_the_one_above_it() {
        // A level marking ground that the level above is still transitioning
        // across would refine a resolution that has not settled. The halo
        // erodes the previous region and cancels what falls outside -- and the
        // count says so, because a silent cancel reads as "refined what you
        // asked for".
        let mesh = icosahedron(6);
        let previous: Vec<i32> = (0..=mesh.triangle_count())
            .map(|triangle| i32::from((40..70).contains(&triangle)))
            .collect();
        let mut marking = vec![0i32; mesh.triangle_count() + 1];
        for triangle in 40..70 {
            marking[triangle] = 1;
        }

        let held = refine_redgreen_round_inside(
            &mesh,
            &marking,
            &RedGreenSettings {
                halo: 2,
                ..RedGreenSettings::default()
            },
            Some(&previous),
        )
        .expect("a held round");
        let free = refine_redgreen_round_inside(
            &mesh,
            &marking,
            &RedGreenSettings {
                halo: 0,
                ..RedGreenSettings::default()
            },
            Some(&previous),
        )
        .expect("an unheld round");

        assert!(
            held.halo_cancelled_count > free.halo_cancelled_count,
            "eroding two rings must cancel more than eroding none: {held:?} vs {free:?}"
        );
        assert!(
            held.refined_triangle_count < free.refined_triangle_count,
            "and so refine less: {held:?} vs {free:?}"
        );
    }

    #[test]
    fn a_round_says_where_every_cell_went() {
        // Without this a caller cannot chain levels: the marking it holds is in
        // the old numbering, and a round renumbers. An unrefined round is the
        // identity, which is the case that would hide a dropped mapping.
        let mesh = icosahedron(6);
        let quiet = refine_redgreen_round_one_based(
            &mesh,
            &vec![0i32; mesh.triangle_count() + 1],
            &RedGreenSettings::default(),
        )
        .expect("nothing to do");
        assert_eq!(
            quiet.cell_renumbering,
            (0..=mesh.cell_count()).collect::<Vec<_>>(),
            "an untouched mesh maps each cell to itself"
        );

        let mut marking = vec![0i32; mesh.triangle_count() + 1];
        for triangle in 40..56 {
            marking[triangle] = 1;
        }
        let refined =
            refine_redgreen_round_one_based(&mesh, &marking, &RedGreenSettings::default())
                .expect("a refined round");
        assert!(
            refined.cell_renumbering.len() > 1,
            "a refined round must carry a mapping, not an empty one"
        );
        assert_eq!(
            refined.interior_marks.len(),
            refined.mesh.triangle_count() + 1
        );
        assert!(
            refined.interior_marks.contains(&1),
            "surviving red children must be carried to the next level"
        );
        assert!(
            refined.interior_marks.contains(&0),
            "green transition children must stay outside the settled interior"
        );
    }

    #[test]
    fn a_lone_marked_triangle_is_dropped_and_reported() {
        // One cell of refinement in a coarse field is not a region: the
        // transition rows around it would meet themselves. Dropping it is the
        // right answer, and saying so is the rest of the right answer -- a
        // silent drop reads as "refined what you asked for".
        let mesh = icosahedron(6);
        let mut marking = vec![0i32; mesh.triangle_count() + 1];
        marking[40] = 1;

        let outcome =
            refine_redgreen_round_one_based(&mesh, &marking, &RedGreenSettings::default())
                .expect("a lone mark is not an error");

        assert_eq!(outcome.isolated_dropped_count, 1);
        assert_eq!(outcome.refined_triangle_count, 0);
    }

    /// The property the whole path exists for: a patch nobody shaped for the
    /// algorithm refines, rather than being refused for its shape.
    ///
    /// This was blocked on three LOP judges that had transcribed Fortran's
    /// `do i = 1, num` as `1..=num` without the array gaining a slot to spare.
    /// `MOD_refine.F90:1411` allocates the segment tables with the column
    /// dimension *equal* to the count, so `size == num` and there is no
    /// placeholder column; the canonical `n + 1` convention applies to tables
    /// indexed by an entity id, and both dimensions of a segment table are
    /// counts.
    ///
    /// The driver also had to call `ref_sjx_isreverse_judge` between the
    /// forward and reverse halves of each transition round, which it did not.
    #[test]
    fn an_arbitrary_patch_is_grown_until_it_is_legal_rather_than_refused() {
        // The property this whole path exists for. Method-C would judge the
        // shape of this patch and could refuse it; here the judges add whatever
        // the triangulation needs and the round produces a mesh.
        let mesh = icosahedron(6);
        let mut marking = vec![0i32; mesh.triangle_count() + 1];
        let patch: Vec<usize> = (40..56).collect();
        for triangle in &patch {
            marking[*triangle] = 1;
        }

        let outcome =
            refine_redgreen_round_one_based(&mesh, &marking, &RedGreenSettings::default())
                .expect("an arbitrary patch must not be refused");

        assert!(
            outcome.refined_triangle_count >= patch.len() - outcome.isolated_dropped_count,
            "the round must split at least what survived the isolation drop: {outcome:?}"
        );
        assert!(
            outcome.mesh.triangle_count() > mesh.triangle_count(),
            "a refined mesh has more triangles than it started with: {} vs {}",
            outcome.mesh.triangle_count(),
            mesh.triangle_count()
        );
    }

    #[test]
    fn non_eliminated_weak_concavities_run_pair_splits_and_close_cleanly() {
        let mesh = icosahedron(6);
        let mut marking = vec![0i32; mesh.triangle_count() + 1];
        for triangle in 40..56 {
            marking[triangle] = 1;
        }
        let settings = RedGreenSettings {
            eliminate_weak_concavity: false,
            ..Default::default()
        };

        let outcome = refine_redgreen_round_one_based(&mesh, &marking, &settings)
            .expect("weak_concav_eliminate = false round must complete");

        assert!(
            outcome.refined_triangle_count > 0,
            "round must refine marked triangles: {outcome:?}"
        );
        assert!(
            outcome.mesh.triangle_count() > mesh.triangle_count(),
            "weak_concav_eliminate = false must grow the mesh"
        );
    }
}
