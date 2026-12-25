use super::*;

/// In-memory Rust orchestration for the global `mkgrd.F90:gridinit` mesh path.
///
/// This composes the current deterministic kernels without writing NetCDF:
/// `method_c_gridinit_factorization_canonical` -> `TriangularMesh` expansion
/// -> `voronoi_grid_from_triangular_mesh`
/// -> `pcvt_adjust_voronoi_grid_state` -> `grid_xyz2lonlat_one_based_state`.
/// The returned state intentionally remains one-based so callers can pass it to
/// `earthmesh_cli::write_gridfile_from_one_based_state` at the I/O boundary.
pub fn gridinit_voronoi_state_canonical(
    nxp0: usize,
    nspring: usize,
    beta: f64,
    spring_relax: f64,
    max_tris: usize,
) -> io::Result<VoronoiGridState> {
    let triangle_count = crate::icosahedron_counts_canonical(nxp0)
        .map(|counts| counts.nwd - 1)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid Method-C gridinit NXP {nxp0}"),
            )
        })?;
    if triangle_count > max_tris {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Method-C gridinit triangle count {triangle_count} exceeds max_tris {max_tris}"
            ),
        ));
    }

    let factors = crate::method_c_gridinit_factorization_canonical(nxp0).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid Method-C gridinit NXP {nxp0}"),
        )
    })?;
    let mut mesh = TriangularMesh::from_icosahedron(factors.base_nxp, nspring, beta, spring_relax)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "failed to build validated Method-C icosahedron grid",
            )
        })?;
    if factors.expansion_factor > 1 {
        mesh = mesh.expand_by_factor(factors.expansion_factor)?;
    }

    let mut state =
        voronoi_grid_from_triangular_mesh(&mesh, METHOD_C_CANONICAL_EARTH_RADIUS_METERS)?;
    pcvt_adjust_voronoi_grid_state(&mut state)?;
    grid_xyz2lonlat_one_based_state(&mut state.grid)?;
    Ok(state)
}

/// Build a globally uniform spherical Voronoi grid state directly at `nxp0`
/// using `I_h` symmetry-reduced universal `Hybrid HR95 + SCVT` optimization in
/// full `f64` precision.
pub fn gridinit_voronoi_state_primal_dual(
    nxp0: usize,
    objective: PrimalDualObjective,
    max_tris: usize,
) -> io::Result<VoronoiGridState> {
    let triangle_count = crate::icosahedron_counts_canonical(nxp0)
        .map(|counts| counts.nwd - 1)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid icosahedron subdivision NXP {nxp0}"),
            )
        })?;
    if triangle_count > max_tris {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "gridinit triangle count {triangle_count} exceeds max_tris {max_tris}"
            ),
        ));
    }

    let mesh = TriangularMesh::from_icosahedron_primal_dual(nxp0, objective)?;
    let mut state =
        voronoi_grid_from_triangular_mesh(&mesh, METHOD_C_CANONICAL_EARTH_RADIUS_METERS)?;
    pcvt_adjust_voronoi_grid_state(&mut state)?;
    grid_xyz2lonlat_one_based_state(&mut state.grid)?;
    Ok(state)
}

/// Build a globally uniform spherical Voronoi grid state directly at `nxp0`
/// using any [`UniformMeshObjective`] (including variational 3-term hybrids
/// such as [`UniformMeshObjective::HarmonicDualOrthogonal`]) in pole-aligned
/// orientation (`±90°, ±26.565°`).
pub fn gridinit_voronoi_state_uniform(
    nxp0: usize,
    objective: UniformMeshObjective,
    max_tris: usize,
) -> io::Result<VoronoiGridState> {
    let triangle_count = crate::icosahedron_counts_canonical(nxp0)
        .map(|counts| counts.nwd - 1)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid icosahedron subdivision NXP {nxp0}"),
            )
        })?;
    if triangle_count > max_tris {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("gridinit triangle count {triangle_count} exceeds max_tris {max_tris}"),
        ));
    }

    let mesh = TriangularMesh::from_icosahedron_uniform_objective(nxp0, objective)?;
    let mut state =
        voronoi_grid_from_triangular_mesh(&mesh, METHOD_C_CANONICAL_EARTH_RADIUS_METERS)?;
    pcvt_adjust_voronoi_grid_state(&mut state)?;
    grid_xyz2lonlat_one_based_state(&mut state.grid)?;
    Ok(state)
}
