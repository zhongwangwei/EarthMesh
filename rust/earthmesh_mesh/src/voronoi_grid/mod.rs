use std::io;

use earthmesh_core::{GridMemory, IjTabs, ItabM, ItabW};
use rayon::prelude::*;

use crate::coordinates::normalize_cartesian_to_radius;
use crate::{CartesianPoint, IcosahedronRelaxedGrid, TriangularMesh};

/// One-based grid/connectivity state after `mkgrd.F90:voronoi`, before `pcvt`.
#[derive(Debug, Clone, PartialEq)]
pub struct VoronoiGridState {
    pub grid: GridMemory,
    pub tabs: IjTabs,
    pub impent: [usize; 12],
}

/// Port the global icosahedron branch of `mkgrd.F90:voronoi`.
///
/// The returned vectors intentionally keep Canonical-compatible one-based slots:
/// index `0` is unused, and valid records live in `1..=nma` and `1..=nwa`.
pub fn voronoi_grid_from_icosahedron_relaxed(
    relaxed: &IcosahedronRelaxedGrid,
    radius: f64,
) -> io::Result<VoronoiGridState> {
    let mesh = TriangularMesh::from_relaxed_icosahedron(relaxed);
    voronoi_grid_from_triangular_mesh(&mesh, radius)
}

/// Convert a generic Method-C Delaunay mesh to the Voronoi grid state used by the
/// existing EarthMesh gridfile writers.
///
/// This is the Method-C replacement boundary for `mkgrd.F90:voronoi`: callers should
/// produce or refine an [`TriangularMesh`], validate it, then call this
/// adapter at the output boundary.
pub fn voronoi_grid_from_triangular_mesh(
    mesh: &TriangularMesh,
    radius: f64,
) -> io::Result<VoronoiGridState> {
    voronoi_grid_from_triangular_mesh_with_projection(mesh, radius, true)
}

pub fn voronoi_grid_from_triangular_mesh_cartesian(
    mesh: &TriangularMesh,
    radius: f64,
) -> io::Result<VoronoiGridState> {
    voronoi_grid_from_triangular_mesh_with_projection(mesh, radius, false)
}

fn voronoi_grid_from_triangular_mesh_with_projection(
    mesh: &TriangularMesh,
    radius: f64,
    project_cell_centers_to_radius: bool,
) -> io::Result<VoronoiGridState> {
    if project_cell_centers_to_radius && (!radius.is_finite() || radius <= 0.0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Voronoi projection radius {radius} must be positive and finite"),
        ));
    }
    mesh.validate_topology()?;

    let mut grid = GridMemory {
        nma: mesh.nwd,
        nua: mesh.nud,
        nva: mesh.nud,
        nwa: mesh.nmd,
        mma: mesh.nwd,
        mua: mesh.nud,
        mva: mesh.nud,
        mwa: mesh.nmd,
        ..GridMemory::default()
    };
    grid.allocate_xyzem(grid.nma + 1);
    grid.allocate_xyzew(grid.nwa + 1);

    if grid.nwa >= 1 {
        let nwa_len = grid.nwa + 1;
        (
            grid.xew[1..nwa_len].par_iter_mut(),
            grid.yew[1..nwa_len].par_iter_mut(),
            grid.zew[1..nwa_len].par_iter_mut(),
            mesh.m_points[1..nwa_len].par_iter(),
        )
            .into_par_iter()
            .for_each(|(xw, yw, zw, point)| {
                *xw = point.x;
                *yw = point.y;
                *zw = point.z;
            });
    }

    if grid.nma >= 2 {
        let nma_len = grid.nma + 1;
        let m_points = &mesh.m_points;
        (
            grid.xem[2..nma_len].par_iter_mut(),
            grid.yem[2..nma_len].par_iter_mut(),
            grid.zem[2..nma_len].par_iter_mut(),
            mesh.w_faces[2..nma_len].par_iter(),
        )
            .into_par_iter()
            .try_for_each(|(xm, ym, zm, face)| -> io::Result<()> {
                if face.im.iter().any(|&idx| idx < 2 || idx >= m_points.len()) {
                    return Ok(());
                }
                let p1 = m_points[face.im[0]];
                let p2 = m_points[face.im[1]];
                let p3 = m_points[face.im[2]];
                let barycenter = CartesianPoint::new(
                    (p1.x + p2.x + p3.x) / 3.0,
                    (p1.y + p2.y + p3.y) / 3.0,
                    (p1.z + p2.z + p3.z) / 3.0,
                );
                let point = if project_cell_centers_to_radius {
                    normalize_cartesian_to_radius(barycenter, radius)?
                } else {
                    barycenter
                };
                *xm = point.x;
                *ym = point.y;
                *zm = point.z;
                Ok(())
            })?;
    }

    let mut tabs = IjTabs::allocate(grid.nma + 1, grid.nva + 1, grid.nwa + 1);
    if grid.nwa >= 2 {
        let nwa_len = grid.nwa + 1;
        tabs.w[2..nwa_len]
            .par_iter_mut()
            .enumerate()
            .for_each(|(offset, tab)| {
                let iw = offset + 2;
                let neighbor = &mesh.m_neighbors[iw];
                let metadata = mesh.m_metadata[iw];
                *tab = ItabW {
                    iwp: iw as i32,
                    iwglobe: iw as i32,
                    npoly: neighbor.npoly as i32,
                    mrlw: metadata.mrlm as i32,
                    mrlw_orig: metadata.mrlm_orig as i32,
                    ngr: metadata.ngr as i32,
                    im: neighbor.iw.map(|value| value as i32),
                    iv: neighbor.iu.map(|value| value as i32),
                    ..ItabW::default()
                };
            });
    }
    if grid.nma >= 2 {
        let nma_len = grid.nma + 1;
        tabs.m[2..nma_len]
            .par_iter_mut()
            .enumerate()
            .for_each(|(offset, tab)| {
                let im = offset + 2;
                let face = &mesh.w_faces[im];
                *tab = ItabM {
                    imp: im as i32,
                    imglobe: im as i32,
                    npoly: face.npoly as i32,
                    mrlm: face.mrlw as i32,
                    mrlm_orig: face.mrlw_orig as i32,
                    ngr: face.ngr as i32,
                    iv: face.iu.map(|value| value as i32),
                    iw: face.im.map(|value| value as i32),
                    ..ItabM::default()
                };
            });
    }

    Ok(VoronoiGridState {
        grid,
        tabs,
        impent: mesh.impent,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spherical_voronoi_rejects_invalid_radius() {
        let mesh = TriangularMesh::from_icosahedron(1, 0, 1.0, 0.25).expect("valid Method-C mesh");
        for radius in [-1.0, 0.0, f64::NAN, f64::INFINITY] {
            let error = voronoi_grid_from_triangular_mesh(&mesh, radius)
                .expect_err("invalid spherical radius must be rejected");
            assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        }
    }
}
