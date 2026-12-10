use std::io;

use earthmesh_core::GridMemory;
use rayon::prelude::*;

use crate::coordinates::{require_grid_coordinate_len, xyz_to_lonlat_degrees, CartesianPoint};

/// State-level port of `mkgrd.F90:grid_xyz2lonlat`.
///
/// The compatibility routine allocates `GLONM/GLATM/GLONW/GLATW` for the full
/// one-based grid footprint and fills entries up to `nma` and `nwa`. The Rust
/// state keeps the same placeholder-inclusive layout using zero-based vectors.
pub fn grid_xyz2lonlat_state(grid: &mut GridMemory) -> io::Result<()> {
    require_grid_coordinate_len("xem", grid.xem.len(), grid.nma)?;
    require_grid_coordinate_len("yem", grid.yem.len(), grid.nma)?;
    require_grid_coordinate_len("zem", grid.zem.len(), grid.nma)?;
    require_grid_coordinate_len("xew", grid.xew.len(), grid.nwa)?;
    require_grid_coordinate_len("yew", grid.yew.len(), grid.nwa)?;
    require_grid_coordinate_len("zew", grid.zew.len(), grid.nwa)?;

    grid.allocate_grid_lonlatmw(grid.nma, grid.nva, grid.nwa);
    (
        grid.glonm[..grid.nma].par_iter_mut(),
        grid.glatm[..grid.nma].par_iter_mut(),
        grid.xem[..grid.nma].par_iter(),
        grid.yem[..grid.nma].par_iter(),
        grid.zem[..grid.nma].par_iter(),
    )
        .into_par_iter()
        .for_each(|(glon, glat, &x, &y, &z)| {
            let lonlat = xyz_to_lonlat_degrees(CartesianPoint::new(x, y, z));
            *glon = lonlat.lon_degrees;
            *glat = lonlat.lat_degrees;
        });
    (
        grid.glonw[..grid.nwa].par_iter_mut(),
        grid.glatw[..grid.nwa].par_iter_mut(),
        grid.xew[..grid.nwa].par_iter(),
        grid.yew[..grid.nwa].par_iter(),
        grid.zew[..grid.nwa].par_iter(),
    )
        .into_par_iter()
        .for_each(|(glon, glat, &x, &y, &z)| {
            let lonlat = xyz_to_lonlat_degrees(CartesianPoint::new(x, y, z));
            *glon = lonlat.lon_degrees;
            *glat = lonlat.lat_degrees;
        });
    Ok(())
}

/// State-level `grid_xyz2lonlat` for direct Canonical one-based arrays.
///
/// Index `0` is kept unused and records `1..=nma` / `1..=nwa` are filled.
pub fn grid_xyz2lonlat_one_based_state(grid: &mut GridMemory) -> io::Result<()> {
    require_grid_coordinate_len("xem", grid.xem.len(), grid.nma + 1)?;
    require_grid_coordinate_len("yem", grid.yem.len(), grid.nma + 1)?;
    require_grid_coordinate_len("zem", grid.zem.len(), grid.nma + 1)?;
    require_grid_coordinate_len("xew", grid.xew.len(), grid.nwa + 1)?;
    require_grid_coordinate_len("yew", grid.yew.len(), grid.nwa + 1)?;
    require_grid_coordinate_len("zew", grid.zew.len(), grid.nwa + 1)?;

    grid.allocate_grid_lonlatmw(grid.nma + 1, grid.nva + 1, grid.nwa + 1);
    if grid.nma >= 1 {
        let nma_len = grid.nma + 1;
        (
            grid.glonm[1..nma_len].par_iter_mut(),
            grid.glatm[1..nma_len].par_iter_mut(),
            grid.xem[1..nma_len].par_iter(),
            grid.yem[1..nma_len].par_iter(),
            grid.zem[1..nma_len].par_iter(),
        )
            .into_par_iter()
            .for_each(|(glon, glat, &x, &y, &z)| {
                let lonlat = xyz_to_lonlat_degrees(CartesianPoint::new(x, y, z));
                *glon = lonlat.lon_degrees;
                *glat = lonlat.lat_degrees;
            });
    }
    if grid.nwa >= 1 {
        let nwa_len = grid.nwa + 1;
        (
            grid.glonw[1..nwa_len].par_iter_mut(),
            grid.glatw[1..nwa_len].par_iter_mut(),
            grid.xew[1..nwa_len].par_iter(),
            grid.yew[1..nwa_len].par_iter(),
            grid.zew[1..nwa_len].par_iter(),
        )
            .into_par_iter()
            .for_each(|(glon, glat, &x, &y, &z)| {
                let lonlat = xyz_to_lonlat_degrees(CartesianPoint::new(x, y, z));
                *glon = lonlat.lon_degrees;
                *glat = lonlat.lat_degrees;
            });
    }
    Ok(())
}

pub fn grid_cartesian_xy_to_lonlat_placeholders_one_based_state(
    grid: &mut GridMemory,
) -> io::Result<()> {
    require_grid_coordinate_len("xem", grid.xem.len(), grid.nma + 1)?;
    require_grid_coordinate_len("yem", grid.yem.len(), grid.nma + 1)?;
    require_grid_coordinate_len("xew", grid.xew.len(), grid.nwa + 1)?;
    require_grid_coordinate_len("yew", grid.yew.len(), grid.nwa + 1)?;

    grid.allocate_grid_lonlatmw(grid.nma + 1, grid.nva + 1, grid.nwa + 1);
    for im in 1..=grid.nma {
        grid.glonm[im] = grid.xem[im];
        grid.glatm[im] = grid.yem[im];
    }
    for iw in 1..=grid.nwa {
        grid.glonw[iw] = grid.xew[iw];
        grid.glatw[iw] = grid.yew[iw];
    }
    Ok(())
}
