pub mod heterogeneity;

use crate::fingerprint::mesh_fingerprint;
use crate::remap::{voronoi_rings, ConservativeRemap};
use earthmesh_mesh::MeshState;
use rayon::prelude::*;
use std::collections::BinaryHeap;

mod sealed {
    pub trait Sealed {}
}

pub trait LevelFieldRole: sealed::Sealed {}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SourceRole;
impl sealed::Sealed for SourceRole {}
impl LevelFieldRole for SourceRole {}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TargetRole;
impl sealed::Sealed for TargetRole {}
impl LevelFieldRole for TargetRole {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CellLevelField<R: LevelFieldRole> {
    active_sites: Vec<usize>,
    levels: Vec<usize>,
    _role: std::marker::PhantomData<R>,
}

pub type SourceLevelField = CellLevelField<SourceRole>;
pub type TargetLevelField = CellLevelField<TargetRole>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RasterLevelField {
    nlon: usize,
    nlat: usize,
    levels: Vec<usize>,
}

impl RasterLevelField {
    pub fn new(nlon: usize, nlat: usize, levels: Vec<usize>) -> Result<Self, String> {
        if nlon < 4 || nlat < 2 {
            return Err("raster level field needs at least 4x2 cells".into());
        }
        let expected = nlon
            .checked_mul(nlat)
            .ok_or("raster level field dimensions overflow usize")?;
        if levels.len() != expected {
            return Err(format!(
                "raster level field has {} rows but {nlon}x{nlat} needs {expected}",
                levels.len()
            ));
        }
        Ok(Self { nlon, nlat, levels })
    }

    pub fn nlon(&self) -> usize {
        self.nlon
    }

    pub fn nlat(&self) -> usize {
        self.nlat
    }

    pub fn levels(&self) -> &[usize] {
        &self.levels
    }

    #[cfg(test)]
    fn spherical_cells(&self) -> Vec<Vec<(f64, f64)>> {
        let dlon = 360.0 / self.nlon as f64;
        let dlat = 180.0 / self.nlat as f64;
        (0..self.levels.len())
            .map(|cell| self.spherical_cell(cell, dlon, dlat))
            .collect()
    }

    /// Exact structured-raster max-overlapping level query with 16x16 tile-max
    /// pruning and zero global raster-polygon allocation.
    ///
    /// Preserves the exact tie-breaking semantics of
    /// `ConservativeRemap::spherical_overlap` + `maximum_overlapping_levels`
    /// by scanning candidate raster cells in strictly ascending row-major order
    /// and using the same `overlap_fraction > 1.0e-14` predicate.
    pub(crate) fn maximum_overlapping_levels_exact(
        &self,
        target_rings: &[Vec<(f64, f64)>],
    ) -> Result<(Vec<usize>, Vec<Option<usize>>), String> {
        use earthmesh_boundary::SphericalCap;
        use earthmesh_geometry::{Point, PreparedSphericalPolygon};

        if target_rings.is_empty() {
            return Err("spherical overlap needs non-empty target cells".into());
        }
        const TILE: usize = 16;
        let nlon = self.nlon;
        let nlat = self.nlat;
        let ntx = nlon.div_ceil(TILE);
        let nty = nlat.div_ceil(TILE);
        let mut tile_max = vec![0usize; ntx * nty];
        for j in 0..nlat {
            let ty_base = (j / TILE) * ntx;
            let row = j * nlon;
            for i in 0..nlon {
                let lvl = self.levels[row + i];
                if lvl > 0 {
                    let slot = &mut tile_max[ty_base + i / TILE];
                    if lvl > *slot {
                        *slot = lvl;
                    }
                }
            }
        }
        let dlon = 360.0 / nlon as f64;
        let dlat = 180.0 / nlat as f64;
        let lat_pad = dlat.max(0.5 * dlon);

        let per_target = target_rings
            .par_iter()
            .enumerate()
            .map(
                |(target, ring)| -> Result<(usize, Option<usize>, f64), String> {
                    let target_ring: Vec<Point> = ring
                        .iter()
                        .map(|&(lon, lat)| Point::new(lon, lat))
                        .collect();
                    let polygon = PreparedSphericalPolygon::new(&target_ring)
                        .map_err(|error| format!("invalid spherical cell {target}: {error}"))?;
                    let target_area = earthmesh_geometry::try_spherical_polygon_area(&target_ring)
                        .map_err(|error| format!("invalid spherical cell {target}: {error:?}"))?
                        .minor_sr;
                    if !target_area.is_finite() || target_area <= 0.0 {
                        return Err(format!(
                            "invalid spherical cell {target}: non-positive area"
                        ));
                    }
                    let target_cap = SphericalCap::for_rings(std::slice::from_ref(&target_ring))
                        .ok_or_else(|| format!("target cell {target} has no spherical cap"))?;
                    let (lon, lat) = target_cap.center_lon_lat_degrees();
                    let radius = target_cap.radius_radians();
                    let (south, north) = (
                        lat - radius.to_degrees() - lat_pad,
                        lat + radius.to_degrees() + lat_pad,
                    );
                    let row_of = |lat_deg: f64| {
                        (((lat_deg + 90.0) / dlat).floor().max(0.0) as usize).min(nlat - 1)
                    };
                    let row_lo = row_of(south);
                    let row_hi = row_of(north);
                    let half_width =
                        if south <= -90.0 || north >= 90.0 || radius >= std::f64::consts::FRAC_PI_2
                        {
                            None
                        } else {
                            let sine = radius.sin() / lat.to_radians().cos();
                            (sine < 1.0).then(|| sine.asin().to_degrees() + dlon)
                        };
                    let wrapped_cols: Vec<usize>;
                    let (full_cols, cols_slice): (bool, &[usize]) =
                        match half_width.filter(|&half| 2.0 * half + dlon < 360.0) {
                            None => {
                                wrapped_cols = Vec::new();
                                (true, &wrapped_cols)
                            }
                            Some(half) => {
                                let first = ((lon - half + 180.0) / dlon).floor() as isize;
                                let last = ((lon + half + 180.0) / dlon).floor() as isize;
                                let mut set = std::collections::BTreeSet::new();
                                for column in first..=last {
                                    set.insert(column.rem_euclid(nlon as isize) as usize);
                                }
                                wrapped_cols = set.into_iter().collect();
                                (false, &wrapped_cols)
                            }
                        };
                    let tx_lo = if full_cols { 0 } else { usize::MAX };
                    let mut box_max = 0usize;
                    for ty in (row_lo / TILE)..=(row_hi / TILE) {
                        let t_row = ty * ntx;
                        if full_cols {
                            for tx in tx_lo..ntx {
                                box_max = box_max.max(tile_max[t_row + tx]);
                            }
                        } else {
                            for &i in cols_slice {
                                box_max = box_max.max(tile_max[t_row + i / TILE]);
                            }
                        }
                    }
                    if box_max == 0 {
                        return Ok((0, None, target_area));
                    }

                    let mut best_level = 0usize;
                    let mut best_source = None;
                    'rows: for j in row_lo..=row_hi {
                        let ty_base = (j / TILE) * ntx;
                        let row_base = j * nlon;
                        if full_cols {
                            for tx in 0..ntx {
                                if tile_max[ty_base + tx] <= best_level {
                                    continue;
                                }
                                let i_start = tx * TILE;
                                let i_end = (i_start + TILE).min(nlon);
                                for i in i_start..i_end {
                                    let cell = row_base + i;
                                    let level = self.levels[cell];
                                    if level <= best_level {
                                        continue;
                                    }
                                    if Self::cell_overlaps_target(
                                        self, cell, dlon, dlat, &polygon, target_cap,
                                    )? {
                                        best_level = level;
                                        best_source = Some(cell);
                                        if best_level == box_max {
                                            break 'rows;
                                        }
                                    }
                                }
                            }
                        } else {
                            for &i in cols_slice {
                                if tile_max[ty_base + i / TILE] <= best_level {
                                    continue;
                                }
                                let cell = row_base + i;
                                let level = self.levels[cell];
                                if level <= best_level {
                                    continue;
                                }
                                if Self::cell_overlaps_target(
                                    self, cell, dlon, dlat, &polygon, target_cap,
                                )? {
                                    best_level = level;
                                    best_source = Some(cell);
                                    if best_level == box_max {
                                        break 'rows;
                                    }
                                }
                            }
                        }
                    }
                    Ok((best_level, best_source, target_area))
                },
            )
            .collect::<Result<Vec<_>, String>>()?;

        let total_area: f64 = per_target.iter().map(|&(_, _, a)| a).sum();
        let sphere_area = 4.0 * std::f64::consts::PI;
        if !total_area.is_finite() || ((total_area - sphere_area).abs() / sphere_area) > 1.0e-5 {
            return Err(format!(
                "raster-to-Voronoi overlap closure failed: total Voronoi area {total_area:.12} != 4*pi"
            ));
        }

        let mut required_levels = Vec::with_capacity(per_target.len());
        let mut source_for_target = Vec::with_capacity(per_target.len());
        for (lvl, src, _) in per_target {
            required_levels.push(lvl);
            source_for_target.push(src);
        }
        Ok((required_levels, source_for_target))
    }

    fn cell_overlaps_target(
        &self,
        cell: usize,
        dlon: f64,
        dlat: f64,
        polygon: &earthmesh_geometry::PreparedSphericalPolygon,
        target_cap: earthmesh_boundary::SphericalCap,
    ) -> Result<bool, String> {
        use earthmesh_boundary::SphericalCap;
        use earthmesh_geometry::{Point, PreparedSphericalPolygon};

        let raw = self.spherical_cell(cell, dlon, dlat);
        let pts: Vec<Point> = raw
            .into_iter()
            .map(|(lon, lat)| Point::new(lon, lat))
            .collect();
        let Some(src_cap) = SphericalCap::for_rings(std::slice::from_ref(&pts)) else {
            return Ok(false);
        };
        if !target_cap.overlaps(src_cap) {
            return Ok(false);
        }
        let src_poly = PreparedSphericalPolygon::new(&pts)
            .map_err(|error| format!("invalid source raster cell {cell}: {error}"))?;
        let fraction = polygon
            .overlap_fraction(&src_poly)
            .map_err(|error| format!("source {cell} overlap failed: {error}"))?;
        Ok(fraction > 1.0e-14)
    }

    /// The raster cells that may overlap `rings`, as polygons, with their
    /// numbers in ascending order: those whose latitude-longitude box meets
    /// the box of the rings' joint cap, widened by a cell for the bulge of a
    /// cell's great-circle edges. A projection onto a region needs only
    /// these, however fine the raster covering the globe; in ascending order
    /// they keep the overlaps' order, so the projection is the same float
    /// for float.
    pub(crate) fn spherical_cells_near(
        &self,
        rings: &[Vec<(f64, f64)>],
    ) -> Result<(crate::remap::Rings, Vec<usize>), String> {
        let points = rings
            .iter()
            .map(|ring| {
                ring.iter()
                    .map(|&(lon, lat)| earthmesh_geometry::Point::new(lon, lat))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let cap = earthmesh_boundary::SphericalCap::for_rings(&points)
            .ok_or("the projected cells have no spherical cap")?;
        let (lon, lat) = cap.center_lon_lat_degrees();
        let radius = cap.radius_radians();
        let dlon = 360.0 / self.nlon as f64;
        let dlat = 180.0 / self.nlat as f64;
        let lat_pad = dlat.max(0.5 * dlon);
        let (south, north) = (
            lat - radius.to_degrees() - lat_pad,
            lat + radius.to_degrees() + lat_pad,
        );
        let row = |lat: f64| (((lat + 90.0) / dlat).floor().max(0.0) as usize).min(self.nlat - 1);
        let rows = row(south)..=row(north);
        // Tangent meridians bound a cap clear of the poles.
        let half_width = if south <= -90.0 || north >= 90.0 || radius >= std::f64::consts::FRAC_PI_2
        {
            None
        } else {
            let sine = radius.sin() / lat.to_radians().cos();
            (sine < 1.0).then(|| sine.asin().to_degrees() + dlon)
        };
        let columns = match half_width.filter(|&half| 2.0 * half + dlon < 360.0) {
            None => (0..self.nlon).collect::<Vec<_>>(),
            Some(half) => {
                let first = ((lon - half + 180.0) / dlon).floor() as isize;
                let last = ((lon + half + 180.0) / dlon).floor() as isize;
                (first..=last)
                    .map(|column| column.rem_euclid(self.nlon as isize) as usize)
                    .collect::<std::collections::BTreeSet<_>>()
                    .into_iter()
                    .collect()
            }
        };
        let mut cells = Vec::new();
        let mut ids = Vec::new();
        for row in rows {
            for &column in &columns {
                let cell = row * self.nlon + column;
                cells.push(self.spherical_cell(cell, dlon, dlat));
                ids.push(cell);
            }
        }
        Ok((cells, ids))
    }

    /// Raster cell `cell` (row-major from the south-west) as a spherical
    /// polygon; the polar rows are triangles meeting at the pole.
    pub(crate) fn spherical_cell(&self, cell: usize, dlon: f64, dlat: f64) -> Vec<(f64, f64)> {
        let (j, i) = (cell / self.nlon, cell % self.nlon);
        let south = -90.0 + j as f64 * dlat;
        let north = south + dlat;
        let west = -180.0 + i as f64 * dlon;
        let east = west + dlon;
        if j == 0 {
            vec![(0.0, -90.0), (east, north), (west, north)]
        } else if j + 1 == self.nlat {
            vec![(west, south), (east, south), (0.0, 90.0)]
        } else {
            vec![(west, south), (east, south), (east, north), (west, north)]
        }
    }
}

impl<R: LevelFieldRole> CellLevelField<R> {
    pub fn from_active_voronoi_cells(mesh: &MeshState, levels: Vec<usize>) -> Result<Self, String> {
        let active_sites = mesh.active_vertex_slots().collect::<Vec<_>>();
        if levels.len() != active_sites.len() {
            return Err(format!(
                "level field has {} rows but mesh has {} active Voronoi cells",
                levels.len(),
                active_sites.len()
            ));
        }
        Ok(Self {
            active_sites,
            levels,
            _role: std::marker::PhantomData,
        })
    }

    pub fn levels(&self) -> &[usize] {
        &self.levels
    }

    pub fn active_sites(&self) -> &[usize] {
        &self.active_sites
    }

    fn validate_for(&self, mesh: &MeshState) -> Result<(), String> {
        let current = mesh.active_vertex_slots().collect::<Vec<_>>();
        if self.active_sites != current {
            return Err("level field active cell ids do not match the mesh".into());
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RequirementWitness {
    pub kind: &'static str,
    pub target_cell: usize,
    pub target_site: usize,
    pub source_cell: Option<usize>,
    pub source_site: Option<usize>,
    pub neighbour_cell: Option<usize>,
    pub neighbour_site: Option<usize>,
    pub required_level: usize,
    pub delivered_level: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FinalCellRequirementReport {
    target_fingerprint: u64,
    target_cells: usize,
    physical_residuals: usize,
    balance_residuals: usize,
    required_levels: Vec<usize>,
    witnesses: Vec<RequirementWitness>,
}

impl FinalCellRequirementReport {
    pub fn target_cells(&self) -> usize {
        self.target_cells
    }

    pub(crate) fn target_fingerprint(&self) -> u64 {
        self.target_fingerprint
    }

    pub fn physical_residuals(&self) -> usize {
        self.physical_residuals
    }

    pub fn balance_residuals(&self) -> usize {
        self.balance_residuals
    }

    pub fn required_levels(&self) -> &[usize] {
        &self.required_levels
    }

    pub fn witnesses(&self) -> &[RequirementWitness] {
        &self.witnesses
    }
}

pub type FinalCellRequirementCertificate = FinalCellRequirementReport;
pub type FinalCellRequirementResiduals = FinalCellRequirementReport;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FinalCellRequirementError {
    InvalidInput(String),
    Residuals(FinalCellRequirementResiduals),
}

impl FinalCellRequirementError {
    pub fn physical_residuals(&self) -> usize {
        match self {
            Self::InvalidInput(_) => 0,
            Self::Residuals(report) => report.physical_residuals(),
        }
    }

    pub fn balance_residuals(&self) -> usize {
        match self {
            Self::InvalidInput(_) => 0,
            Self::Residuals(report) => report.balance_residuals(),
        }
    }

    pub fn witnesses(&self) -> &[RequirementWitness] {
        match self {
            Self::InvalidInput(_) => &[],
            Self::Residuals(report) => report.witnesses(),
        }
    }
}

impl std::fmt::Display for FinalCellRequirementError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidInput(reason) => formatter.write_str(reason),
            Self::Residuals(report) => write!(
                formatter,
                "{} physical and {} balance residual(s)",
                report.physical_residuals(),
                report.balance_residuals()
            ),
        }
    }
}

impl std::error::Error for FinalCellRequirementError {}

pub fn certify_final_cell_requirements(
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    max_adjacent_level_delta: usize,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    let remap = if source_mesh == target_mesh {
        ConservativeRemap::identity_for_mesh(target_mesh)
    } else {
        ConservativeRemap::between_voronoi_meshes(source_mesh, target_mesh)
            .map_err(FinalCellRequirementError::InvalidInput)?
    };
    certify_final_cell_requirements_with_remap(
        source_mesh,
        source_levels,
        target_mesh,
        target_levels,
        max_adjacent_level_delta,
        &remap,
    )
}

pub fn certify_final_cell_requirements_with_remap(
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    max_adjacent_level_delta: usize,
    remap: &ConservativeRemap,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    let report = final_cell_requirement_report(
        source_mesh,
        source_levels,
        target_mesh,
        target_levels,
        max_adjacent_level_delta,
        remap,
    )
    .map_err(FinalCellRequirementError::InvalidInput)?;
    if report.physical_residuals == 0 && report.balance_residuals == 0 {
        Ok(report)
    } else {
        Err(FinalCellRequirementError::Residuals(report))
    }
}

pub fn certify_final_cell_requirements_from_raster(
    source_levels: &RasterLevelField,
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    max_adjacent_level_delta: usize,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    target_levels
        .validate_for(target_mesh)
        .map_err(FinalCellRequirementError::InvalidInput)?;
    let target_rings =
        voronoi_rings(target_mesh).map_err(FinalCellRequirementError::InvalidInput)?;
    let (required_levels, source_for_target) = source_levels
        .maximum_overlapping_levels_exact(&target_rings)
        .map_err(FinalCellRequirementError::InvalidInput)?;
    let report = final_report_from_required_levels(
        target_mesh,
        target_levels,
        required_levels,
        source_for_target,
        None,
        max_adjacent_level_delta,
        None,
    );
    if report.physical_residuals == 0 && report.balance_residuals == 0 {
        Ok(report)
    } else {
        Err(FinalCellRequirementError::Residuals(report))
    }
}

/// The raster's requirement on the cells of a built region (on-demand
/// reverse coarsening): the highest level among the raster cells each cell
/// overlaps, for every active site of `mesh` in slot order. Sites in
/// `cellless` -- the region's open edge, on the frame's far side -- have no
/// cell and require level zero by construction. The overlap is certified as
/// on the whole sphere, its tolerances scaled by `whole_cells`, so each
/// cell gets the level the whole sphere's projection gives it.
pub fn region_required_levels_from_raster(
    raster: &RasterLevelField,
    mesh: &MeshState,
    cellless: &std::collections::BTreeSet<usize>,
    whole_cells: usize,
) -> Result<Vec<usize>, String> {
    region_required_levels_with_sources_selected(
        raster,
        mesh,
        |site| cellless.contains(&site),
        whole_cells,
    )
    .map(|levels| levels.0)
}

/// `certify_final_cell_requirements_from_raster` on the final mesh of a
/// built region published without the rest of the sphere: every cell off
/// the outer boundary (`cellless`) gets the raster's requirement as
/// `region_required_levels_from_raster` projects it, the boundary sites --
/// on the frame's far side, settled by construction -- require level zero,
/// and balance is checked across every edge.
pub fn certify_region_final_cell_requirements_from_raster(
    raster: &RasterLevelField,
    mesh: &MeshState,
    levels: &TargetLevelField,
    cellless: &std::collections::BTreeSet<usize>,
    whole_cells: usize,
    max_adjacent_level_delta: usize,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    certify_region_final_cell_requirements_from_raster_selected(
        raster,
        mesh,
        levels,
        |site| cellless.contains(&site),
        whole_cells,
        max_adjacent_level_delta,
        None,
    )
}

pub(crate) fn certify_region_final_cell_requirements_from_raster_selected(
    raster: &RasterLevelField,
    mesh: &MeshState,
    levels: &TargetLevelField,
    site_is_cellless: impl Fn(usize) -> bool + Sync,
    whole_cells: usize,
    max_adjacent_level_delta: usize,
    precomputed_fingerprint: Option<u64>,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    levels
        .validate_for(mesh)
        .map_err(FinalCellRequirementError::InvalidInput)?;
    let (required_levels, source_for_target) =
        region_required_levels_with_sources_selected(raster, mesh, site_is_cellless, whole_cells)
            .map_err(FinalCellRequirementError::InvalidInput)?;
    let report = final_report_from_required_levels(
        mesh,
        levels,
        required_levels,
        source_for_target,
        None,
        max_adjacent_level_delta,
        precomputed_fingerprint,
    );
    if report.physical_residuals == 0 && report.balance_residuals == 0 {
        Ok(report)
    } else {
        Err(FinalCellRequirementError::Residuals(report))
    }
}

fn region_required_levels_with_sources_selected(
    raster: &RasterLevelField,
    mesh: &MeshState,
    site_is_cellless: impl Fn(usize) -> bool + Sync,
    whole_cells: usize,
) -> Result<(Vec<usize>, Vec<Option<usize>>), String> {
    let (rings, ids) = crate::remap::voronoi_rings_selected(mesh, |site| !site_is_cellless(site))?;
    let cells = mesh.vertex_count();
    let (sources, source_ids) = raster.spherical_cells_near(&rings)?;
    let remap = ConservativeRemap::spherical_overlap_partial(
        &sources,
        Some(&source_ids),
        &rings,
        ids,
        whole_cells,
    )?;
    let certificate = remap.certify_spherical_overlap(raster.levels().len(), cells);
    if !certificate.is_certified() {
        return Err(format!(
            "raster-to-Voronoi overlap remap failed certification: negative={}, bad_rows={}, bad_lineage={}, constant_error={}, area_error={}, tolerance={}",
            certificate.negative_weights(),
            certificate.bad_row_sums(),
            certificate.bad_lineage_rows(),
            certificate.constant_closure_error(),
            certificate.global_area_closure_error(),
            certificate.closure_tolerance(),
        ));
    }
    maximum_overlapping_levels(&remap, raster.levels(), cells)
}

pub fn certify_final_cell_requirements_from_raster_global_bound(
    source_levels: &RasterLevelField,
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    max_adjacent_level_delta: usize,
) -> Result<FinalCellRequirementCertificate, FinalCellRequirementError> {
    target_levels
        .validate_for(target_mesh)
        .map_err(FinalCellRequirementError::InvalidInput)?;
    let (source, required) = source_levels
        .levels()
        .iter()
        .copied()
        .enumerate()
        .max_by_key(|&(source, level)| (level, std::cmp::Reverse(source)))
        .ok_or_else(|| {
            FinalCellRequirementError::InvalidInput("empty raster level field".into())
        })?;
    let target_cells = target_levels.levels().len();
    let report = final_report_from_required_levels(
        target_mesh,
        target_levels,
        vec![required; target_cells],
        vec![Some(source); target_cells],
        None,
        max_adjacent_level_delta,
        None,
    );
    if report.physical_residuals == 0 && report.balance_residuals == 0 {
        Ok(report)
    } else {
        Err(FinalCellRequirementError::Residuals(report))
    }
}

fn final_cell_requirement_report(
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    max_adjacent_level_delta: usize,
    remap: &ConservativeRemap,
) -> Result<FinalCellRequirementReport, String> {
    source_levels.validate_for(source_mesh)?;
    target_levels.validate_for(target_mesh)?;
    remap.validate_mesh_binding(source_mesh, target_mesh)?;
    let source_sites = source_levels.active_sites();
    let target_sites = target_levels.active_sites();
    let remap_cert = remap.certify_spherical_overlap(source_sites.len(), target_sites.len());
    if !remap_cert.is_certified() {
        return Err(format!(
            "Voronoi overlap remap failed certification: negative={}, bad_rows={}, bad_lineage={}, constant_error={}, area_error={}, tolerance={}",
            remap_cert.negative_weights(),
            remap_cert.bad_row_sums(),
            remap_cert.bad_lineage_rows(),
            remap_cert.constant_closure_error(),
            remap_cert.global_area_closure_error(),
            remap_cert.closure_tolerance(),
        ));
    }

    let (required_levels, source_for_target) =
        maximum_overlapping_levels(remap, source_levels.levels(), target_sites.len())?;
    Ok(final_report_from_required_levels(
        target_mesh,
        target_levels,
        required_levels,
        source_for_target,
        Some(source_sites),
        max_adjacent_level_delta,
        None,
    ))
}

fn maximum_overlapping_levels(
    remap: &ConservativeRemap,
    source_levels: &[usize],
    target_cells: usize,
) -> Result<(Vec<usize>, Vec<Option<usize>>), String> {
    let row_maxima = remap
        .rows()
        .par_iter()
        .map(|row| {
            if row.target >= target_cells {
                return Err("remap target row is outside target level field");
            }
            let (required, source_for_row) = row_required_level(row, source_levels)?;
            Ok((row.target, required, source_for_row))
        })
        .collect::<Vec<_>>();

    let mut required_levels = vec![0; target_cells];
    let mut source_for_target = vec![None; target_cells];
    for row in row_maxima {
        let (target, required, source) = row.map_err(str::to_owned)?;
        if required > required_levels[target] {
            required_levels[target] = required;
            source_for_target[target] = source;
        }
    }
    Ok((required_levels, source_for_target))
}

/// The level a remap row's target cell requires: the highest of the
/// sources it overlaps, and the first source with it.
pub(crate) fn row_required_level(
    row: &crate::remap::RemapRow,
    source_levels: &[usize],
) -> Result<(usize, Option<usize>), &'static str> {
    let mut required = 0;
    let mut source_for_row = None;
    for &(source, weight) in &row.sources {
        if weight <= 0.0 {
            continue;
        }
        let level = *source_levels
            .get(source)
            .ok_or("remap source row is outside source level field")?;
        if level > required {
            required = level;
            source_for_row = Some(source);
        }
    }
    Ok((required, source_for_row))
}

fn final_report_from_required_levels(
    target_mesh: &MeshState,
    target_levels: &TargetLevelField,
    required_levels: Vec<usize>,
    source_for_target: Vec<Option<usize>>,
    source_sites: Option<&[usize]>,
    max_adjacent_level_delta: usize,
    precomputed_fingerprint: Option<u64>,
) -> FinalCellRequirementReport {
    const CHUNK: usize = 65_536;
    let target_sites = target_levels.active_sites();
    let delivered_levels = target_levels.levels();
    let physical_chunks: Vec<Vec<RequirementWitness>> = required_levels
        .par_chunks(CHUNK)
        .zip(delivered_levels.par_chunks(CHUNK))
        .enumerate()
        .map(|(chunk_idx, (req_chunk, del_chunk))| {
            let base = chunk_idx * CHUNK;
            let mut local = Vec::new();
            for (offset, (&required, &delivered)) in
                req_chunk.iter().zip(del_chunk.iter()).enumerate()
            {
                if delivered < required {
                    let target = base + offset;
                    let source = source_for_target[target];
                    local.push(RequirementWitness {
                        kind: "physical",
                        target_cell: target,
                        target_site: target_sites[target],
                        source_cell: source,
                        source_site: source.and_then(|src| source_sites?.get(src).copied()),
                        neighbour_cell: None,
                        neighbour_site: None,
                        required_level: required,
                        delivered_level: delivered,
                    });
                }
            }
            local
        })
        .collect();
    let mut witnesses: Vec<RequirementWitness> = physical_chunks.into_iter().flatten().collect();
    let physical_residuals = witnesses.len();

    let n_verts = target_mesh.vertices().len();
    let dense_sites = target_mesh.vertex_count() + earthmesh_mesh::MESH_STATE_FIRST_ID == n_verts
        && target_sites.len() == target_mesh.vertex_count()
        && target_sites
            .par_chunks(CHUNK)
            .enumerate()
            .all(|(chunk_idx, chunk)| {
                let base = chunk_idx * CHUNK + earthmesh_mesh::MESH_STATE_FIRST_ID;
                chunk
                    .iter()
                    .enumerate()
                    .all(|(offset, &site)| site == base + offset)
            });

    let site_to_target = if dense_sites {
        Vec::new()
    } else {
        let mut map = vec![usize::MAX; n_verts];
        for (cell, &site) in target_sites.iter().enumerate() {
            map[site] = cell;
        }
        map
    };

    let cell_of_site = |site: usize| -> Option<usize> {
        if dense_sites {
            (site >= earthmesh_mesh::MESH_STATE_FIRST_ID && site < n_verts)
                .then(|| site - earthmesh_mesh::MESH_STATE_FIRST_ID)
        } else {
            site_to_target
                .get(site)
                .copied()
                .filter(|&cell| cell != usize::MAX)
        }
    };

    let balance_chunks: Vec<Vec<RequirementWitness>> = target_mesh
        .triangles()
        .par_chunks(CHUNK)
        .enumerate()
        .map(|(chunk_idx, chunk)| {
            let base = chunk_idx * CHUNK;
            let mut local = Vec::new();
            for (offset, &[a, b, c]) in chunk.iter().enumerate() {
                let face = base + offset;
                if face < earthmesh_mesh::MESH_STATE_FIRST_ID || !target_mesh.is_triangle_live(face)
                {
                    continue;
                }
                let neighbours = target_mesh.neighbours()[face];
                for (corner, u, v) in [(2, a, b), (0, b, c), (1, c, a)] {
                    let neighbour = neighbours[corner];
                    if neighbour != 0 && face >= neighbour {
                        continue;
                    }
                    let (left_site, right_site) = if u < v { (u, v) } else { (v, u) };
                    let (Some(left), Some(right)) =
                        (cell_of_site(left_site), cell_of_site(right_site))
                    else {
                        continue;
                    };
                    let dl = delivered_levels[left];
                    let dr = delivered_levels[right];
                    if dl.abs_diff(dr) > max_adjacent_level_delta {
                        local.push(RequirementWitness {
                            kind: "balance",
                            target_cell: left,
                            target_site: left_site,
                            source_cell: None,
                            source_site: None,
                            neighbour_cell: Some(right),
                            neighbour_site: Some(right_site),
                            required_level: dl.min(dr) + max_adjacent_level_delta,
                            delivered_level: dl.max(dr),
                        });
                    }
                }
            }
            local
        })
        .collect();
    let mut balance_residuals = 0usize;
    for chunk in balance_chunks {
        balance_residuals += chunk.len();
        witnesses.extend(chunk);
    }

    FinalCellRequirementReport {
        target_fingerprint: precomputed_fingerprint
            .unwrap_or_else(|| mesh_fingerprint(target_mesh)),
        target_cells: target_sites.len(),
        physical_residuals,
        balance_residuals,
        required_levels,
        witnesses,
    }
}

pub fn target_site_edges(mesh: &MeshState) -> Vec<(usize, usize)> {
    let mut edges = Vec::with_capacity(mesh.triangle_count().saturating_mul(3).div_ceil(2));
    for face in mesh.active_triangle_slots() {
        let [a, b, c] = mesh.triangles()[face];
        for (corner, u, v) in [(2, a, b), (0, b, c), (1, c, a)] {
            let neighbour = mesh.neighbours()[face][corner];
            if neighbour == 0 || face < neighbour {
                edges.push(if u < v { (u, v) } else { (v, u) });
            }
        }
    }
    edges
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RequirementSource {
    pub vertex: usize,
    pub level: usize,
}

pub fn merge_sources(vertex_count: usize, sources: &[RequirementSource]) -> Vec<usize> {
    let mut levels = vec![0; vertex_count];
    for source in sources {
        if source.vertex < vertex_count {
            levels[source.vertex] = levels[source.vertex].max(source.level);
        }
    }
    levels
}

pub fn graded_envelope(
    adjacency: &[Vec<usize>],
    required: &[usize],
    ring_width: usize,
) -> Vec<usize> {
    let width = ring_width.max(1);
    let mut score = required
        .iter()
        .map(|level| level.saturating_mul(width))
        .collect::<Vec<_>>();
    let mut queue = score
        .iter()
        .copied()
        .enumerate()
        .filter(|&(_, value)| value > 0)
        .map(|(vertex, value)| (value, vertex))
        .collect::<BinaryHeap<_>>();
    while let Some((value, vertex)) = queue.pop() {
        if score[vertex] != value || value <= 1 {
            continue;
        }
        let propagated = value - 1;
        for &neighbour in adjacency.get(vertex).into_iter().flatten() {
            if neighbour < score.len() && propagated > score[neighbour] {
                score[neighbour] = propagated;
                queue.push((propagated, neighbour));
            }
        }
    }
    score
        .into_iter()
        .map(|value| value.div_ceil(width))
        .collect()
}

pub fn one_ring_adjacency(triangles: &[[usize; 3]], vertex_count: usize) -> Vec<Vec<usize>> {
    let mut adjacency = vec![Vec::new(); vertex_count];
    for &[a, b, c] in triangles.iter().skip(2) {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if u < vertex_count && v < vertex_count {
                if !adjacency[u].contains(&v) {
                    adjacency[u].push(v);
                }
                if !adjacency[v].contains(&u) {
                    adjacency[v].push(u);
                }
            }
        }
    }
    for row in &mut adjacency {
        row.sort_unstable();
    }
    adjacency
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mother_grid::{analytic_counts, MotherGrid};
    use std::collections::BTreeSet;

    #[test]
    fn target_site_edges_are_unique_and_complete() {
        let grid = MotherGrid::generate(2).unwrap();
        let edges = target_site_edges(&grid.mesh);
        assert_eq!(edges.len(), analytic_counts(2).unwrap().1);
        assert_eq!(
            edges.iter().copied().collect::<BTreeSet<_>>().len(),
            edges.len()
        );
        assert!(edges.iter().all(|&(left, right)| {
            left < right && grid.mesh.is_vertex_live(left) && grid.mesh.is_vertex_live(right)
        }));
    }

    #[test]
    fn merge_is_max_and_order_invariant() {
        let a = vec![
            RequirementSource {
                vertex: 1,
                level: 2,
            },
            RequirementSource {
                vertex: 1,
                level: 5,
            },
            RequirementSource {
                vertex: 3,
                level: 4,
            },
        ];
        let mut b = a.clone();
        b.reverse();
        assert_eq!(merge_sources(5, &a), vec![0, 5, 0, 4, 0]);
        assert_eq!(merge_sources(5, &a), merge_sources(5, &b));
    }

    #[test]
    fn maximum_overlapping_levels_keeps_serial_ties_and_errors() {
        let remap = ConservativeRemap::from_rows_for_test(vec![
            crate::remap::RemapRow {
                target: 1,
                sources: vec![(0, 0.0), (2, 1.0), (1, 1.0)],
            },
            crate::remap::RemapRow {
                target: 1,
                sources: vec![(3, 1.0)],
            },
            crate::remap::RemapRow {
                target: 0,
                sources: vec![(1, -1.0), (0, 1.0)],
            },
        ]);
        let (levels, sources) = maximum_overlapping_levels(&remap, &[2, 7, 7, 5], 2).unwrap();
        assert_eq!(levels, vec![2, 7]);
        assert_eq!(sources, vec![Some(0), Some(2)]);

        let bad = ConservativeRemap::from_rows_for_test(vec![
            crate::remap::RemapRow {
                target: 1,
                sources: vec![(99, 1.0)],
            },
            crate::remap::RemapRow {
                target: 99,
                sources: vec![],
            },
        ]);
        assert_eq!(
            maximum_overlapping_levels(&bad, &[0], 2).unwrap_err(),
            "remap source row is outside source level field"
        );
    }

    #[test]
    fn graded_envelope_bridges_close_sources() {
        let adjacency = vec![vec![1], vec![0, 2], vec![1, 3], vec![2, 4], vec![3]];
        let required = merge_sources(
            5,
            &[
                RequirementSource {
                    vertex: 0,
                    level: 4,
                },
                RequirementSource {
                    vertex: 4,
                    level: 4,
                },
            ],
        );
        assert_eq!(
            graded_envelope(&adjacency, &required, 1),
            vec![4, 3, 2, 3, 4]
        );
        assert_eq!(
            graded_envelope(&adjacency, &required, 2),
            vec![4, 4, 3, 4, 4]
        );
    }

    /// Projected from the raster cells near a region, the region's levels
    /// are those projected from every raster cell, float for float -- at the
    /// poles and across the dateline too -- and far fewer cells are used.
    #[test]
    fn a_region_projects_from_the_nearby_raster_cells_alone() {
        use crate::mother_grid::lattice::{faces_around, locate};
        let n = 8;
        let (nlon, nlat) = (72, 36);
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let levels = (0..nlon * nlat)
            .map(|_| {
                if next() % 5 == 0 {
                    1 + (next() % 3) as usize
                } else {
                    0
                }
            })
            .collect::<Vec<_>>();
        let raster = RasterLevelField::new(nlon, nlat, levels).unwrap();
        let unit = |lon: f64, lat: f64| {
            let (lon, lat) = (lon.to_radians(), lat.to_radians());
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
        };
        for (lon, lat) in [
            (0.0, 90.0),
            (10.0, -88.0),
            (180.0, 0.0),
            (-179.0, 40.0),
            (101.0, 25.0),
        ] {
            let mut built = BTreeSet::from([locate(n, unit(lon, lat)).unwrap()]);
            for _ in 0..2 {
                for face in built.clone() {
                    built.extend(faces_around(face).unwrap());
                }
            }
            let region = MotherGrid::generate_faces(n, built).unwrap();
            let outer = region.region.as_ref().unwrap().outer_boundary().clone();
            let whole_cells = 10 * n * n + 2;
            let near = region_required_levels_with_sources_selected(
                &raster,
                &region.mesh,
                |site| outer.contains(&site),
                whole_cells,
            )
            .unwrap();
            let levels =
                TargetLevelField::from_active_voronoi_cells(&region.mesh, near.0.clone()).unwrap();
            let cert_btree = certify_region_final_cell_requirements_from_raster(
                &raster,
                &region.mesh,
                &levels,
                &outer,
                whole_cells,
                n,
            );
            let precomputed_fp = mesh_fingerprint(&region.mesh);
            let cert_selected = certify_region_final_cell_requirements_from_raster_selected(
                &raster,
                &region.mesh,
                &levels,
                |site| outer.contains(&site),
                whole_cells,
                n,
                Some(precomputed_fp),
            );
            assert_eq!(cert_selected, cert_btree, "region at ({lon}, {lat})");
            let (rings, ids) =
                crate::remap::voronoi_rings_selected(&region.mesh, |site| !outer.contains(&site))
                    .unwrap();
            let remap = ConservativeRemap::spherical_overlap_partial(
                &raster.spherical_cells(),
                None,
                &rings,
                ids,
                whole_cells,
            )
            .unwrap();
            let cells = region.mesh.active_vertex_slots().count();
            let every = maximum_overlapping_levels(&remap, raster.levels(), cells).unwrap();
            assert_eq!(near, every, "region at ({lon}, {lat})");
            assert!(
                near.0.iter().any(|&level| level > 0),
                "({lon}, {lat}) sees nothing"
            );
            let (used, _) = raster.spherical_cells_near(&rings).unwrap();
            assert!(
                used.len() < nlon * nlat / 4,
                "({lon}, {lat}) used {}",
                used.len()
            );
        }
    }

    #[test]
    fn spherical_cells_near_pads_for_wide_longitude_cells_bulge() {
        // Wide cells (dlon = 60 deg, dlat = 2 deg): a ring near lat=30 spans wide lon
        // so its great-circle edges bulge northward beyond dlat.
        let raster = RasterLevelField::new(6, 90, vec![0; 6 * 90]).unwrap();
        let ring = vec![(0.0, 29.0), (50.0, 29.0), (50.0, 31.0), (0.0, 31.0)];
        let (_, ids) = raster.spherical_cells_near(&[ring]).unwrap();
        let min_row = ids.iter().map(|id| id / 6).min().unwrap();
        let max_row = ids.iter().map(|id| id / 6).max().unwrap();
        // Lat=29..31 sits near rows 59..60; wide dlon=60 deg guarantees padding > dlat.
        assert!(
            max_row - min_row > 10,
            "expected wide lat padding, got {min_row}..={max_row}"
        );
    }

    #[test]
    fn maximum_overlapping_levels_exact_matches_full_spherical_overlap_bitwise() {
        let grid = MotherGrid::generate(4).unwrap();
        let (nlon, nlat) = (32, 16);
        let mut levels = vec![0usize; nlon * nlat];
        // Polar rows, antimeridian wrap, and multi-level hotspots.
        levels[0] = 2; // south pole
        levels[15 * nlon + 16] = 3; // north pole
        levels[8 * nlon] = 4; // antimeridian west edge
        levels[8 * nlon + 31] = 2; // antimeridian east edge
        levels[4 * nlon + 10] = 1;
        levels[10 * nlon + 20] = 3;
        levels[10 * nlon + 21] = 5;
        let raster = RasterLevelField::new(nlon, nlat, levels).unwrap();
        let rings = voronoi_rings(&grid.mesh).unwrap();
        let remap =
            ConservativeRemap::spherical_overlap(&raster.spherical_cells(), &rings).unwrap();
        let expected = maximum_overlapping_levels(&remap, raster.levels(), rings.len()).unwrap();
        let actual = raster.maximum_overlapping_levels_exact(&rings).unwrap();
        assert_eq!(actual, expected);
    }
}
