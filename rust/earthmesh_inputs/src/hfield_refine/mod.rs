//! `&hfield` namelist group: compose the Method-C specified-refine regions into a
//! continuous cell-width field (`earthmesh_hfield`) and drive Method-C from
//! quantized target levels instead of per-region geometry.
//!
//! Namelist keys (all inside a `&hfield ... /` group, `NL%` prefix like every
//! other group):
//!   hfield_on         .true./.false.  master switch (`&hfield` is opt-in; explicit false disables)
//!   hfield_g          gradation limit |∇h| <= g          (default 0.2)
//!   hfield_max_level  quantization depth, 1..=5; 0 = use the run's max level
//!   hfield_base_m     background cell size in meters; 0/absent = 2πR/(5·NXP)
//!   hfield_nlon/nlat  field raster size                  (default 720 x 360)
//!   hfield_origin_lon/lat  WGS84 origin for geographic rasters on Cartesian-XY meshes

use std::{
    collections::{hash_map::DefaultHasher, HashMap},
    hash::{Hash, Hasher},
    io::{self, Write},
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicU64, Ordering},
        Mutex, OnceLock,
    },
};

use earthmesh_core::{EarthmeshConfig, RefineConfig};
use earthmesh_hfield::HField;
use earthmesh_mesh::{CartesianPoint, LonLatDegrees, RefinementRegion};
use serde::{Deserialize, Serialize};

use crate::area_judge_threshold_inputs::{
    enabled_mean_threshold_field_specs, enabled_std_threshold_field_specs, numeric_missing_values,
    threshold_latitude_order, threshold_longitude_coordinates, LatitudeOrder, NetcdfPacking,
};
use crate::namelist_reader::{namelist_assignments, namelist_has_section};
use crate::refinement_demand::threshold_support::{
    evaluate_threshold_support, threshold_level_cap,
};
use crate::GridRegion;

#[derive(Clone, Debug, PartialEq)]
pub struct HfieldRefineOptions {
    pub g: f64,
    /// `None` = follow the run's computed max refinement level.
    pub max_level: Option<usize>,
    /// `None` = derive from NXP (`2πR / (5·NXP)`).
    pub base_m: Option<f64>,
    /// WGS84 tangent-plane origin for sampling geographic threshold rasters
    /// from native Cartesian `(x, y)` meters.
    pub geographic_origin: Option<(f64, f64)>,
    pub nlon: usize,
    pub nlat: usize,
    /// `true` when the namelist explicitly specified `hfield_nlon` or `hfield_nlat`.
    pub explicit_raster_shape: bool,
    /// Optional per-cell target field produced by the hydro refinement planner.
    /// Both files are required together; paths are normally absolute because
    /// the Project adapter materializes this group after the first hydro pass.
    pub target_cells_geojson: Option<String>,
    pub target_levels_json: Option<String>,
}

impl Default for HfieldRefineOptions {
    fn default() -> Self {
        Self {
            g: 0.2,
            max_level: None,
            base_m: None,
            geographic_origin: None,
            nlon: 720,
            nlat: 360,
            explicit_raster_shape: false,
            target_cells_geojson: None,
            target_levels_json: None,
        }
    }
}

/// Default HField raster dimensions for CVSM runs when the user did not
/// explicitly specify `hfield_nlon` / `hfield_nlat`.
pub fn default_cvsm_hfield_shape(base_m: f64, field_max_level: usize) -> (usize, usize) {
    if field_max_level >= 5 {
        let finest_m = base_m / 2_f64.powi(field_max_level.min(20) as i32);
        if finest_m < 18_000.0 {
            return (2880, 1440);
        } else if finest_m < 35_000.0 {
            return (1440, 720);
        }
    }
    (720, 360)
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

/// A global lon-lat lattice of `nlon` x `nlat` equal-angle cells, the first
/// starting at -180 and -90. An [`HField`] is one with a value per cell; the
/// threshold support grid is one with nothing stored, which it needs at fine
/// support scales, where the global lattice has billions of cells and only
/// the window over the domain is read.
pub trait Lattice {
    fn nlon(&self) -> usize;
    fn nlat(&self) -> usize;
    fn lon_center(&self, ilon: usize) -> f64 {
        -180.0 + (ilon as f64 + 0.5) * 360.0 / self.nlon() as f64
    }
    fn lat_center(&self, jlat: usize) -> f64 {
        -90.0 + (jlat as f64 + 0.5) * 180.0 / self.nlat() as f64
    }
}

impl Lattice for HField {
    fn nlon(&self) -> usize {
        HField::nlon(self)
    }
    fn nlat(&self) -> usize {
        HField::nlat(self)
    }
}

/// The dimensions of a lattice and nothing else.
#[derive(Clone, Copy, Debug)]
pub struct LatticeShape {
    pub nlon: usize,
    pub nlat: usize,
}

impl Lattice for LatticeShape {
    fn nlon(&self) -> usize {
        self.nlon
    }
    fn nlat(&self) -> usize {
        self.nlat
    }
}

/// A rectangle of a global lattice: longitude columns `i0..i0 + ni`, wrapping
/// past the last, and latitude rows `j0..j0 + nj`. Cells inside are numbered
/// column-major, `di * nj + dj`, so the whole lattice's window numbers every
/// cell `i * nlat + j`, the numbering the h-field readers always used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LatticeWindow {
    pub nlon: usize,
    pub nlat: usize,
    pub i0: usize,
    pub ni: usize,
    pub j0: usize,
    pub nj: usize,
}

impl LatticeWindow {
    pub fn full(nlon: usize, nlat: usize) -> Self {
        Self {
            nlon,
            nlat,
            i0: 0,
            ni: nlon,
            j0: 0,
            nj: nlat,
        }
    }

    pub fn len(&self) -> usize {
        self.ni * self.nj
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The window's number for global cell `(i, j)`, if the window holds it.
    pub fn local(&self, i: usize, j: usize) -> Option<usize> {
        let di = (i + self.nlon - self.i0 % self.nlon) % self.nlon;
        (di < self.ni && j >= self.j0 && j < self.j0 + self.nj)
            .then(|| di * self.nj + (j - self.j0))
    }

    /// The global cell of the window's number `k`.
    pub fn global(&self, k: usize) -> (usize, usize) {
        ((self.i0 + k / self.nj) % self.nlon, self.j0 + k % self.nj)
    }

    /// Global columns the window holds, in window order.
    pub fn columns(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.ni).map(|di| (self.i0 + di) % self.nlon)
    }

    pub fn rows(&self) -> std::ops::Range<usize> {
        self.j0..self.j0 + self.nj
    }
}

/// Which cells of a lattice a reader visits, over the window that holds them.
#[derive(Clone, Debug)]
pub struct HfieldDomainMask {
    pub nlon: usize,
    pub nlat: usize,
    /// One flag per window cell, in the window's numbering.
    pub active: Vec<bool>,
    pub window: LatticeWindow,
}

fn level_byte(level: usize) -> u8 {
    u8::try_from(level).unwrap_or(u8::MAX)
}

// Reporting only: these counters never feed the composed field or its limiter.
struct ThresholdAudit {
    /// One byte per raster cell: levels stop at 5, and a regional raster has
    /// 134 million cells.
    raw_levels: Vec<u8>,
    criteria: Vec<serde_json::Value>,
}

impl ThresholdAudit {
    fn new(len: usize) -> Self {
        Self {
            raw_levels: vec![0; len],
            criteria: Vec::new(),
        }
    }

    #[cfg(test)]
    fn record(
        &mut self,
        field: &HField,
        domain: Option<&HfieldDomainMask>,
        criterion: &str,
        level: usize,
        block: usize,
        parent_meters: f64,
        policy: &str,
        active: &[bool],
        samples: Option<&[usize]>,
    ) {
        let mut hit_bins = 0usize;
        let mut eligible_bins = 0usize;
        let mut valid_samples = 0usize;
        let mut empty_bins = 0usize;
        for i in 0..field.nlon() {
            for j in 0..field.nlat() {
                if domain.is_some_and(|domain| !domain.is_active(i, j)) {
                    continue;
                }
                let index = i * field.nlat() + j;
                eligible_bins += 1;
                if let Some(samples) = samples {
                    valid_samples += samples[index];
                    empty_bins += usize::from(samples[index] == 0);
                }
                if active[index] {
                    hit_bins += 1;
                    self.raw_levels[index] = self.raw_levels[index].max(level_byte(level));
                }
            }
        }
        // Nominal block geometry, not mesh cells or nearest-mean source footprints.
        // Terminal blocks are clipped rather than wrapping across the seam.
        let span = |bins: usize, degrees: f64| {
            let largest = block.min(bins);
            let tail = bins % block;
            [
                if tail == 0 { largest } else { tail } as f64 * degrees,
                largest as f64 * degrees,
            ]
        };
        let latitude_bin_meters =
            field.dlat_degrees() * std::f64::consts::PI * earthmesh_core::EARTH_RADIUS_METERS
                / 180.0;
        let previous_block = (policy == "per_level_parent_blocks" && level > 1)
            .then(|| hfield_cells_for_meters(field, parent_meters * 2.0));
        self.criteria.push(serde_json::json!({
            "criterion": criterion, "target_level": level, "policy": policy,
            "block_bins": block, "eligible_bins": eligible_bins, "raw_hit_bins": hit_bins,
            "valid_source_samples": samples.map(|_| valid_samples),
            "empty_source_bins_before_nearest_fallback": samples.map(|_| empty_bins),
            "support": {
                "kind": "nominal_grid_aligned_hfield_bins_not_mesh_cells",
                "target_parent_scale_m": parent_meters,
                "latitude_bin_m": latitude_bin_meters,
                "latitude_span_degrees": span(field.nlat(), field.dlat_degrees()),
                "longitude_span_degrees": span(field.nlon(), 360.0 / field.nlon() as f64),
                "requested_parent_below_latitude_bin": parent_meters < latitude_bin_meters * (1.0 - 1e-12),
                "same_block_as_previous_level": previous_block.map(|previous| previous == block),
                "longitude_blocks_wrap": false,
            },
        }));
    }

    fn record_support(
        &mut self,
        field: &HField,
        level: usize,
        criterion: &str,
        active: &[bool],
        raw_support: serde_json::Value,
    ) {
        let mut hit_bins = 0usize;
        for i in 0..field.nlon() {
            for j in 0..field.nlat() {
                let index = i * field.nlat() + j;
                if active[index] {
                    hit_bins += 1;
                    self.raw_levels[index] = self.raw_levels[index].max(level_byte(level));
                }
            }
        }
        self.criteria.push(serde_json::json!({
            "criterion": criterion,
            "target_level": level,
            "policy": "per_level_source_support",
            "projected_hit_bins": hit_bins,
            "raw_support": raw_support,
        }));
    }
}

fn record_hfield_phase(phase: &str, started: &mut std::time::Instant) {
    let elapsed = started.elapsed().as_secs_f64() * 1000.0;
    if std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1") {
        eprintln!("earthmesh_cli: hfield_timing phase={phase} elapsed_ms={elapsed:.3}");
    }
    *started = std::time::Instant::now();
}

impl HfieldDomainMask {
    pub fn new(nlon: usize, nlat: usize, domain: &GridRegion) -> Self {
        let domain = domain.prepared();
        let mut active = vec![false; nlon * nlat];
        for i in 0..nlon {
            let lon = -180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64;
            for j in 0..nlat {
                let lat = -90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64;
                active[i * nlat + j] = domain.contains(lon, lat);
            }
        }
        Self::dense(nlon, nlat, active)
    }

    /// A mask over the whole lattice, `active[i * nlat + j]`.
    pub fn dense(nlon: usize, nlat: usize, active: Vec<bool>) -> Self {
        Self {
            nlon,
            nlat,
            active,
            window: LatticeWindow::full(nlon, nlat),
        }
    }

    /// The window cell of `(i, j)`, if it is active.
    pub fn active_slot(&self, i: usize, j: usize) -> Option<usize> {
        self.window.local(i, j).filter(|&k| self.active[k])
    }

    pub fn contains(&self, lon: f64, lat: f64) -> bool {
        let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * self.nlon as f64)
            .floor()
            .clamp(0.0, (self.nlon - 1) as f64) as usize;
        let j = (((lat + 90.0) / 180.0) * self.nlat as f64)
            .floor()
            .clamp(0.0, (self.nlat - 1) as f64) as usize;
        self.is_active(i, j)
    }

    fn is_active(&self, i: usize, j: usize) -> bool {
        self.active_slot(i, j).is_some()
    }
}

fn parse_hfield_f64(field: &str, value: &str) -> io::Result<f64> {
    let cleaned = value
        .trim()
        .trim_matches('\'')
        .trim_matches('"')
        .replace(['d', 'D'], "e");
    cleaned
        .parse::<f64>()
        .map_err(|_| invalid(format!("&hfield {field} value '{value}' is not a number")))
}

fn parse_hfield_usize(field: &str, value: &str) -> io::Result<usize> {
    let cleaned = value.trim().trim_matches('\'').trim_matches('"');
    cleaned.parse::<usize>().map_err(|_| {
        invalid(format!(
            "&hfield {field} value '{value}' is not a non-negative integer"
        ))
    })
}

fn parse_hfield_bool(field: &str, value: &str) -> io::Result<bool> {
    let cleaned = value
        .trim()
        .trim_matches('\'')
        .trim_matches('"')
        .trim_matches('.')
        .to_ascii_lowercase();
    match cleaned.as_str() {
        "true" | "t" => Ok(true),
        "false" | "f" => Ok(false),
        _ => Err(invalid(format!(
            "&hfield {field} value '{value}' is not a Canonical logical"
        ))),
    }
}

/// Read the `&hfield` group. Absent group or `hfield_on = .false.` yields
/// `Ok(None)` (feature off).
pub fn read_hfield_refine_options(contents: &str) -> io::Result<Option<HfieldRefineOptions>> {
    if !namelist_has_section(contents, "hfield") {
        return Ok(None);
    }
    let mut enabled = true;
    let mut g = 0.2_f64;
    let mut max_level = 0usize;
    let mut base_m = 0.0_f64;
    let mut origin_lon = None;
    let mut origin_lat = None;
    let mut nlon = 720usize;
    let mut nlat = 360usize;
    let mut explicit_raster_shape = false;
    let mut target_cells_geojson = None;
    let mut target_levels_json = None;
    for assignment in namelist_assignments(contents, "hfield")? {
        match assignment.field.as_str() {
            "hfield_on" => enabled = parse_hfield_bool(&assignment.field, &assignment.value)?,
            "hfield_g" => g = parse_hfield_f64(&assignment.field, &assignment.value)?,
            "hfield_max_level" => {
                max_level = parse_hfield_usize(&assignment.field, &assignment.value)?
            }
            "hfield_base_m" => base_m = parse_hfield_f64(&assignment.field, &assignment.value)?,
            "hfield_origin_lon" => {
                origin_lon = Some(parse_hfield_f64(&assignment.field, &assignment.value)?)
            }
            "hfield_origin_lat" => {
                origin_lat = Some(parse_hfield_f64(&assignment.field, &assignment.value)?)
            }
            "hfield_nlon" => {
                nlon = parse_hfield_usize(&assignment.field, &assignment.value)?;
                explicit_raster_shape = true;
            }
            "hfield_nlat" => {
                nlat = parse_hfield_usize(&assignment.field, &assignment.value)?;
                explicit_raster_shape = true;
            }
            "hfield_target_cells_geojson" => {
                target_cells_geojson = Some(
                    assignment
                        .value
                        .trim()
                        .trim_matches('\'')
                        .trim_matches('"')
                        .to_string(),
                )
            }
            "hfield_target_levels_json" => {
                target_levels_json = Some(
                    assignment
                        .value
                        .trim()
                        .trim_matches('\'')
                        .trim_matches('"')
                        .to_string(),
                )
            }
            _ => {
                return Err(invalid(format!(
                    "unknown &hfield field '{}'",
                    assignment.field
                )))
            }
        }
    }
    if !enabled {
        return Ok(None);
    }
    if !g.is_finite() || g <= 0.0 {
        return Err(invalid(format!(
            "hfield_g must be positive and finite, got {g}"
        )));
    }
    if max_level > 20 {
        return Err(invalid(format!(
            "hfield_max_level must be in 0..=20 (0 = auto), got {max_level}"
        )));
    }
    if !base_m.is_finite() || base_m < 0.0 {
        return Err(invalid(format!(
            "hfield_base_m must be non-negative and finite, got {base_m}"
        )));
    }
    if nlon < 4 || nlat < 2 {
        return Err(invalid(format!(
            "hfield raster {nlon}x{nlat} too small (need >= 4x2)"
        )));
    }
    let geographic_origin = match (origin_lon, origin_lat) {
        (None, None) => None,
        (Some(lon), Some(lat))
            if (-180.0..=180.0).contains(&lon) && (-90.0..=90.0).contains(&lat) =>
        {
            Some((lon, lat))
        }
        (Some(_), Some(_)) => {
            return Err(invalid(
                "hfield geographic origin must be valid WGS84 lon/lat".to_string(),
            ))
        }
        _ => {
            return Err(invalid(
                "hfield_origin_lon and hfield_origin_lat must be set together".to_string(),
            ))
        }
    };
    if target_cells_geojson.is_some() != target_levels_json.is_some() {
        return Err(invalid(
            "hfield_target_cells_geojson and hfield_target_levels_json must be set together"
                .to_string(),
        ));
    }
    if target_cells_geojson.as_deref().is_some_and(str::is_empty)
        || target_levels_json.as_deref().is_some_and(str::is_empty)
    {
        return Err(invalid(
            "hydro h-field target paths must not be empty".to_string(),
        ));
    }
    Ok(Some(HfieldRefineOptions {
        g,
        max_level: if max_level == 0 {
            None
        } else {
            Some(max_level)
        },
        base_m: if base_m > 0.0 { Some(base_m) } else { None },
        geographic_origin,
        nlon,
        nlat,
        explicit_raster_shape,
        target_cells_geojson,
        target_levels_json,
    }))
}

impl HfieldRefineOptions {
    pub fn hydro_target_paths(&self) -> Option<(&Path, &Path)> {
        self.target_cells_geojson
            .as_deref()
            .zip(self.target_levels_json.as_deref())
            .map(|(cells, levels)| (Path::new(cells), Path::new(levels)))
    }
}

/// Compose the specified-refine regions into a gradient-limited cell-width
/// field: each level-L region pins `h = base / 2^L` inside its footprint, the
/// pointwise minimum wins on overlap, and `limit_gradient(g)` builds the
/// slope-g transition skirts that make nested level sets legal by construction.
pub fn build_hfield_from_regions(
    regions: &[RefinementRegion],
    base_m: f64,
    g: f64,
    nlon: usize,
    nlat: usize,
) -> io::Result<HField> {
    build_hfield_from_regions_in_domain(regions, base_m, g, nlon, nlat, None)
}

fn build_hfield_from_regions_in_domain(
    regions: &[RefinementRegion],
    base_m: f64,
    g: f64,
    nlon: usize,
    nlat: usize,
    domain: Option<&HfieldDomainMask>,
) -> io::Result<HField> {
    let mut field = build_raw_region_hfield(regions, base_m, nlon, nlat, domain)?;
    field.limit_gradient(g)?;
    Ok(field)
}

/// Sample canonical region footprints before any gradient expansion.
/// This is a raster source, not an exact analytic-region coverage certificate.
pub fn build_raw_region_hfield(
    regions: &[RefinementRegion],
    base_m: f64,
    nlon: usize,
    nlat: usize,
    domain: Option<&HfieldDomainMask>,
) -> io::Result<HField> {
    if !base_m.is_finite() || base_m <= 0.0 {
        return Err(invalid(format!(
            "h-field base cell size must be positive, got {base_m}"
        )));
    }
    let mut field = HField::uniform(nlon, nlat, base_m)?;
    for region in regions {
        region.validate().map_err(|error| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid geographic HField region: {error}"),
            )
        })?;
        let level = region.level().min(20) as i32;
        if level < 1 {
            continue;
        }
        if let Some(warning) = region.canonical_geometry_warning() {
            eprintln!("warning: HField specified-refine region: {warning}");
        }
        let h_inside = base_m / 2f64.powi(level);
        field.min_with_fn(|lon, lat| {
            if domain.is_none_or(|domain| domain.contains(lon, lat))
                && region.contains_lonlat_canonical(LonLatDegrees::new(lon, lat))
            {
                h_inside
            } else {
                f64::INFINITY
            }
        });
    }
    Ok(field)
}

/// Analytic Cartesian-XY h-field sample. Each region contributes its interior
/// size plus a slope-`g` transition based on Euclidean distance from the
/// region boundary; the pointwise minimum is already the largest field below
/// those constraints, so no raster or projection is needed.
pub fn cartesian_hfield_level_at(
    regions: &[RefinementRegion],
    x_meters: f64,
    y_meters: f64,
    base_m: f64,
    g: f64,
    max_level: usize,
) -> u8 {
    let point = CartesianPoint::new(x_meters, y_meters, 0.0);
    let mut h = base_m;
    for region in regions {
        let level = region.level().min(max_level).min(20);
        if level == 0 {
            continue;
        }
        let inside_h = base_m / 2f64.powi(level as i32);
        let candidate = inside_h + g * region.cartesian_xy_outside_distance_meters(point);
        h = h.min(candidate);
    }
    if !h.is_finite() || h <= 0.0 || h >= base_m {
        return 0;
    }
    (((base_m / h).log2() - 1e-9).ceil() as usize).min(max_level) as u8
}

pub fn cartesian_xy_to_lonlat(
    x_meters: f64,
    y_meters: f64,
    origin_lon: f64,
    origin_lat: f64,
) -> (f64, f64) {
    let distance = x_meters.hypot(y_meters);
    if distance <= f64::EPSILON {
        return (earthmesh_hfield::wrap_lon_degrees(origin_lon), origin_lat);
    }
    let angular = distance / earthmesh_hfield::EARTH_RADIUS_METERS;
    let bearing = x_meters.atan2(y_meters);
    let lat1 = origin_lat.to_radians();
    let lon1 = origin_lon.to_radians();
    let lat2 = (lat1.sin() * angular.cos() + lat1.cos() * angular.sin() * bearing.cos())
        .clamp(-1.0, 1.0)
        .asin();
    let lon2 = lon1
        + (bearing.sin() * angular.sin() * lat1.cos())
            .atan2(angular.cos() - lat1.sin() * lat2.sin());
    (
        earthmesh_hfield::wrap_lon_degrees(lon2.to_degrees()),
        lat2.to_degrees(),
    )
}

#[cfg(test)]
fn apply_mean_threshold_hfield_contributions_with_landtype_mask(
    field: &mut HField,
    refine: &RefineConfig,
    mesh_type: &str,
    base_m: f64,
    target_level: usize,
    g: f64,
    landtype_mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
    stats_cache: &mut ThresholdStatsCache,
    mut audit: Option<&mut ThresholdAudit>,
) -> io::Result<usize> {
    let specs = enabled_mean_threshold_field_specs(refine, mesh_type);
    if specs.is_empty() {
        return Ok(0);
    }
    let h_inside = base_m / 2f64.powi(target_level.clamp(1, 5) as i32);
    let threshold_dir = Path::new(refine.threshold_dir.trim());
    let mut applied = 0usize;
    for spec in specs {
        let input = threshold_dir.join(format!("{}.nc", spec.file_stem));
        let key = (input.display().to_string(), spec.var_name.clone(), true);
        if !stats_cache.contains_key(&key) {
            let file = crate::open_netcdf(&input).map_err(crate::netcdf_to_io_error)?;
            let stats = read_threshold_stats_on_hfield_masked(
                &file,
                &spec.var_name,
                field,
                landtype_mask,
                domain,
            )?;
            stats_cache.insert(key.clone(), stats);
        }
        let stats = stats_cache.get(&key).expect("threshold stats cached");
        if let Some(audit) = audit.as_deref_mut() {
            let active: Vec<bool> = stats
                .mean
                .iter()
                .map(|&value| value > spec.threshold)
                .collect();
            audit.record(
                field,
                domain,
                &format!("{}_mean", spec.var_name),
                target_level.clamp(1, 5),
                1,
                base_m / 2f64.powi((target_level.clamp(1, 5) - 1) as i32),
                "one_shot_target_level",
                &active,
                Some(&stats.samples),
            );
        }
        min_with_threshold_matrix(field, &stats.mean, spec.threshold, h_inside, domain);
        applied += 1;
    }
    if applied > 0 {
        field.limit_gradient(g)?;
    }
    Ok(applied)
}

#[cfg(test)]
pub fn apply_std_threshold_hfield_contributions(
    field: &mut HField,
    refine: &RefineConfig,
    mesh_type: &str,
    base_m: f64,
    target_level: usize,
    g: f64,
) -> io::Result<usize> {
    let mut stats_cache = ThresholdStatsCache::new();
    apply_std_threshold_hfield_contributions_with_landtype_mask(
        field,
        refine,
        mesh_type,
        base_m,
        target_level,
        g,
        None,
        None,
        &mut stats_cache,
        None,
    )
}

#[cfg(test)]
fn apply_std_threshold_hfield_contributions_with_landtype_mask(
    field: &mut HField,
    refine: &RefineConfig,
    mesh_type: &str,
    base_m: f64,
    target_level: usize,
    g: f64,
    landtype_mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
    stats_cache: &mut ThresholdStatsCache,
    mut audit: Option<&mut ThresholdAudit>,
) -> io::Result<usize> {
    let specs = enabled_std_threshold_field_specs(refine, mesh_type);
    if specs.is_empty() {
        return Ok(0);
    }
    let h_inside = base_m / 2f64.powi(target_level.clamp(1, 5) as i32);
    let threshold_dir = Path::new(refine.threshold_dir.trim());
    let mut applied = 0usize;
    for spec in specs {
        let input = threshold_dir.join(format!("{}.nc", spec.file_stem));
        let key = (input.display().to_string(), spec.var_name.clone(), true);
        let key = if stats_cache.contains_key(&key) {
            key
        } else {
            (key.0, key.1, false)
        };
        if !stats_cache.contains_key(&key) {
            let file = crate::open_netcdf(&input).map_err(crate::netcdf_to_io_error)?;
            let stats = read_threshold_stats_on_hfield_for_criteria(
                &file,
                &spec.var_name,
                field,
                landtype_mask,
                domain,
                key.2,
            )?;
            stats_cache.insert(key.clone(), stats);
        }
        let stats = stats_cache.get(&key).expect("threshold stats cached");
        if let Some(audit) = audit.as_deref_mut() {
            let active: Vec<bool> = stats
                .stddev
                .iter()
                .map(|&value| value > spec.threshold)
                .collect();
            audit.record(
                field,
                domain,
                &format!("{}_std", spec.var_name),
                target_level.clamp(1, 5),
                1,
                base_m / 2f64.powi((target_level.clamp(1, 5) - 1) as i32),
                "one_shot_target_level",
                &active,
                Some(&stats.samples),
            );
        }
        min_with_threshold_matrix(field, &stats.stddev, spec.threshold, h_inside, domain);
        applied += 1;
    }
    if applied > 0 {
        field.limit_gradient(g)?;
    }
    Ok(applied)
}

pub fn has_mean_threshold_hfield_sources(refine: &RefineConfig, mesh_type: &str) -> bool {
    !enabled_mean_threshold_field_specs(refine, mesh_type).is_empty()
}

pub fn has_threshold_hfield_sources(refine: &RefineConfig, mesh_type: &str) -> bool {
    has_mean_threshold_hfield_sources(refine, mesh_type)
        || !enabled_std_threshold_field_specs(refine, mesh_type).is_empty()
        || has_landtype_basic_threshold_hfield_sources(refine, mesh_type)
}

fn has_land_thresholds(refine: &RefineConfig, mesh_type: &str) -> bool {
    supports_threshold_hfield(mesh_type)
        && (refine.refine_num_landtypes || refine.refine_area_mainland)
}

fn has_ocean_thresholds(refine: &RefineConfig, mesh_type: &str) -> bool {
    supports_threshold_hfield(mesh_type) && refine.refine_sea_ratio
}

fn supports_threshold_hfield(mesh_type: &str) -> bool {
    matches!(
        mesh_type,
        "landmesh" | "oceanmesh" | "atmos" | "atmosmesh" | "LOCmesh" | "earthmesh"
    )
}

fn has_landtype_basic_threshold_hfield_sources(refine: &RefineConfig, mesh_type: &str) -> bool {
    has_land_thresholds(refine, mesh_type) || has_ocean_thresholds(refine, mesh_type)
}

#[derive(Debug)]
pub struct LandtypeBinStats {
    slot_by_hfield: Vec<usize>,
    total: Vec<usize>,
    ocean: Vec<usize>,
    land: Vec<usize>,
    class_counts: Vec<Vec<(i32, usize)>>,
}

impl LandtypeBinStats {
    /// Bins for the domain's window cells, indexed by [`cell_index`].
    fn new(field: &impl Lattice, domain: Option<&HfieldDomainMask>) -> Self {
        let len = domain.map_or(field.nlon() * field.nlat(), |domain| domain.window.len());
        let mut slot_by_hfield = vec![usize::MAX; len];
        let mut slot_count = 0usize;
        for (out, slot) in slot_by_hfield.iter_mut().enumerate() {
            if domain.is_none_or(|domain| domain.active[out]) {
                *slot = slot_count;
                slot_count += 1;
            }
        }
        Self {
            slot_by_hfield,
            total: vec![0; slot_count],
            ocean: vec![0; slot_count],
            land: vec![0; slot_count],
            class_counts: vec![Vec::new(); slot_count],
        }
    }

    fn record(&mut self, out: usize, landtype: i32) -> io::Result<()> {
        if landtype < 0 {
            return Err(invalid(format!(
                "landtype value {landtype} must be non-negative"
            )));
        }
        let Some(slot) = self.slot(out) else {
            return Ok(());
        };
        self.total[slot] += 1;
        if landtype == 0 {
            self.ocean[slot] += 1;
        } else {
            self.land[slot] += 1;
            if let Some((_, count)) = self.class_counts[slot]
                .iter_mut()
                .find(|(class, _)| *class == landtype)
            {
                *count += 1;
            } else {
                self.class_counts[slot].push((landtype, 1));
            }
        }
        Ok(())
    }

    /// Add counts gathered elsewhere, as if each sample had been recorded here
    /// in order: a class already present keeps its place, a new one goes last.
    fn merge(
        &mut self,
        out: usize,
        total: usize,
        ocean: usize,
        land: usize,
        classes: &[(i32, usize)],
    ) {
        let Some(slot) = self.slot(out) else {
            return;
        };
        self.total[slot] += total;
        self.ocean[slot] += ocean;
        self.land[slot] += land;
        for &(class, count) in classes {
            match self.class_counts[slot]
                .iter_mut()
                .find(|(seen, _)| *seen == class)
            {
                Some((_, existing)) => *existing += count,
                None => self.class_counts[slot].push((class, count)),
            }
        }
    }

    fn exclude_class(&mut self, landtype: i32) {
        for counts in &mut self.class_counts {
            counts.retain(|(class, _)| *class != landtype);
        }
    }

    fn slot(&self, out: usize) -> Option<usize> {
        self.slot_by_hfield
            .get(out)
            .copied()
            .filter(|slot| *slot != usize::MAX)
    }

    pub fn total_at(&self, out: usize) -> usize {
        self.slot(out).map_or(0, |slot| self.total[slot])
    }

    pub fn ocean_at(&self, out: usize) -> usize {
        self.slot(out).map_or(0, |slot| self.ocean[slot])
    }

    pub fn land_at(&self, out: usize) -> usize {
        self.slot(out).map_or(0, |slot| self.land[slot])
    }

    #[cfg(test)]
    fn contains_class(&self, out: usize, landtype: i32) -> bool {
        self.slot(out).is_some_and(|slot| {
            self.class_counts[slot]
                .iter()
                .any(|(class, _)| *class == landtype)
        })
    }

    pub fn class_counts_at(&self, out: usize) -> &[(i32, usize)] {
        self.slot(out)
            .map_or(&[], |slot| self.class_counts[slot].as_slice())
    }

    /// Merge one cell's class counts into `into`, so a block of cells can be
    /// summarised without allocating per block.
    #[cfg(test)]
    fn merge_class_counts_into(&self, out: usize, into: &mut Vec<(i32, usize)>) {
        let Some(slot) = self.slot(out) else {
            return;
        };
        for (class, count) in &self.class_counts[slot] {
            match into.iter_mut().find(|(seen, _)| seen == class) {
                Some((_, total)) => *total += *count,
                None => into.push((*class, *count)),
            }
        }
    }

    #[cfg(test)]
    fn total_samples(&self) -> usize {
        self.total.iter().sum()
    }
}

#[cfg(test)]
fn landtype_hfield_bin(lon: f64, src_j: usize, src_nlat: usize, field: &HField) -> usize {
    let (i, j) = landtype_hfield_indices(lon, src_j, src_nlat, field);
    i * field.nlat() + j
}

/// Where a reader stores lattice cell `(i, j)`: its number in the domain's
/// window, or `i * nlat + j` without a domain. Only for cells the domain holds.
fn cell_index(domain: Option<&HfieldDomainMask>, nlat: usize, i: usize, j: usize) -> usize {
    domain.map_or(i * nlat + j, |domain| {
        domain
            .window
            .local(i, j)
            .expect("reader visits only cells inside the domain window")
    })
}

fn landtype_hfield_indices(
    lon: f64,
    src_j: usize,
    src_nlat: usize,
    field: &impl Lattice,
) -> (usize, usize) {
    // Canonical global source rows run north-to-south: row 0 is nearest +90°.
    let lat = 90.0 - (src_j as f64 + 0.5) * 180.0 / src_nlat as f64;
    let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * field.nlon() as f64)
        .floor()
        .clamp(0.0, (field.nlon() - 1) as f64) as usize;
    let j = (((lat + 90.0) / 180.0) * field.nlat() as f64)
        .floor()
        .clamp(0.0, (field.nlat() - 1) as f64) as usize;
    (i, j)
}

fn landtype_tile(
    variable: &netcdf::Variable<'_>,
    lat_lon: bool,
    lon_start: usize,
    lon_count: usize,
    lat_start: usize,
    lat_count: usize,
) -> io::Result<Vec<i8>> {
    if lat_lon {
        variable
            .get_values::<i8, _>((
                lat_start..lat_start + lat_count,
                lon_start..lon_start + lon_count,
            ))
            .map_err(crate::netcdf_to_io_error)
    } else {
        variable
            .get_values::<i8, _>((
                lon_start..lon_start + lon_count,
                lat_start..lat_start + lat_count,
            ))
            .map_err(crate::netcdf_to_io_error)
    }
}

fn landtype_source_layout(
    file: &netcdf::File,
    variable: &netcdf::Variable<'_>,
) -> io::Result<(bool, usize, usize, LatitudeOrder, Option<Vec<f64>>)> {
    let dims = variable.dimensions();
    if dims.len() != 2 {
        return Err(invalid("landtype must be 2-D".to_string()));
    }
    let names = dims
        .iter()
        .map(|dimension| dimension.name().to_ascii_lowercase())
        .collect::<Vec<_>>();
    let lat_lon = is_lat_dim(&names[0]) && is_lon_dim(&names[1]);
    let lon_lat = is_lon_dim(&names[0]) && is_lat_dim(&names[1]);
    if !lat_lon && !lon_lat {
        return Err(invalid(format!(
            "landtype dimensions {names:?} must identify longitude and latitude axes"
        )));
    }
    let src_nlon = dims[usize::from(lat_lon)].len();
    let lat_position = usize::from(!lat_lon);
    let src_nlat = dims[lat_position].len();
    if src_nlon == 0 || src_nlat == 0 {
        return Err(invalid("landtype dimensions must be non-empty".to_string()));
    }
    let latitude_order = threshold_latitude_order(file, &dims[lat_position].name(), src_nlat)?;
    let longitude_position = usize::from(lat_lon);
    let longitudes =
        threshold_longitude_coordinates(file, &dims[longitude_position].name(), src_nlon)?;
    Ok((lat_lon, src_nlon, src_nlat, latitude_order, longitudes))
}

fn one_dim_coordinate_values(
    file: &netcdf::File,
    candidates: &[&str],
    dimension_name: &str,
    expected_len: usize,
    axis: &str,
) -> io::Result<Option<Vec<f64>>> {
    let mut selected: Option<Vec<f64>> = None;
    for name in candidates {
        let Some(variable) = file.variable(name) else {
            continue;
        };
        let dims = variable.dimensions();
        if dims.len() != 1
            || !dims[0].name().eq_ignore_ascii_case(dimension_name)
            || dims[0].len() != expected_len
        {
            return Err(invalid(format!(
                "threshold {axis} coordinate {name} must be a 1-D global coordinate on dimension {dimension_name}"
            )));
        }
        let values = if let Ok(values) = variable.get_values::<f64, _>(..) {
            values
        } else {
            variable
                .get_values::<f32, _>(..)
                .map_err(crate::netcdf_to_io_error)?
                .into_iter()
                .map(f64::from)
                .collect()
        };
        crate::require_len(&format!("{axis} coordinate"), values.len(), expected_len)?;
        if let Some(selected) = &selected {
            if selected
                .iter()
                .zip(values.iter())
                .any(|(left, right)| (left - right).abs() > 1e-8)
            {
                return Err(invalid(format!(
                    "threshold {axis} coordinate aliases must agree"
                )));
            }
        } else {
            selected = Some(values);
        }
    }
    Ok(selected)
}

fn validate_regular_global_longitudes(
    file: &netcdf::File,
    dimension_name: &str,
    expected_len: usize,
) -> io::Result<Option<Vec<f64>>> {
    let Some(values) = one_dim_coordinate_values(
        file,
        &[dimension_name, "lon", "longitude", "nav_lon"],
        dimension_name,
        expected_len,
        "longitude",
    )?
    else {
        return Ok(None);
    };
    if values
        .iter()
        .any(|value| !value.is_finite() || !(-360.0..=360.0).contains(value))
    {
        return Err(invalid(
            "threshold longitude coordinate must contain finite degree values in -360..=360"
                .to_string(),
        ));
    }
    if values.len() > 1 {
        let step = 360.0 / values.len() as f64;
        let first_delta = values[1] - values[0];
        let ascending = first_delta > 0.0;
        let signed_step = if ascending { step } else { -step };
        // A hundredth of a cell: coordinates stored as f32 (the 30-arcsecond
        // soil rasters) step by 0.00833 +- 1.5e-5 degrees, and the check is
        // there to keep index arithmetic sound, which half a cell would.
        let tol = step.abs() * 1e-2;
        for pair in values.windows(2) {
            if ((pair[1] - pair[0]) - signed_step).abs() > tol {
                return Err(invalid(
                    "threshold longitude coordinate must be a regular global sequence without a seam duplicate"
                        .to_string(),
                ));
            }
        }
    }
    Ok(Some(values))
}

fn validate_regular_global_latitudes(
    file: &netcdf::File,
    dimension_name: &str,
    expected_len: usize,
) -> io::Result<LatitudeOrder> {
    let Some(values) = one_dim_coordinate_values(
        file,
        &[dimension_name, "lat", "latitude", "nav_lat"],
        dimension_name,
        expected_len,
        "latitude",
    )?
    else {
        return Ok(LatitudeOrder::NorthToSouth);
    };
    if values.iter().any(|value| !value.is_finite()) {
        return Err(invalid(
            "threshold latitude coordinate must contain finite values".to_string(),
        ));
    }
    let north_to_south = values.len() <= 1 || values[0] > values[values.len() - 1];
    let order = if north_to_south {
        LatitudeOrder::NorthToSouth
    } else {
        LatitudeOrder::SouthToNorth
    };
    // As for longitude: f32 centres near the poles are off by up to 4e-6
    // degrees, far below the hundredth of a cell this allows.
    let tol = 1e-2 * 180.0 / expected_len as f64;
    for (idx, value) in values.iter().enumerate() {
        let canonical = match order {
            LatitudeOrder::NorthToSouth => idx,
            LatitudeOrder::SouthToNorth => expected_len - 1 - idx,
        };
        let expected = 90.0 - (canonical as f64 + 0.5) * 180.0 / expected_len as f64;
        if (*value - expected).abs() > tol {
            return Err(invalid(
                "threshold latitude coordinate must be regular global cell centers".to_string(),
            ));
        }
    }
    Ok(order)
}

fn strict_threshold_layout(
    file: &netcdf::File,
    dims: &[netcdf::Dimension<'_>],
    lat_lon: bool,
) -> io::Result<(usize, usize, LatitudeOrder, Option<Vec<f64>>)> {
    let src_nlon = dims[usize::from(lat_lon)].len();
    let lat_position = usize::from(!lat_lon);
    let src_nlat = dims[lat_position].len();
    if src_nlon == 0 || src_nlat == 0 {
        return Err(invalid(
            "threshold dimensions must be non-empty".to_string(),
        ));
    }
    let latitude_order =
        validate_regular_global_latitudes(file, &dims[lat_position].name(), src_nlat)?;
    let longitudes =
        validate_regular_global_longitudes(file, &dims[usize::from(lat_lon)].name(), src_nlon)?;
    Ok((src_nlon, src_nlat, latitude_order, longitudes))
}

fn canonical_latitude_index(
    latitude_order: LatitudeOrder,
    file_index: usize,
    nlat: usize,
) -> usize {
    match latitude_order {
        LatitudeOrder::NorthToSouth => file_index,
        LatitudeOrder::SouthToNorth => nlat - 1 - file_index,
    }
}

fn file_latitude_index(
    latitude_order: LatitudeOrder,
    canonical_index: usize,
    nlat: usize,
) -> usize {
    canonical_latitude_index(latitude_order, canonical_index, nlat)
}

fn source_longitude(index: usize, nlon: usize, coordinates: Option<&[f64]>) -> f64 {
    coordinates.map_or_else(
        || -180.0 + (index as f64 + 0.5) * 360.0 / nlon as f64,
        |values| earthmesh_hfield::wrap_lon_degrees(values[index]),
    )
}

fn shifted_support_longitude_index(lon: f64, support_nlon: usize, longitude_shift: f64) -> usize {
    (((earthmesh_hfield::wrap_lon_degrees(lon + longitude_shift) + 180.0) / 360.0)
        * support_nlon as f64)
        .floor()
        .clamp(0.0, (support_nlon - 1) as f64) as usize
}

fn support_hfield_indices(
    lon: f64,
    src_j: usize,
    src_nlat: usize,
    field: &impl Lattice,
    longitude_shift: f64,
) -> (usize, usize) {
    let (_, j) = landtype_hfield_indices(lon, src_j, src_nlat, field);
    (
        shifted_support_longitude_index(lon, field.nlon(), longitude_shift),
        j,
    )
}

fn nearest_longitude_index(value: f64, source_len: usize, coordinates: Option<&[f64]>) -> usize {
    let Some(coordinates) = coordinates else {
        return scaled_hfield_center_index(value, source_len, true);
    };
    let ascending = coordinates.len() <= 1 || coordinates[0] < coordinates[coordinates.len() - 1];
    let target = earthmesh_hfield::wrap_lon_degrees(value);
    let mut best = (f64::INFINITY, 0usize);
    for shifted in [target - 360.0, target, target + 360.0] {
        let insertion = if ascending {
            coordinates.partition_point(|coordinate| *coordinate < shifted)
        } else {
            coordinates.partition_point(|coordinate| *coordinate > shifted)
        };
        for index in [
            insertion.saturating_sub(1),
            insertion.min(coordinates.len() - 1),
        ] {
            let distance = (coordinates[index] - shifted).abs();
            if distance < best.0 {
                best = (distance, index);
            }
        }
    }
    best.1
}

fn is_missing_numeric(value: impl Into<f64>, missing: &[f64]) -> bool {
    missing.contains(&value.into())
}

#[cfg(test)]
thread_local! {
    /// Rows per band in place of the byte budget, so a small file is read in
    /// several bands.
    static TEST_BAND_ROWS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// Whether a variable is stored contiguously (classic NetCDF, or NetCDF-4
/// without chunking): its rows then follow one another on disk.
fn netcdf_is_contiguous(variable: &netcdf::Variable<'_>) -> bool {
    matches!(variable.chunking(), Ok(None))
}

/// Bytes one longitude stripe of a contiguous raster may hold once read.
const CONTIGUOUS_STRIPE_BYTES: usize = 256 << 20;

/// How many longitudes one read takes.
///
/// A chunked NetCDF-4 variable is read a chunk wide. A contiguous (classic)
/// variable stored latitude-major is widened to `CONTIGUOUS_STRIPE_BYTES`: a
/// stripe of 128 longitudes over `rows` latitudes is `rows` separate reads of
/// 512 bytes, and the 30-arcsecond global DEM took 7.3 million of them --
/// minutes from an external volume, where 1,500-wide stripes read the same
/// bytes in a twelfth of the requests.
fn netcdf_longitude_tile_size(
    variable: &netcdf::Variable<'_>,
    lat_lon: bool,
    src_nlon: usize,
    fallback: usize,
    rows: usize,
) -> usize {
    let chunk = variable
        .chunking()
        .ok()
        .flatten()
        .and_then(|chunking| chunking.get(usize::from(lat_lon)).copied())
        .filter(|size| *size > 0);
    match chunk {
        Some(size) => size,
        None if lat_lon => fallback.max(CONTIGUOUS_STRIPE_BYTES / (rows.max(1) * 8)),
        None => fallback,
    }
    .min(src_nlon)
}

const LANDTYPE_MAXLC_CACHE_VERSION: u32 = 1;

#[derive(Clone, Debug, Deserialize, Eq, Hash, PartialEq, Serialize)]
struct LandtypeMaxlcIdentity {
    canonical_path: PathBuf,
    source_len: u64,
    modified_unix_nanos: u128,
    unix_device: Option<u64>,
    unix_inode: Option<u64>,
    unix_changed_nanos: Option<i128>,
}

#[derive(Debug, Deserialize, Serialize)]
struct LandtypeMaxlcCacheRecord {
    version: u32,
    source: LandtypeMaxlcIdentity,
    maxlc: i32,
    checksum: u64,
}

fn landtype_maxlc_cache() -> &'static Mutex<HashMap<LandtypeMaxlcIdentity, i32>> {
    static CACHE: OnceLock<Mutex<HashMap<LandtypeMaxlcIdentity, i32>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn landtype_maxlc_cache_identity(path: &Path) -> io::Result<Option<LandtypeMaxlcIdentity>> {
    let metadata = std::fs::metadata(path)?;
    let Some(modified_unix_nanos) = metadata
        .modified()
        .ok()
        .and_then(|time| time.duration_since(std::time::UNIX_EPOCH).ok())
        .map(|duration| duration.as_nanos())
    else {
        return Ok(None);
    };
    let canonical = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    #[cfg(unix)]
    let (unix_device, unix_inode, unix_changed_nanos) = {
        use std::os::unix::fs::MetadataExt;
        (
            Some(metadata.dev()),
            Some(metadata.ino()),
            Some(i128::from(metadata.ctime()) * 1_000_000_000 + i128::from(metadata.ctime_nsec())),
        )
    };
    #[cfg(not(unix))]
    let (unix_device, unix_inode, unix_changed_nanos) = (None, None, None);
    Ok(Some(LandtypeMaxlcIdentity {
        canonical_path: canonical,
        source_len: metadata.len(),
        modified_unix_nanos,
        unix_device,
        unix_inode,
        unix_changed_nanos,
    }))
}

fn open_landtype_netcdf_with<F>(
    path: &Path,
    opener: F,
) -> io::Result<(netcdf::File, Option<LandtypeMaxlcIdentity>)>
where
    F: FnOnce(&Path) -> io::Result<netcdf::File>,
{
    // Bind the path identity to the handle. Capturing identity only after open
    // can associate an already-open old inode with a newly atomically replaced
    // path and then cache the old maxlc under the new file's identity.
    let identity_before = landtype_maxlc_cache_identity(path)?;
    let file = opener(path)?;
    let identity_after = landtype_maxlc_cache_identity(path)?;
    if identity_before != identity_after {
        return Err(io::Error::other(
            "landtype source changed while opening NetCDF",
        ));
    }
    Ok((file, identity_before))
}

fn open_landtype_netcdf(path: &Path) -> io::Result<(netcdf::File, Option<LandtypeMaxlcIdentity>)> {
    open_landtype_netcdf_with(path, |path| {
        crate::open_netcdf(path).map_err(crate::netcdf_to_io_error)
    })
}

fn stable_landtype_cache_key(path: &Path) -> u64 {
    #[cfg(unix)]
    let bytes = {
        use std::os::unix::ffi::OsStrExt;
        path.as_os_str().as_bytes()
    };
    #[cfg(not(unix))]
    let path_text = path.to_string_lossy();
    #[cfg(not(unix))]
    let bytes = path_text.as_bytes();

    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

fn landtype_maxlc_cache_directories() -> Vec<PathBuf> {
    #[cfg(test)]
    {
        vec![std::env::temp_dir().join("earthmesh-hfield-maxlc-test-cache")]
    }
    #[cfg(not(test))]
    {
        let mut directories = Vec::new();
        #[cfg(target_os = "macos")]
        if let Some(home) = std::env::var_os("HOME").filter(|value| !value.is_empty()) {
            directories.push(PathBuf::from(home).join("Library/Caches/EarthMesh"));
        }
        #[cfg(target_os = "linux")]
        if let Some(cache) = std::env::var_os("XDG_CACHE_HOME").filter(|value| !value.is_empty()) {
            directories.push(PathBuf::from(cache).join("earthmesh"));
        } else if let Some(home) = std::env::var_os("HOME").filter(|value| !value.is_empty()) {
            directories.push(PathBuf::from(home).join(".cache/earthmesh"));
        }
        let fallback = std::env::temp_dir().join("earthmesh-cache");
        if !directories.contains(&fallback) {
            directories.push(fallback);
        }
        directories
    }
}

fn landtype_maxlc_cache_path(directory: &Path, source: &LandtypeMaxlcIdentity) -> PathBuf {
    directory.join(format!(
        "landtype-maxlc-v{LANDTYPE_MAXLC_CACHE_VERSION}-{:016x}.json",
        stable_landtype_cache_key(&source.canonical_path)
    ))
}

fn landtype_maxlc_checksum(source: &LandtypeMaxlcIdentity, maxlc: i32) -> u64 {
    let mut hasher = DefaultHasher::new();
    LANDTYPE_MAXLC_CACHE_VERSION.hash(&mut hasher);
    source.hash(&mut hasher);
    maxlc.hash(&mut hasher);
    hasher.finish()
}

fn read_landtype_maxlc_cache(source: &LandtypeMaxlcIdentity) -> Option<i32> {
    landtype_maxlc_cache_directories()
        .into_iter()
        .find_map(|directory| {
            let contents = std::fs::read(landtype_maxlc_cache_path(&directory, source)).ok()?;
            let record = serde_json::from_slice::<LandtypeMaxlcCacheRecord>(&contents).ok()?;
            (record.version == LANDTYPE_MAXLC_CACHE_VERSION
                && record.source == *source
                && (0..=i32::from(i8::MAX)).contains(&record.maxlc)
                && record.checksum == landtype_maxlc_checksum(source, record.maxlc))
            .then_some(record.maxlc)
        })
}

fn write_landtype_maxlc_cache(source: &LandtypeMaxlcIdentity, maxlc: i32) -> io::Result<()> {
    static NEXT_TEMP_FILE: AtomicU64 = AtomicU64::new(0);

    let record = LandtypeMaxlcCacheRecord {
        version: LANDTYPE_MAXLC_CACHE_VERSION,
        source: source.clone(),
        maxlc,
        checksum: landtype_maxlc_checksum(source, maxlc),
    };
    let mut last_error = None;
    for directory in landtype_maxlc_cache_directories() {
        let result = (|| {
            std::fs::create_dir_all(&directory)?;
            let cache = landtype_maxlc_cache_path(&directory, source);
            let mut temp_name = cache
                .file_name()
                .unwrap_or_else(|| std::ffi::OsStr::new("earthmesh-maxlc"))
                .to_os_string();
            temp_name.push(format!(
                ".{}.{}.{}.tmp",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map_or(0, |duration| duration.as_nanos()),
                NEXT_TEMP_FILE.fetch_add(1, Ordering::Relaxed)
            ));
            let temp = cache.with_file_name(temp_name);
            let write_result = (|| {
                let mut file = std::fs::OpenOptions::new()
                    .create_new(true)
                    .write(true)
                    .open(&temp)?;
                serde_json::to_writer(&mut file, &record).map_err(io::Error::other)?;
                file.write_all(b"\n")?;
                file.sync_all()?;
                drop(file);
                std::fs::rename(&temp, &cache)
            })();
            if write_result.is_err() {
                let _ = std::fs::remove_file(temp);
            }
            write_result
        })();
        match result {
            Ok(()) => return Ok(()),
            Err(error) => last_error = Some(error),
        }
    }
    Err(last_error.unwrap_or_else(|| io::Error::other("no landtype cache directory available")))
}

#[cfg(test)]
fn landtype_maxlc_scan_counts() -> &'static Mutex<HashMap<LandtypeMaxlcIdentity, usize>> {
    static COUNTS: OnceLock<Mutex<HashMap<LandtypeMaxlcIdentity, usize>>> = OnceLock::new();
    COUNTS.get_or_init(|| Mutex::new(HashMap::new()))
}

/// The inland-water class a land type source marks, from the largest class in
/// it -- the class the land statistics leave out.
///
/// The convention was "the largest class is water", which holds for IGBP
/// (17 classes, 17 = water bodies) and not for the USGS 24-category scheme,
/// where 16 is water bodies and 24 is snow and ice: a USGS source left its
/// ice out of every land statistic and kept its lakes in. No IGBP class is
/// above 17, so a largest class of 18..=24 is USGS. Anything else (IGBP, or a
/// source of its own) keeps the convention. In both schemes the ocean is 0,
/// which the land-type bins count as ocean on their own.
const LANDTYPE_OCEAN: i8 = 0;

fn landtype_water_class(largest_class: i32) -> i32 {
    const USGS_WATER_BODIES: i32 = 16;
    if (18..=24).contains(&largest_class) {
        USGS_WATER_BODIES
    } else {
        largest_class
    }
}

fn landtype_global_maxlc(
    path: &Path,
    source_identity: Option<&LandtypeMaxlcIdentity>,
    variable: &netcdf::Variable<'_>,
    lat_lon: bool,
    src_nlon: usize,
    src_nlat: usize,
    missing: &[f64],
) -> io::Result<i32> {
    if let Some(source) = source_identity {
        if let Some(maxlc) = landtype_maxlc_cache()
            .lock()
            .map_err(|_| io::Error::other("landtype maxlc cache lock poisoned"))?
            .get(source)
            .copied()
        {
            return Ok(maxlc);
        }
        if let Some(maxlc) = read_landtype_maxlc_cache(source) {
            landtype_maxlc_cache()
                .lock()
                .map_err(|_| io::Error::other("landtype maxlc cache lock poisoned"))?
                .insert(source.clone(), maxlc);
            return Ok(maxlc);
        }
        #[cfg(test)]
        {
            *landtype_maxlc_scan_counts()
                .lock()
                .expect("landtype maxlc scan-count lock")
                .entry(source.clone())
                .or_default() += 1;
        }
    }

    let tile_lon = netcdf_longitude_tile_size(variable, lat_lon, src_nlon, 256, src_nlat);
    let mut maxlc = 0_i32;
    let mut has_valid = false;
    for lon_start in (0..src_nlon).step_by(tile_lon) {
        let lon_count = tile_lon.min(src_nlon - lon_start);
        for value in landtype_tile(variable, lat_lon, lon_start, lon_count, 0, src_nlat)? {
            if is_missing_numeric(value, missing) {
                continue;
            }
            if value < 0 {
                return Err(invalid(format!(
                    "landtype value {value} must be non-negative"
                )));
            }
            has_valid = true;
            maxlc = maxlc.max(i32::from(value));
        }
    }
    if !has_valid {
        return Err(invalid("landtype contains no valid values".to_string()));
    }
    if let Some(source) = source_identity {
        if landtype_maxlc_cache_identity(path)?.as_ref() != Some(source) {
            return Err(io::Error::other(
                "landtype source changed while scanning global maxlc",
            ));
        }
        landtype_maxlc_cache()
            .lock()
            .map_err(|_| io::Error::other("landtype maxlc cache lock poisoned"))?
            .insert(source.clone(), maxlc);
        // If every user/temp cache directory is unavailable, retain the exact
        // value in-process and retry persistence on the next CLI invocation.
        let _ = write_landtype_maxlc_cache(source, maxlc);
    }
    Ok(maxlc)
}

fn active_hfield_axes(
    field: &impl Lattice,
    domain: Option<&HfieldDomainMask>,
) -> (Vec<bool>, Vec<bool>) {
    domain.map_or_else(
        || (vec![true; field.nlon()], vec![true; field.nlat()]),
        |domain| {
            let mut active_lon = vec![false; field.nlon()];
            let mut active_lat = vec![false; field.nlat()];
            for (k, &active) in domain.active.iter().enumerate() {
                if active {
                    let (i, j) = domain.window.global(k);
                    active_lon[i] = true;
                    active_lat[j] = true;
                }
            }
            (active_lon, active_lat)
        },
    )
}

fn active_source_latitude_window(
    field: &impl Lattice,
    active_lat: &[bool],
    src_nlat: usize,
    latitude_order: LatitudeOrder,
) -> io::Result<(usize, usize, usize, usize)> {
    let mut canonical_start = None;
    let mut canonical_end = 0usize;
    let mut include_source_row = |src_j: usize| {
        canonical_start = Some(canonical_start.map_or(src_j, |start: usize| start.min(src_j)));
        canonical_end = canonical_end.max(src_j);
    };
    for src_j in 0..src_nlat {
        let (_, field_j) = landtype_hfield_indices(0.0, src_j, src_nlat, field);
        if active_lat[field_j] {
            include_source_row(src_j);
        }
    }
    // A finer HField row may contain no coarser source center. Include the
    // nearest source row needed by the dense fallback instead of rejecting a
    // valid regional domain before that fallback can run.
    for (field_j, active) in active_lat.iter().copied().enumerate() {
        if active {
            include_source_row(scaled_hfield_center_index(
                field.lat_center(field_j),
                src_nlat,
                false,
            ));
        }
    }
    let canonical_start = canonical_start.ok_or_else(|| {
        invalid("regional HField domain contains no active source rows".to_string())
    })?;
    let count = canonical_end - canonical_start + 1;
    let file_start = match latitude_order {
        LatitudeOrder::NorthToSouth => canonical_start,
        LatitudeOrder::SouthToNorth => src_nlat - 1 - canonical_end,
    };
    Ok((canonical_start, canonical_end, file_start, count))
}

/// Stream a production landtype raster directly into fixed-size HField bins.
/// Regional domains read only the source chunks intersecting their active
/// HField rows/columns instead of decompressing the entire global raster.
/// Memory is O(hfield cells + one tile), independent of source resolution.
#[cfg(test)]
fn read_landtype_source_for_hfield(
    path: &Path,
    field: &HField,
    domain: Option<&HfieldDomainMask>,
) -> io::Result<LandtypeBinStats> {
    read_landtype_source_for_hfield_with_options(path, field, domain, 0.0, false, true, false)
}

pub fn read_landtype_support(
    path: &Path,
    grid: &impl Lattice,
    domain: Option<&HfieldDomainMask>,
    longitude_shift: f64,
) -> io::Result<LandtypeBinStats> {
    read_landtype_source_for_hfield_with_options(
        path,
        grid,
        domain,
        longitude_shift,
        true,
        false,
        true,
    )
}

/// The land mask a threshold statistic reads through. `land_surface` also
/// leaves out the ocean (class 0): a land mesh asks about its land, and a
/// coastal cell's slope or soil mean diluted by the sea it overlaps describes
/// neither. Other meshes keep the ocean, whose own statistics they may want.
pub fn support_landtype_mask(path: &Path, land_surface: bool) -> io::Result<LandtypeMaskSource> {
    let mut mask = read_landtype_mask_source_for_hfield_with_options(path, true)?;
    mask.ocean_excluded = land_surface;
    Ok(mask)
}

fn read_landtype_source_for_hfield_with_options(
    path: &Path,
    field: &impl Lattice,
    domain: Option<&HfieldDomainMask>,
    longitude_shift: f64,
    strict_layout: bool,
    nearest_fallback: bool,
    exclude_maxlc_before_counts: bool,
) -> io::Result<LandtypeBinStats> {
    let (file, source_identity) = open_landtype_netcdf(path)?;
    let variable = file
        .variable("landtype")
        .ok_or_else(|| invalid("missing landtype variable".to_string()))?;
    let (lat_lon, src_nlon, src_nlat, latitude_order, longitudes) = if strict_layout {
        let dims = variable.dimensions();
        if dims.len() != 2 {
            return Err(invalid("landtype must be 2-D".to_string()));
        }
        let names = dims
            .iter()
            .map(|dimension| dimension.name().to_ascii_lowercase())
            .collect::<Vec<_>>();
        let lat_lon = is_lat_dim(&names[0]) && is_lon_dim(&names[1]);
        let lon_lat = is_lon_dim(&names[0]) && is_lat_dim(&names[1]);
        if !lat_lon && !lon_lat {
            return Err(invalid(format!(
                "landtype dimensions {names:?} must identify longitude and latitude axes"
            )));
        }
        let (src_nlon, src_nlat, latitude_order, longitudes) =
            strict_threshold_layout(&file, dims, lat_lon)?;
        (lat_lon, src_nlon, src_nlat, latitude_order, longitudes)
    } else {
        landtype_source_layout(&file, &variable)?
    };
    let missing = numeric_missing_values(&variable)?;
    let (active_lon, active_lat) = active_hfield_axes(field, domain);
    if !active_lon.iter().any(|active| *active) || !active_lat.iter().any(|active| *active) {
        return Ok(LandtypeBinStats::new(field, domain));
    }
    let (_, _, lat_start, lat_count) =
        active_source_latitude_window(field, &active_lat, src_nlat, latitude_order)?;
    let active_local_lat = (0..lat_count)
        .filter_map(|local_file_j| {
            let file_j = lat_start + local_file_j;
            let src_j = canonical_latitude_index(latitude_order, file_j, src_nlat);
            let (_, field_j) = landtype_hfield_indices(0.0, src_j, src_nlat, field);
            active_lat[field_j].then_some((local_file_j, field_j))
        })
        .collect::<Vec<_>>();
    // Match NetCDF-4's longitude chunk width when available. Re-reading narrow
    // stripes inside a large compressed chunk can otherwise decompress the same
    // data dozens of times.
    let tile_lon = netcdf_longitude_tile_size(&variable, lat_lon, src_nlon, 256, lat_count);
    let mut bins = LandtypeBinStats::new(field, domain);
    let maxlc = landtype_water_class(landtype_global_maxlc(
        path,
        source_identity.as_ref(),
        &variable,
        lat_lon,
        src_nlon,
        src_nlat,
        &missing,
    )?);
    let mut has_valid = false;
    for lon_start in (0..src_nlon).step_by(tile_lon) {
        let lon_count = tile_lon.min(src_nlon - lon_start);
        let active_local_lon = (0..lon_count)
            .filter_map(|local_i| {
                let lon = source_longitude(lon_start + local_i, src_nlon, longitudes.as_deref());
                let (field_i, _) = support_hfield_indices(lon, 0, src_nlat, field, longitude_shift);
                active_lon[field_i].then_some((local_i, field_i))
            })
            .collect::<Vec<_>>();
        if active_local_lon.is_empty() {
            continue;
        }
        let raw = landtype_tile(
            &variable, lat_lon, lon_start, lon_count, lat_start, lat_count,
        )?;
        crate::require_len("landtype tile", raw.len(), lon_count * lat_count)?;
        let tile = TileView {
            raw: &raw,
            lat_lon,
            lon_count,
            lat_count,
            missing: &missing,
            excluded: exclude_maxlc_before_counts.then_some(maxlc),
            domain,
            nlat: field.nlat(),
        };
        has_valid |= bin_tile(&mut bins, &tile, &active_local_lon, &active_local_lat)?;
    }
    // Preserve dense categorical behavior when the HField is finer than the
    // LandType raster (or an active longitude column contains no source
    // center): empty active bins inherit their nearest source class.
    if !nearest_fallback {
        return Ok(bins);
    }
    let mut nearest_by_i = std::collections::BTreeMap::<usize, Vec<(usize, usize)>>::new();
    for i in 0..field.nlon() {
        let src_i = nearest_longitude_index(field.lon_center(i), src_nlon, longitudes.as_deref());
        for j in 0..field.nlat() {
            if domain.is_some_and(|domain| !domain.is_active(i, j)) {
                continue;
            }
            let out = cell_index(domain, field.nlat(), i, j);
            if bins.total_at(out) == 0 {
                let src_j = scaled_hfield_center_index(field.lat_center(j), src_nlat, false);
                nearest_by_i.entry(src_i).or_default().push((src_j, out));
            }
        }
    }
    for (src_i, targets) in nearest_by_i {
        let row = landtype_tile(&variable, lat_lon, src_i, 1, 0, src_nlat)?;
        for (src_j, out) in targets {
            let file_j = file_latitude_index(latitude_order, src_j, src_nlat);
            let value = row[file_j];
            if is_missing_numeric(value, &missing) {
                continue;
            }
            if exclude_maxlc_before_counts && i32::from(value) == maxlc {
                continue;
            }
            bins.record(out, i32::from(value))?;
            has_valid = true;
        }
    }
    if !has_valid {
        return Err(invalid("landtype contains no valid values".to_string()));
    }
    if !exclude_maxlc_before_counts {
        bins.exclude_class(maxlc);
    }
    Ok(bins)
}

/// One raster tile as the binning reads it.
struct TileView<'a> {
    raw: &'a [i8],
    lat_lon: bool,
    lon_count: usize,
    lat_count: usize,
    missing: &'a [f64],
    /// The class dropped before the counts, if it is.
    excluded: Option<i32>,
    domain: Option<&'a HfieldDomainMask>,
    nlat: usize,
}

impl TileView<'_> {
    /// The sample at a tile column and row, if it is counted at all.
    fn sample(&self, local_i: usize, local_file_j: usize) -> Option<i8> {
        let index = if self.lat_lon {
            local_file_j * self.lon_count + local_i
        } else {
            local_i * self.lat_count + local_file_j
        };
        let value = self.raw[index];
        if is_missing_numeric(value, self.missing) || self.excluded == Some(i32::from(value)) {
            None
        } else {
            Some(value)
        }
    }
}

/// Bin one tile, one sample at a time: the reader's original loop, kept as the
/// oracle for [`bin_tile`]. Returns whether any sample was counted.
#[cfg(test)]
fn bin_tile_serial(
    bins: &mut LandtypeBinStats,
    tile: &TileView<'_>,
    columns: &[(usize, usize)],
    rows: &[(usize, usize)],
) -> io::Result<bool> {
    let mut has_valid = false;
    for &(local_i, field_i) in columns {
        for &(local_file_j, field_j) in rows {
            let Some(value) = tile.sample(local_i, local_file_j) else {
                continue;
            };
            if tile
                .domain
                .is_some_and(|domain| !domain.is_active(field_i, field_j))
            {
                continue;
            }
            has_valid = true;
            bins.record(
                cell_index(tile.domain, tile.nlat, field_i, field_j),
                i32::from(value),
            )?;
        }
    }
    Ok(has_valid)
}

/// One HField column's counts from one tile.
struct ColumnCounts {
    field_i: usize,
    total: Vec<usize>,
    ocean: Vec<usize>,
    land: Vec<usize>,
    classes: Vec<Vec<(i32, usize)>>,
}

/// Bin one tile across threads.
///
/// A bin is one HField cell, `(field_i, field_j)`, so the tile's columns are
/// split by `field_i` -- every column of one `field_i` in the same task, in
/// ascending order -- and each task counts into its own arrays. A bin's
/// samples are therefore seen in exactly the order the one-at-a-time loop saw
/// them, and merging the tasks in order gives the same counts and the same
/// class order. The decompression before this is serial (the NetCDF library
/// holds a lock); this was the part that was not.
fn bin_tile(
    bins: &mut LandtypeBinStats,
    tile: &TileView<'_>,
    columns: &[(usize, usize)],
    rows: &[(usize, usize)],
) -> io::Result<bool> {
    use rayon::prelude::*;
    // Tile columns grouped by the HField column they land in, in order of
    // first appearance; a wrap at the seam can return to an earlier column.
    let mut by_field: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut position = std::collections::HashMap::new();
    for &(local_i, field_i) in columns {
        let index = *position.entry(field_i).or_insert_with(|| {
            by_field.push((field_i, Vec::new()));
            by_field.len() - 1
        });
        by_field[index].1.push(local_i);
    }
    let counted = by_field
        .par_iter()
        .map(|(field_i, locals)| -> io::Result<ColumnCounts> {
            let mut column = ColumnCounts {
                field_i: *field_i,
                total: vec![0; tile.nlat],
                ocean: vec![0; tile.nlat],
                land: vec![0; tile.nlat],
                classes: vec![Vec::new(); tile.nlat],
            };
            for &local_i in locals {
                for &(local_file_j, field_j) in rows {
                    let Some(value) = tile.sample(local_i, local_file_j) else {
                        continue;
                    };
                    if tile
                        .domain
                        .is_some_and(|domain| !domain.is_active(*field_i, field_j))
                    {
                        continue;
                    }
                    let landtype = i32::from(value);
                    if landtype < 0 {
                        return Err(invalid(format!(
                            "landtype value {landtype} must be non-negative"
                        )));
                    }
                    column.total[field_j] += 1;
                    if landtype == 0 {
                        column.ocean[field_j] += 1;
                    } else {
                        column.land[field_j] += 1;
                        let classes = &mut column.classes[field_j];
                        match classes.iter_mut().find(|(class, _)| *class == landtype) {
                            Some((_, count)) => *count += 1,
                            None => classes.push((landtype, 1)),
                        }
                    }
                }
            }
            Ok(column)
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut has_valid = false;
    for column in counted {
        for field_j in 0..tile.nlat {
            if column.total[field_j] == 0 {
                continue;
            }
            has_valid = true;
            bins.merge(
                cell_index(tile.domain, tile.nlat, column.field_i, field_j),
                column.total[field_j],
                column.ocean[field_j],
                column.land[field_j],
                &column.classes[field_j],
            );
        }
    }
    Ok(has_valid)
}

#[derive(Clone, Debug)]
pub struct LandtypeMaskSource {
    path: std::path::PathBuf,
    nlon: usize,
    nlat: usize,
    lat_lon: bool,
    latitude_order: LatitudeOrder,
    longitudes: Option<Vec<f64>>,
    missing: Vec<f64>,
    maxlc: i32,
    ocean_excluded: bool,
}

impl LandtypeMaskSource {
    fn excludes(&self, value: i8) -> bool {
        i32::from(value) == self.maxlc
            || (self.ocean_excluded && value == LANDTYPE_OCEAN)
            || is_missing_numeric(value, &self.missing)
    }
}

#[cfg(test)]
fn read_landtype_mask_source_for_hfield(path: &Path) -> io::Result<LandtypeMaskSource> {
    read_landtype_mask_source_for_hfield_with_options(path, false)
}

fn read_landtype_mask_source_for_hfield_with_options(
    path: &Path,
    strict_layout: bool,
) -> io::Result<LandtypeMaskSource> {
    let (file, source_identity) = open_landtype_netcdf(path)?;
    let variable = file
        .variable("landtype")
        .ok_or_else(|| invalid("missing landtype variable".to_string()))?;
    let (lat_lon, src_nlon, src_nlat, latitude_order, longitudes) = if strict_layout {
        let dims = variable.dimensions();
        if dims.len() != 2 {
            return Err(invalid("landtype must be 2-D".to_string()));
        }
        let names = dims
            .iter()
            .map(|dimension| dimension.name().to_ascii_lowercase())
            .collect::<Vec<_>>();
        let lat_lon = is_lat_dim(&names[0]) && is_lon_dim(&names[1]);
        let lon_lat = is_lon_dim(&names[0]) && is_lat_dim(&names[1]);
        if !lat_lon && !lon_lat {
            return Err(invalid(format!(
                "landtype dimensions {names:?} must identify longitude and latitude axes"
            )));
        }
        let (src_nlon, src_nlat, latitude_order, longitudes) =
            strict_threshold_layout(&file, dims, lat_lon)?;
        (lat_lon, src_nlon, src_nlat, latitude_order, longitudes)
    } else {
        landtype_source_layout(&file, &variable)?
    };
    let missing = numeric_missing_values(&variable)?;
    let maxlc = landtype_water_class(landtype_global_maxlc(
        path,
        source_identity.as_ref(),
        &variable,
        lat_lon,
        src_nlon,
        src_nlat,
        &missing,
    )?);
    Ok(LandtypeMaskSource {
        path: path.to_path_buf(),
        nlon: src_nlon,
        nlat: src_nlat,
        lat_lon,
        latitude_order,
        longitudes,
        missing,
        maxlc,
        ocean_excluded: false,
    })
}

#[cfg(test)]
fn apply_landtype_basic_thresholds_from_source(
    field: &mut HField,
    landtypes: &[Vec<i32>],
    maxlc: i32,
    refine: &RefineConfig,
    mesh_type: &str,
    base_m: f64,
    level: usize,
) -> io::Result<usize> {
    let src_nlon = landtypes.len().checked_sub(1).ok_or_else(|| {
        invalid("landtype source must include a Canonical placeholder row".to_string())
    })?;
    let src_nlat = landtypes
        .get(1)
        .and_then(|row| row.len().checked_sub(1))
        .ok_or_else(|| {
            invalid("landtype source must include a Canonical placeholder column".to_string())
        })?;
    for row in landtypes.iter().skip(1) {
        if row.len() != src_nlat + 1 {
            return Err(invalid(
                "landtype source rows must have equal width".to_string(),
            ));
        }
    }

    let mut bins = LandtypeBinStats::new(field, None);

    for src_i in 0..src_nlon {
        let lon = source_longitude(src_i, src_nlon, None);
        for src_j in 0..src_nlat {
            let out = landtype_hfield_bin(lon, src_j, src_nlat, field);
            bins.record(out, landtypes[src_i + 1][src_j + 1])?;
        }
    }
    bins.exclude_class(maxlc);

    apply_landtype_basic_thresholds_from_bins(
        field, &bins, refine, mesh_type, base_m, level, None, None,
    )
}

/// What a block of h-field cells contains.
#[derive(Default)]
#[cfg(test)]
struct LandtypeBlockStats {
    total: usize,
    ocean: usize,
    land: usize,
    distinct: usize,
    max_class_count: usize,
}

/// How many h-field cells span `meters` of latitude, at least one.
#[cfg(test)]
fn hfield_cells_for_meters(field: &HField, meters: f64) -> usize {
    let meters_per_degree = std::f64::consts::PI * earthmesh_core::EARTH_RADIUS_METERS / 180.0;
    let cell_meters = field.dlat_degrees() * meters_per_degree;
    if !cell_meters.is_finite() || cell_meters <= 0.0 || !meters.is_finite() || meters <= 0.0 {
        return 1;
    }
    ((meters / cell_meters).round() as usize).max(1)
}

/// Apply one "what does a cell contain" criterion across the level ladder.
///
/// How many land types crowd into a cell, whether one class dominates it, what
/// fraction of it is sea — every one of these is a question about a cell, so the
/// answer depends on how big the cell is. Asking it once over an h-field raster
/// cell gives the same answer at every level, because that cell's size comes
/// from the base resolution and has nothing to do with the cell being decided;
/// the original algorithm asks it per triangle instead.
///
/// So the question is put once per level, over a block of h-field cells the size
/// of that level's parent cell: "would a cell of the size this level refines
/// away be too heterogeneous?" Coarse levels use wide blocks and set a coarse
/// `h`, fine levels narrow blocks and a fine `h`, and `min` accumulates them
/// into the nested field Method-C wants. Each level is evaluated independently; proportion criteria need not be
/// monotone in block size. The pointwise minimum preserves all triggered targets.
///
/// Blocks are grid-aligned, not mesh-cell supports. Rounding, the one-bin floor,
/// and clipped terminal blocks approximate the requested latitude scale; longitude
/// uses the same bin count, not a geodesic distance. Fine levels may reuse exactly
/// the same support, which the audit reports rather than hiding as scale adaptation.
#[cfg(test)]
fn apply_cell_content_threshold(
    field: &mut HField,
    bins: &LandtypeBinStats,
    base_m: f64,
    max_level: usize,
    domain: Option<&HfieldDomainMask>,
    criterion: &str,
    mut audit: Option<&mut ThresholdAudit>,
    demanded: impl Fn(&LandtypeBlockStats) -> bool,
) {
    let nlon = field.nlon();
    let nlat = field.nlat();
    let len = nlon * nlat;
    let mut classes: Vec<(i32, usize)> = Vec::new();
    for level in 1..=max_level {
        let parent_meters = base_m / 2f64.powi((level - 1) as i32);
        let block = hfield_cells_for_meters(field, parent_meters);
        let mut active = vec![false; len];
        let mut i0 = 0usize;
        while i0 < nlon {
            let i1 = (i0 + block).min(nlon);
            let mut j0 = 0usize;
            while j0 < nlat {
                let j1 = (j0 + block).min(nlat);
                let mut stats = LandtypeBlockStats::default();
                classes.clear();
                for i in i0..i1 {
                    for j in j0..j1 {
                        let idx = i * nlat + j;
                        stats.total += bins.total_at(idx);
                        stats.ocean += bins.ocean_at(idx);
                        stats.land += bins.land_at(idx);
                        bins.merge_class_counts_into(idx, &mut classes);
                    }
                }
                stats.distinct = classes.len();
                stats.max_class_count = classes.iter().map(|(_, count)| *count).max().unwrap_or(0);
                if demanded(&stats) {
                    for i in i0..i1 {
                        for j in j0..j1 {
                            active[i * nlat + j] = true;
                        }
                    }
                }
                j0 = j1;
            }
            i0 = i1;
        }
        if let Some(audit) = audit.as_deref_mut() {
            audit.record(
                field,
                domain,
                criterion,
                level,
                block,
                parent_meters,
                "per_level_parent_blocks",
                &active,
                None,
            );
        }
        min_with_bool_matrix(field, &active, base_m / 2f64.powi(level as i32), domain);
    }
}

#[cfg(test)]
fn apply_landtype_basic_thresholds_from_bins(
    field: &mut HField,
    bins: &LandtypeBinStats,
    refine: &RefineConfig,
    mesh_type: &str,
    base_m: f64,
    target_level: usize,
    domain: Option<&HfieldDomainMask>,
    mut audit: Option<&mut ThresholdAudit>,
) -> io::Result<usize> {
    let len = field.nlon() * field.nlat();
    let max_level = target_level.clamp(1, 20);
    if bins.slot_by_hfield.len() != len {
        return Err(invalid(
            "landtype HField bin count does not match the target field".to_string(),
        ));
    }

    let mut applied = 0usize;
    if has_land_thresholds(refine, mesh_type) && refine.refine_num_landtypes {
        apply_cell_content_threshold(
            field,
            bins,
            base_m,
            max_level,
            domain,
            "num_landtypes",
            audit.as_deref_mut(),
            |block| block.distinct as i32 > refine.th_num_landtypes,
        );
        applied += 1;
    }
    if has_land_thresholds(refine, mesh_type) && refine.refine_area_mainland {
        apply_cell_content_threshold(
            field,
            bins,
            base_m,
            max_level,
            domain,
            "area_mainland",
            audit.as_deref_mut(),
            |block| {
                block.land > 0
                    && (block.max_class_count as f64 / block.land as f64) < refine.th_area_mainland
            },
        );
        applied += 1;
    }
    if has_ocean_thresholds(refine, mesh_type) {
        apply_cell_content_threshold(
            field,
            bins,
            base_m,
            max_level,
            domain,
            "sea_ratio",
            audit,
            |block| {
                block.total > 0 && {
                    let ratio = block.ocean as f64 / block.total as f64;
                    ratio > refine.th_sea_ratio[0] && ratio < refine.th_sea_ratio[1]
                }
            },
        );
        applied += 1;
    }
    Ok(applied)
}

/// The h-field a spherical run asks for: named regions and threshold rasters
/// composed, the hydro target applied, and the whole constrained to the
/// domain. This is the request, not a backend's: Method-C spawns from its
/// quantised levels and red-green marks from them.
#[allow(clippy::too_many_arguments)]
pub fn compose_spherical_hfield(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: &EarthmeshConfig,
    base_m: f64,
    options: &HfieldRefineOptions,
    threshold_level: usize,
    domain: Option<&GridRegion>,
) -> io::Result<HField> {
    let mut field = compose_requirement(
        regions,
        refine,
        mesh_type,
        config,
        base_m,
        options,
        threshold_level,
        domain,
        base_m,
    )?
    .field;
    constrain_hfield_to_domain(&mut field, domain, base_m, options.g)?;
    Ok(field)
}

/// What a run asks of the mesh, before any backend reads it: its named
/// regions, threshold criteria and hydro target levels composed into one
/// cell-width field on the h-field raster, and what the thresholds read.
///
/// Every raster route starts here. The h-field backends take it over a
/// mother, grade the domain's edge and quantize it to levels
/// ([`compose_levelled_hfield`]); CMRC quantizes it itself and raises what
/// its certificate needs (`certified_requirement_plan`). They differ in what
/// they make of the requirement, not in what the requirement is.
pub struct ComposedRequirement {
    pub field: HField,
    /// The threshold audit: what each criterion read and asked, per level.
    pub threshold_report: serde_json::Value,
}

/// Compose a run's requirement: regions and thresholds at `base_m`, hydro
/// target levels counted from `hydro_base_m` (the mother's cell size over a
/// mother; `base_m` otherwise).
#[allow(clippy::too_many_arguments)]
pub fn compose_requirement(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: &EarthmeshConfig,
    base_m: f64,
    options: &HfieldRefineOptions,
    threshold_level: usize,
    domain: Option<&GridRegion>,
    hydro_base_m: f64,
) -> io::Result<ComposedRequirement> {
    let (mut field, threshold_report) = build_composed_hfield_with_report(
        regions,
        refine,
        mesh_type,
        Some(config),
        base_m,
        options,
        threshold_level,
        domain,
    )?;
    let hydro_cap = if config.refine_backend.trim().eq_ignore_ascii_case("cvsm") {
        options.max_level.unwrap_or(20).clamp(1, 20) as u8
    } else {
        5
    };
    crate::hydro_refinement_adapter::apply_hydro_target_to_field_with_cap(
        &mut field,
        options,
        hydro_base_m,
        domain,
        hydro_cap,
    )?;
    Ok(ComposedRequirement {
        field,
        threshold_report,
    })
}

/// [`compose_spherical_hfield`] over a mother of cell size `mother_m`: the
/// field outside the domain is the mother's, and hydro target levels count
/// from it. With `mother_m == base_m` the two are the same. `transition_rows`
/// is what the refining backend needs inside each level's band, as in
/// [`compose_levelled_hfield`].
#[allow(clippy::too_many_arguments)]
fn compose_spherical_hfield_over_mother(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: &EarthmeshConfig,
    base_m: f64,
    options: &HfieldRefineOptions,
    threshold_level: usize,
    domain: Option<&GridRegion>,
    mother_m: f64,
    transition_rows: Option<f64>,
) -> io::Result<HField> {
    let mut field = compose_requirement(
        regions,
        refine,
        mesh_type,
        config,
        base_m,
        options,
        threshold_level,
        domain,
        mother_m,
    )?
    .field;
    let Some(domain) = domain else {
        return Ok(field);
    };
    let inside = HfieldDomainMask::new(field.nlon(), field.nlat(), domain);
    for j in 0..field.nlat() {
        for i in 0..field.nlon() {
            if !inside.is_active(i, j) {
                field.set(i, j, mother_m)?;
            }
        }
    }
    field.limit_gradient(options.g)?;
    if let (true, Some(rows)) = (mother_m > base_m, transition_rows) {
        // The domain's own skirt, graded more gently than the demands inside
        // it. Each level's band around the next finer one is `1 / g` of that
        // level's cells wide, and a backend whose transition takes rows of the
        // finer level needs them to fit in it: at g = 0.2 a 1 km Heihe run on
        // Method-C from a 5-level mother failed with a level-5 transition
        // crossing its parent; at 0.1 it built in 116 s. A separate field, so
        // the demands inside keep their own gradation.
        let skirt_g = options.g.min(1.0 / (rows + 3.0));
        let mut skirt = HField::uniform(field.nlon(), field.nlat(), mother_m)?;
        for j in 0..field.nlat() {
            for i in 0..field.nlon() {
                if inside.is_active(i, j) {
                    skirt.set(i, j, base_m)?;
                }
            }
        }
        skirt.limit_gradient(skirt_g)?;
        field.min_with_field(&skirt)?;
    }
    Ok(field)
}

pub use earthmesh_refine::hfield::LevelledHfield;

/// Compose the h-field a spherical run refines to, with its levels.
///
/// `mother_m` is the cell size of the mesh being refined. Regions and
/// thresholds count their levels from the requested resolution, which is
/// `mother_levels` halvings below the mother (or `options.base_m`, when set).
/// With `mother_levels` > 0 the domain itself is a demand: inside it at least
/// the requested size, outside it the mother's, graded by `options.g` outward
/// so the transition falls outside the domain. Levels then count from the
/// mother, `mother_levels` deeper, capped at 5. Hydro target levels count from
/// the mother too: the only such targets a regional mother meets are
/// AutoRefine's repairs, read off the refined mesh's own cell levels.
///
/// `transition_rows` is what the refining backend's transition takes, in rows
/// of the finer level -- Method-C's `max_mrows`. Over a mother, the domain's
/// skirt is graded gently enough for that many rows to fit in each level's
/// band. `None` for a backend that closes its own transitions: its skirt is
/// graded by `options.g` like the rest of the field.
#[allow(clippy::too_many_arguments)]
pub fn compose_levelled_hfield(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: &EarthmeshConfig,
    mother_m: f64,
    options: &HfieldRefineOptions,
    run_max_level: usize,
    max_cal_level: usize,
    domain: Option<&GridRegion>,
    transition_rows: Option<f64>,
) -> io::Result<LevelledHfield> {
    let mother_levels = usize::from(config.regional_mother_levels);
    if mother_levels > 0 && domain.is_none() {
        return Err(invalid(
            "NL%regional_mother_levels refines a domain; this run has none".to_string(),
        ));
    }
    let scale = f64::from(1u32 << mother_levels);
    let base_m = options.base_m.unwrap_or(mother_m / scale);
    let field_max_level = options.max_level.unwrap_or(run_max_level).clamp(1, 20);
    let field = compose_spherical_hfield_over_mother(
        regions,
        refine,
        mesh_type,
        config,
        base_m,
        options,
        max_cal_level.clamp(1, field_max_level),
        domain,
        base_m * scale,
        transition_rows,
    )?;
    Ok(LevelledHfield {
        field,
        level_base_m: base_m * scale,
        max_level: (field_max_level + mother_levels).min(20),
    })
}

pub fn build_composed_hfield(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: Option<&EarthmeshConfig>,
    base_m: f64,
    options: &HfieldRefineOptions,
    threshold_level: usize,
    domain: Option<&GridRegion>,
) -> io::Result<HField> {
    build_composed_hfield_with_report(
        regions,
        refine,
        mesh_type,
        config,
        base_m,
        options,
        threshold_level,
        domain,
    )
    .map(|(field, _)| field)
}

pub fn build_composed_hfield_with_report(
    regions: &[RefinementRegion],
    refine: &RefineConfig,
    mesh_type: &str,
    config: Option<&EarthmeshConfig>,
    base_m: f64,
    options: &HfieldRefineOptions,
    threshold_level: usize,
    domain: Option<&GridRegion>,
) -> io::Result<(HField, serde_json::Value)> {
    let mut audit = ThresholdAudit::new(options.nlon * options.nlat);
    let mut phase_started = std::time::Instant::now();
    let output_domain = domain;
    let domain =
        output_domain.map(|domain| HfieldDomainMask::new(options.nlon, options.nlat, domain));
    let mut field = build_hfield_from_regions_in_domain(
        regions,
        base_m,
        options.g,
        options.nlon,
        options.nlat,
        domain.as_ref(),
    )?;
    record_hfield_phase("regions", &mut phase_started);
    if refine.refine_cal {
        const MAX_LEVEL: usize = crate::refinement_demand::threshold_support::MAX_THRESHOLD_LEVEL;
        if has_threshold_hfield_sources(refine, mesh_type) {
            if !(1..=MAX_LEVEL).contains(&threshold_level) {
                return Err(invalid(format!(
                    "threshold_level must be in 1..={MAX_LEVEL} when thresholds are enabled, got {threshold_level}"
                )));
            }
            if let Some(max_level) = options.max_level {
                if !(1..=MAX_LEVEL).contains(&max_level) {
                    return Err(invalid(format!(
                        "hfield_max_level must be in 1..={MAX_LEVEL} when thresholds are enabled, got {max_level}"
                    )));
                }
            }
        }
        let outer_cap = options.max_level.unwrap_or(MAX_LEVEL).min(threshold_level);
        let threshold_cap = threshold_level_cap(refine, mesh_type, outer_cap)?;
        let landtype_file = config.and_then(|config| {
            crate::landtype_file_is_real(&config.landtype_file)
                .then(|| Path::new(config.landtype_file.trim()))
        });
        let mut applied = 0usize;
        for level in 1..=threshold_cap {
            let parent_m = base_m / 2f64.powi((level - 1) as i32);
            let support = match evaluate_threshold_support(
                refine,
                mesh_type,
                landtype_file,
                parent_m,
                output_domain,
            ) {
                Ok(support) => support,
                Err(err)
                    if level > 1
                        && err
                            .to_string()
                            .contains("finer than the support lattice allows") =>
                {
                    eprintln!(
                        "earthmesh_cli: warning: stopping threshold evaluation before level {level}: {err}"
                    );
                    break;
                }
                Err(err) => return Err(err),
            };
            let mut level_any_hit = false;
            for criterion in &support.criteria {
                let active = support.project_hfield(&criterion.hits, options.nlon, options.nlat)?;
                if active.iter().any(|hit| *hit) {
                    level_any_hit = true;
                    min_with_bool_matrix(
                        &mut field,
                        &active,
                        base_m / 2f64.powi(level as i32),
                        None,
                    );
                }
                audit.record_support(
                    &field,
                    level,
                    &criterion.id,
                    &active,
                    support.criterion_report(criterion),
                );
                applied += 1;
            }
            record_hfield_phase("threshold_support", &mut phase_started);
            if level > 1 && !level_any_hit {
                break;
            }
        }
        if applied > 0 {
            field.limit_gradient(options.g)?;
        }
    }
    record_hfield_phase("landtype_thresholds", &mut phase_started);
    let mut histogram = std::collections::BTreeMap::new();
    for level in audit.raw_levels {
        *histogram.entry(level).or_insert(0usize) += 1;
    }
    let report = serde_json::json!({
        "scope": "threshold_only_before_gradient",
        "counts_are_diagnostic_only": true,
        "raster_grid": { "nlon": options.nlon, "nlat": options.nlat },
        "criteria": audit.criteria,
        "raw_threshold_histogram": histogram,
        "limitations": "Not v2 current-cell support, not final mesh counts; excludes named/hydro sources. Existing effective raster remains hard."
    });
    Ok((field, report))
}

/// Keep refinement sources local to the requested output domain while leaving
/// the Method-C transition apron free to extend into the surrounding parent
/// mesh. Regional outputs discard that surrounding mesh after refinement, so
/// refining unrelated global threshold features is both wasteful and unsafe.
pub fn constrain_hfield_to_domain(
    field: &mut HField,
    domain: Option<&GridRegion>,
    base_m: f64,
    g: f64,
) -> io::Result<()> {
    let Some(domain) = domain else {
        return Ok(());
    };
    let domain = HfieldDomainMask::new(field.nlon(), field.nlat(), domain);
    for j in 0..field.nlat() {
        for i in 0..field.nlon() {
            if !domain.is_active(i, j) {
                field.set(i, j, base_m)?;
            }
        }
    }
    field.limit_gradient(g)?;
    Ok(())
}

#[derive(Clone, Debug)]
pub struct ThresholdStats {
    pub samples: Vec<usize>,
    pub mean: Vec<f64>,
    pub stddev: Vec<f64>,
}

// Last key component: whether empty-bin nearest means were materialized.
// Full entries can serve std; std-only entries must never serve mean.
#[cfg(test)]
type ThresholdStatsCache = HashMap<(String, String, bool), ThresholdStats>;

#[cfg(test)]
fn read_threshold_stats_on_hfield_masked(
    file: &netcdf::File,
    name: &str,
    field: &HField,
    landtype_mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
) -> io::Result<ThresholdStats> {
    read_threshold_stats_on_hfield_for_criteria(file, name, field, landtype_mask, domain, true)
}

#[cfg(test)]
fn read_threshold_stats_on_hfield_for_criteria(
    file: &netcdf::File,
    name: &str,
    field: &HField,
    landtype_mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
    nearest_mean: bool,
) -> io::Result<ThresholdStats> {
    read_threshold_stats_on_hfield_for_criteria_with_options(
        file,
        name,
        field,
        landtype_mask,
        domain,
        nearest_mean,
        0.0,
        false,
    )
}

pub fn read_numeric_support(
    file: &netcdf::File,
    name: &str,
    grid: &impl Lattice,
    mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
    longitude_shift: f64,
) -> io::Result<ThresholdStats> {
    read_threshold_stats_on_hfield_for_criteria_with_options(
        file,
        name,
        grid,
        mask,
        domain,
        false,
        longitude_shift,
        true,
    )
}

fn read_threshold_stats_on_hfield_for_criteria_with_options(
    file: &netcdf::File,
    name: &str,
    field: &impl Lattice,
    landtype_mask: Option<&LandtypeMaskSource>,
    domain: Option<&HfieldDomainMask>,
    nearest_mean: bool,
    longitude_shift: f64,
    strict_layout: bool,
) -> io::Result<ThresholdStats> {
    let mut stats_started = std::time::Instant::now();
    let variable = file.variable(name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing {name} variable"),
        )
    })?;
    let missing = numeric_missing_values(&variable)?;
    let packing = NetcdfPacking::from_variable(&variable)?;
    let dims = variable.dimensions();
    if dims.len() != 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} must be 2-D"),
        ));
    }
    let names = dims
        .iter()
        .map(|dimension| dimension.name().to_ascii_lowercase())
        .collect::<Vec<_>>();
    let lengths = dims
        .iter()
        .map(|dimension| dimension.len())
        .collect::<Vec<_>>();
    let lat_lon = is_lat_dim(&names[0]) && is_lon_dim(&names[1]);
    let lon_lat = is_lon_dim(&names[0]) && is_lat_dim(&names[1]);
    if !lat_lon && !lon_lat {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} dimensions {names:?} must identify longitude and latitude axes"),
        ));
    }
    let (src_nlon, src_nlat, latitude_order, longitudes) = if strict_layout {
        strict_threshold_layout(file, dims, lat_lon)?
    } else {
        let (src_nlon, src_nlat) = if lat_lon {
            (lengths[1], lengths[0])
        } else {
            (lengths[0], lengths[1])
        };
        if src_nlon == 0 || src_nlat == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{name} dimensions must be non-empty"),
            ));
        }
        let latitude_order =
            threshold_latitude_order(file, &dims[usize::from(!lat_lon)].name(), src_nlat)?;
        let longitudes =
            threshold_longitude_coordinates(file, &dims[usize::from(lat_lon)].name(), src_nlon)?;
        (src_nlon, src_nlat, latitude_order, longitudes)
    };
    let (active_lon, active_lat) = active_hfield_axes(field, domain);
    let len = domain.map_or(field.nlon() * field.nlat(), |domain| domain.window.len());
    if !active_lon.iter().any(|active| *active) || !active_lat.iter().any(|active| *active) {
        return Ok(ThresholdStats {
            samples: vec![0; len],
            mean: vec![0.0; len],
            stddev: vec![0.0; len],
        });
    }
    let (_, _, lat_start, lat_count) =
        active_source_latitude_window(field, &active_lat, src_nlat, latitude_order)?;
    let active_local_lat = (0..lat_count)
        .filter_map(|local_file_j| {
            let file_j = lat_start + local_file_j;
            let src_j = canonical_latitude_index(latitude_order, file_j, src_nlat);
            let (_, field_j) = landtype_hfield_indices(0.0, src_j, src_nlat, field);
            active_lat[field_j].then_some((local_file_j, src_j, field_j))
        })
        .collect::<Vec<_>>();
    let mask_file = landtype_mask
        .map(|mask| crate::open_netcdf(&mask.path).map_err(crate::netcdf_to_io_error))
        .transpose()?;
    let mask_variable = mask_file
        .as_ref()
        .map(|mask_file| {
            mask_file
                .variable("landtype")
                .ok_or_else(|| invalid("missing landtype variable".to_string()))
        })
        .transpose()?;
    // The mask's latitude rows under file rows first..=last of the source.
    let mask_lat_window = |first: usize, last: usize| {
        landtype_mask.map(|mask| {
            let canonical =
                |file_j: usize| canonical_latitude_index(latitude_order, file_j, src_nlat);
            let (lo, hi) = (
                canonical(first).min(canonical(last)),
                canonical(first).max(canonical(last)),
            );
            let mask_canonical_start = scaled_source_index(lo, src_nlat, mask.nlat);
            let mask_canonical_end = scaled_source_index(hi, src_nlat, mask.nlat);
            let mask_lat_count = mask_canonical_end - mask_canonical_start + 1;
            let mask_lat_start = match mask.latitude_order {
                LatitudeOrder::NorthToSouth => mask_canonical_start,
                LatitudeOrder::SouthToNorth => mask.nlat - 1 - mask_canonical_end,
            };
            (mask_lat_start, mask_lat_count)
        })
    };

    let mut count = vec![0usize; len];
    let mut skipped = 0usize;
    let mut sum = vec![0.0; len];
    let mut sumsq = vec![0.0; len];
    // A contiguous latitude-major variable is read in bands of whole rows,
    // which on disk is one sequential read per band: stripes of longitude
    // over every row cost a seek per row, and the global DEM read at 9 MB/s
    // from a disk that streams 41. Anything else keeps one band, the window.
    let whole_rows = lat_lon && netcdf_is_contiguous(&variable);
    let (tile_lon, band_rows) = if whole_rows {
        let rows = (CONTIGUOUS_STRIPE_BYTES / (src_nlon * 8)).max(1);
        #[cfg(test)]
        let rows = TEST_BAND_ROWS.with(|cell| cell.get()).unwrap_or(rows);
        (src_nlon, rows)
    } else {
        (
            netcdf_longitude_tile_size(&variable, lat_lon, src_nlon, 128, lat_count),
            lat_count,
        )
    };
    for band_start in (0..lat_count).step_by(band_rows) {
        let band_count = band_rows.min(lat_count - band_start);
        let band_lat = active_local_lat
            .iter()
            .filter(|(local_file_j, _, _)| {
                (band_start..band_start + band_count).contains(local_file_j)
            })
            .map(|&(local_file_j, src_j, field_j)| (local_file_j - band_start, src_j, field_j))
            .collect::<Vec<_>>();
        if band_lat.is_empty() {
            continue;
        }
        let band_file_start = lat_start + band_start;
        let band_mask_window = mask_lat_window(band_file_start, band_file_start + band_count - 1);
        for lon_start in (0..src_nlon).step_by(tile_lon) {
            let lon_count = tile_lon.min(src_nlon - lon_start);
            let active_local_lon = (0..lon_count)
                .filter_map(|local_i| {
                    let src_i = lon_start + local_i;
                    let lon = source_longitude(src_i, src_nlon, longitudes.as_deref());
                    let (field_i, _) =
                        support_hfield_indices(lon, 0, src_nlat, field, longitude_shift);
                    active_lon[field_i].then_some((local_i, src_i, field_i))
                })
                .collect::<Vec<_>>();
            if active_local_lon.is_empty() {
                continue;
            }
            let raw = threshold_tile(
                &variable,
                lat_lon,
                lon_start,
                lon_count,
                band_file_start,
                band_count,
                name,
            )?;
            crate::require_len(name, raw.len(), lon_count * band_count)?;
            let mask_window = if let (Some(mask), Some(mask_variable)) =
                (landtype_mask, mask_variable.as_ref())
            {
                let indices = (0..lon_count)
                    .map(|local_i| {
                        let lon =
                            source_longitude(lon_start + local_i, src_nlon, longitudes.as_deref());
                        nearest_longitude_index(lon, mask.nlon, mask.longitudes.as_deref())
                    })
                    .collect::<Vec<_>>();
                let min_i = *indices.iter().min().expect("non-empty threshold tile");
                let max_i = *indices.iter().max().expect("non-empty threshold tile");
                let ranges = if max_i - min_i <= mask.nlon / 2 {
                    vec![(min_i, max_i - min_i + 1)]
                } else {
                    let low_max = *indices
                        .iter()
                        .filter(|index| **index < mask.nlon / 2)
                        .max()
                        .expect("wrapped mask tile has low indices");
                    let high_min = *indices
                        .iter()
                        .filter(|index| **index >= mask.nlon / 2)
                        .min()
                        .expect("wrapped mask tile has high indices");
                    vec![(0, low_max + 1), (high_min, mask.nlon - high_min)]
                };
                let mut windows = Vec::with_capacity(ranges.len());
                let (mask_lat_start, mask_lat_count) =
                    band_mask_window.expect("mask latitude window exists");
                for (start, count) in ranges {
                    windows.push((
                        start,
                        count,
                        landtype_tile(
                            mask_variable,
                            mask.lat_lon,
                            start,
                            count,
                            mask_lat_start,
                            mask_lat_count,
                        )?,
                    ));
                }
                Some((indices, windows, mask_lat_start, mask_lat_count))
            } else {
                None
            };

            for &(local_i, _src_i, field_i) in &active_local_lon {
                for &(local_file_j, src_j, field_j) in &band_lat {
                    if domain.is_some_and(|domain| !domain.is_active(field_i, field_j)) {
                        continue;
                    }
                    if let (
                        Some(mask),
                        Some((mask_indices, windows, mask_lat_start, mask_lat_count)),
                    ) = (landtype_mask, mask_window.as_ref())
                    {
                        let mask_i = mask_indices[local_i];
                        let mask_j = scaled_source_index(src_j, src_nlat, mask.nlat);
                        let file_mask_j =
                            file_latitude_index(mask.latitude_order, mask_j, mask.nlat);
                        let (first_i, mask_nlon, values) = windows
                            .iter()
                            .find(|(first_i, mask_nlon, _)| {
                                (*first_i..*first_i + *mask_nlon).contains(&mask_i)
                            })
                            .expect("mask longitude index belongs to a loaded window");
                        let local_mask_i = mask_i - *first_i;
                        let local_file_mask_j = file_mask_j - *mask_lat_start;
                        let mask_index = if mask.lat_lon {
                            local_file_mask_j * *mask_nlon + local_mask_i
                        } else {
                            local_mask_i * *mask_lat_count + local_file_mask_j
                        };
                        if mask.excludes(values[mask_index]) {
                            continue;
                        }
                    }
                    let raw_index = if lat_lon {
                        local_file_j * lon_count + local_i
                    } else {
                        local_i * band_count + local_file_j
                    };
                    let out = cell_index(domain, field.nlat(), field_i, field_j);
                    let raw_value = raw[raw_index];
                    if is_fill_threshold_value(name, raw_value, &missing)? {
                        skipped += 1;
                        continue;
                    }
                    let value = packing.unpack(raw_value);
                    count[out] += 1;
                    sum[out] += value;
                    sumsq[out] += value * value;
                }
            }
        }
    }

    let mut mean = vec![0.0; len];
    let mut stddev = vec![0.0; len];
    for out in 0..len {
        if count[out] > 0 {
            if strict_layout && (!sum[out].is_finite() || !sumsq[out].is_finite()) {
                return Err(invalid(format!(
                    "{name} support statistics overflowed while accumulating original source samples"
                )));
            }
            mean[out] = sum[out] / count[out] as f64;
            let variance = sumsq[out] / count[out] as f64 - mean[out] * mean[out];
            if strict_layout && (!mean[out].is_finite() || !variance.is_finite()) {
                return Err(invalid(format!(
                    "{name} support statistics overflowed while computing mean/stddev"
                )));
            }
            stddev[out] = variance.max(0.0).sqrt();
        }
    }

    report_skipped_threshold_values(name, skipped, count.iter().sum())?;
    record_hfield_phase("threshold_stats_scan", &mut stats_started);
    // Empty-bin nearest values contribute only to mean, never population std.
    // Do not reopen full global columns for a statistic the caller does not use.
    // All consumed source tiles still pass the same missing/non-finite checks.
    if !nearest_mean {
        record_hfield_phase("threshold_stats_fallback_skipped", &mut stats_started);
        return Ok(ThresholdStats {
            samples: count,
            mean,
            stddev,
        });
    }

    // Preserve the dense compatibility behavior when the HField is finer than
    // the threshold raster: empty bins inherit their nearest source value.
    let mut nearest_by_i = std::collections::BTreeMap::<usize, Vec<(usize, usize)>>::new();
    for i in 0..field.nlon() {
        let src_i = nearest_longitude_index(field.lon_center(i), src_nlon, longitudes.as_deref());
        for j in 0..field.nlat() {
            if domain.is_some_and(|domain| !domain.is_active(i, j)) {
                continue;
            }
            let out = cell_index(domain, field.nlat(), i, j);
            if count[out] == 0 {
                let src_j = scaled_hfield_center_index(field.lat_center(j), src_nlat, false);
                nearest_by_i.entry(src_i).or_default().push((src_j, out));
            }
        }
    }
    for (src_i, targets) in nearest_by_i {
        let row = threshold_tile(&variable, lat_lon, src_i, 1, 0, src_nlat, name)?;
        let mask_row =
            if let (Some(mask), Some(mask_variable)) = (landtype_mask, mask_variable.as_ref()) {
                let lon = source_longitude(src_i, src_nlon, longitudes.as_deref());
                let mask_i = nearest_longitude_index(lon, mask.nlon, mask.longitudes.as_deref());
                Some(landtype_tile(
                    mask_variable,
                    mask.lat_lon,
                    mask_i,
                    1,
                    0,
                    mask.nlat,
                )?)
            } else {
                None
            };
        for (src_j, out) in targets {
            if let (Some(mask), Some(mask_row)) = (landtype_mask, mask_row.as_ref()) {
                let mask_j = scaled_source_index(src_j, src_nlat, mask.nlat);
                let file_mask_j = file_latitude_index(mask.latitude_order, mask_j, mask.nlat);
                if mask.excludes(mask_row[file_mask_j]) {
                    continue;
                }
            }
            let file_j = match latitude_order {
                LatitudeOrder::NorthToSouth => src_j,
                LatitudeOrder::SouthToNorth => src_nlat - 1 - src_j,
            };
            if !is_fill_threshold_value(name, row[file_j], &missing)? {
                mean[out] = packing.unpack(row[file_j]);
            }
        }
    }

    record_hfield_phase("threshold_stats_fallback", &mut stats_started);
    Ok(ThresholdStats {
        samples: count,
        mean,
        stddev,
    })
}

fn threshold_tile(
    variable: &netcdf::Variable<'_>,
    lat_lon: bool,
    lon_start: usize,
    lon_count: usize,
    lat_start: usize,
    lat_count: usize,
    name: &str,
) -> io::Result<Vec<f64>> {
    let extent = if lat_lon {
        (
            lat_start..lat_start + lat_count,
            lon_start..lon_start + lon_count,
        )
    } else {
        (
            lon_start..lon_start + lon_count,
            lat_start..lat_start + lat_count,
        )
    };
    let values = if let Ok(values) = variable.get_values::<f64, _>(extent.clone()) {
        values
    } else if let Ok(values) = variable.get_values::<f32, _>(extent) {
        values.into_iter().map(f64::from).collect()
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} variable must be readable as f64 or f32"),
        ));
    };
    Ok(values)
}

/// Whether a source value is the source's fill (or declared missing) value:
/// the source saying "no data here", which a statistic leaves out. A value
/// that is not a number at all is corruption, and an error.
fn is_fill_threshold_value(name: &str, value: f64, missing: &[f64]) -> io::Result<bool> {
    if !value.is_finite() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{name} has a missing/non-finite value {value} where a statistic reads it"),
        ));
    }
    Ok(missing.contains(&value))
}

/// Fill values among the cells a statistic would use are left out of it and
/// said out loud; a domain with no data at all refuses the source.
///
/// Soil rasters fill the ocean with -1e36, and a whole-tile check refused
/// every such source outright. Only a land mesh's mask leaves the ocean out;
/// for other meshes, or without a land type source, the fill can be most of
/// what is read over a global or coastal domain. Only a source with nothing
/// in the domain is the wrong source.
fn report_skipped_threshold_values(name: &str, skipped: usize, used: usize) -> io::Result<()> {
    if skipped == 0 {
        return Ok(());
    }
    if used == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{name}: {skipped} of {} cells the domain and land mask keep carry the source's \
                 fill (missing/non-finite) value; the source does not cover this domain",
                skipped + used
            ),
        ));
    }
    eprintln!(
        "earthmesh_cli: warning: {name}: {skipped} of {} cells the domain and land mask keep \
         carry the source's fill value and were left out of the statistics",
        skipped + used
    );
    Ok(())
}

fn scaled_source_index(index: usize, source_len: usize, target_len: usize) -> usize {
    (((index as u128 * 2 + 1) * target_len as u128) / (source_len as u128 * 2))
        .min((target_len - 1) as u128) as usize
}

fn scaled_hfield_center_index(value: f64, source_len: usize, longitude: bool) -> usize {
    let fraction = if longitude {
        (earthmesh_hfield::wrap_lon_degrees(value) + 180.0) / 360.0
    } else {
        (90.0 - value) / 180.0
    };
    (fraction * source_len as f64)
        .floor()
        .clamp(0.0, (source_len - 1) as f64) as usize
}

#[cfg(test)]
fn threshold_stats_on_hfield_from_source(
    source: &[f64],
    src_nlon: usize,
    src_nlat: usize,
    field: &HField,
) -> ThresholdStats {
    threshold_stats_on_hfield_from_source_masked(source, src_nlon, src_nlat, field, None)
}

#[cfg(test)]
fn threshold_stats_on_hfield_from_source_masked(
    source: &[f64],
    src_nlon: usize,
    src_nlat: usize,
    field: &HField,
    landtype_mask: Option<&(Vec<Vec<i32>>, i32)>,
) -> ThresholdStats {
    let mut count = vec![0usize; field.nlon() * field.nlat()];
    let mut sum = vec![0.0; field.nlon() * field.nlat()];
    let mut sumsq = vec![0.0; field.nlon() * field.nlat()];
    for src_i in 0..src_nlon {
        let lon = -180.0 + (src_i as f64 + 0.5) * 360.0 / src_nlon as f64;
        let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * field.nlon() as f64)
            .floor()
            .clamp(0.0, (field.nlon() - 1) as f64) as usize;
        for src_j in 0..src_nlat {
            let lat = 90.0 - (src_j as f64 + 0.5) * 180.0 / src_nlat as f64;
            if threshold_landtype_is_maxlc(lon, lat, landtype_mask) {
                continue;
            }
            let j = (((lat + 90.0) / 180.0) * field.nlat() as f64)
                .floor()
                .clamp(0.0, (field.nlat() - 1) as f64) as usize;
            let out = i * field.nlat() + j;
            let value = source[src_i * src_nlat + src_j];
            count[out] += 1;
            sum[out] += value;
            sumsq[out] += value * value;
        }
    }

    let mut mean = vec![0.0; field.nlon() * field.nlat()];
    let mut stddev = vec![0.0; field.nlon() * field.nlat()];
    for i in 0..field.nlon() {
        for j in 0..field.nlat() {
            let out = i * field.nlat() + j;
            if count[out] > 0 {
                mean[out] = sum[out] / count[out] as f64;
                let variance = (sumsq[out] / count[out] as f64) - mean[out] * mean[out];
                stddev[out] = variance.max(0.0).sqrt();
            }
        }
    }

    // If the hfield is finer than the source, empty cells inherit nearest-source
    // mean and std=0. No new dependency, and no silent shape requirement.
    for i in 0..field.nlon() {
        let src_i = (((earthmesh_hfield::wrap_lon_degrees(field.lon_center(i)) + 180.0) / 360.0)
            * src_nlon as f64)
            .floor()
            .clamp(0.0, (src_nlon - 1) as f64) as usize;
        for j in 0..field.nlat() {
            let out = i * field.nlat() + j;
            if count[out] > 0 {
                continue;
            }
            let src_j = (((field.lat_center(j) + 90.0) / 180.0) * src_nlat as f64)
                .floor()
                .clamp(0.0, (src_nlat - 1) as f64) as usize;
            mean[out] = source[src_i * src_nlat + src_j];
        }
    }

    ThresholdStats {
        samples: count,
        mean,
        stddev,
    }
}

#[cfg(test)]
fn threshold_landtype_is_maxlc(
    lon: f64,
    lat: f64,
    landtype_mask: Option<&(Vec<Vec<i32>>, i32)>,
) -> bool {
    let Some((landtypes, maxlc)) = landtype_mask else {
        return false;
    };
    let Some(nlon) = landtypes.len().checked_sub(1) else {
        return false;
    };
    let Some(nlat) = landtypes.get(1).and_then(|row| row.len().checked_sub(1)) else {
        return false;
    };
    if nlon == 0 || nlat == 0 {
        return false;
    }
    let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * nlon as f64)
        .floor()
        .clamp(0.0, (nlon - 1) as f64) as usize
        + 1;
    let j = (((90.0 - lat) / 180.0) * nlat as f64)
        .floor()
        .clamp(0.0, (nlat - 1) as f64) as usize
        + 1;
    landtypes.get(i).and_then(|row| row.get(j)).copied() == Some(*maxlc)
}

fn is_lon_dim(name: &str) -> bool {
    is_axis_dim(name, &["lon", "longitude", "nlon"], "x")
}

fn is_lat_dim(name: &str) -> bool {
    is_axis_dim(name, &["lat", "latitude", "nlat"], "y")
}

fn is_axis_dim(name: &str, aliases: &[&str], short_axis: &str) -> bool {
    let normalized = name.to_ascii_lowercase();
    if normalized == short_axis || aliases.contains(&normalized.as_str()) {
        return true;
    }
    normalized
        .split(|ch: char| !ch.is_ascii_alphanumeric())
        .any(|token| aliases.contains(&token))
}

#[cfg(test)]
fn min_with_threshold_matrix(
    field: &mut HField,
    values: &[f64],
    threshold: f64,
    h_inside: f64,
    domain: Option<&HfieldDomainMask>,
) {
    let nlon = field.nlon();
    let nlat = field.nlat();
    field.min_with_fn(|lon, lat| {
        let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * nlon as f64)
            .floor()
            .clamp(0.0, (nlon - 1) as f64) as usize;
        let j = (((lat + 90.0) / 180.0) * nlat as f64)
            .floor()
            .clamp(0.0, (nlat - 1) as f64) as usize;
        if domain.is_none_or(|domain| domain.contains(lon, lat)) && values[i * nlat + j] > threshold
        {
            h_inside
        } else {
            f64::INFINITY
        }
    });
}

fn min_with_bool_matrix(
    field: &mut HField,
    active: &[bool],
    h_inside: f64,
    domain: Option<&HfieldDomainMask>,
) {
    let nlon = field.nlon();
    let nlat = field.nlat();
    field.min_with_fn(|lon, lat| {
        let i = (((earthmesh_hfield::wrap_lon_degrees(lon) + 180.0) / 360.0) * nlon as f64)
            .floor()
            .clamp(0.0, (nlon - 1) as f64) as usize;
        let j = (((lat + 90.0) / 180.0) * nlat as f64)
            .floor()
            .clamp(0.0, (nlat - 1) as f64) as usize;
        if domain.is_none_or(|domain| domain.contains(lon, lat)) && active[i * nlat + j] {
            h_inside
        } else {
            f64::INFINITY
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn four_by_two_parent_m() -> f64 {
        std::f64::consts::PI * earthmesh_core::EARTH_RADIUS_METERS / 2.0
    }

    #[test]
    fn threshold_contract_reports_parent_support_floor_and_clipped_blocks() {
        let meters_per_degree = std::f64::consts::PI * earthmesh_core::EARTH_RADIUS_METERS / 180.0;
        for (nlon, nlat, parent_degrees, levels) in [(720, 360, 0.5, 2), (10, 4, 135.0, 1)] {
            let base_m = parent_degrees * meters_per_degree;
            let mut field = HField::uniform(nlon, nlat, base_m).unwrap();
            let mut bins = LandtypeBinStats::new(&field, None);
            bins.record(0, 1).unwrap();
            bins.record(0, 2).unwrap();
            let mut audit = ThresholdAudit::new(nlon * nlat);
            apply_cell_content_threshold(
                &mut field,
                &bins,
                base_m,
                levels,
                None,
                "num_landtypes",
                Some(&mut audit),
                |stats| stats.distinct > 1,
            );
            assert_eq!(audit.criteria.len(), levels);
            let support = &audit.criteria[0]["support"];
            assert_eq!(
                support["kind"],
                "nominal_grid_aligned_hfield_bins_not_mesh_cells"
            );
            assert_eq!(support["requested_parent_below_latitude_bin"], false);
            assert_eq!(
                support["same_block_as_previous_level"],
                serde_json::Value::Null
            );
            if nlon == 720 {
                assert_eq!(hfield_cells_for_meters(&field, base_m), 1);
                assert_eq!(hfield_cells_for_meters(&field, base_m / 2.0), 1);
                assert_eq!(
                    audit.criteria[1]["support"]["requested_parent_below_latitude_bin"],
                    true
                );
                assert_eq!(
                    audit.criteria[1]["support"]["same_block_as_previous_level"],
                    true
                );
                assert_eq!(
                    support["latitude_span_degrees"],
                    serde_json::json!([0.5, 0.5])
                );
                assert_eq!(
                    audit.criteria[1]["support"]["latitude_span_degrees"],
                    support["latitude_span_degrees"]
                );
                assert_eq!(
                    field.get(0, 0),
                    base_m / 4.0,
                    "diagnosis must not cancel existing hard demand"
                );
            } else {
                // Three-bin blocks in a non-square raster, with one-bin tails.
                assert_eq!(
                    support["longitude_span_degrees"],
                    serde_json::json!([36.0, 108.0])
                );
                assert_eq!(
                    support["latitude_span_degrees"],
                    serde_json::json!([45.0, 135.0])
                );
            }
        }
    }

    #[test]
    fn f32_cell_centre_coordinates_are_regular_and_a_misplaced_one_is_not() {
        // Soil rasters store 30-arcsecond centres as f32, a few 1e-6 degrees
        // off; the old 1e-8 tolerance refused them. A centre moved by a tenth
        // of a cell is still refused.
        let (nlon, nlat) = (4320usize, 2160usize);
        let write = |name: &str, shift: f32| {
            let path = std::env::temp_dir().join(format!(
                "earthmesh_f32_coords_{name}_{}.nc",
                std::process::id()
            ));
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", nlon).unwrap();
            file.add_dimension("latitude", nlat).unwrap();
            let lon: Vec<f32> = (0..nlon)
                .map(|i| (-180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64) as f32)
                .collect();
            let mut lat: Vec<f32> = (0..nlat)
                .map(|j| (90.0 - (j as f64 + 0.5) * 180.0 / nlat as f64) as f32)
                .collect();
            lat[7] += shift;
            file.add_variable::<f32>("longitude", &["longitude"])
                .unwrap()
                .put_values(&lon, ..)
                .unwrap();
            file.add_variable::<f32>("latitude", &["latitude"])
                .unwrap()
                .put_values(&lat, ..)
                .unwrap();
            drop(file);
            path
        };
        let regular = write("regular", 0.0);
        let file = crate::open_netcdf(&regular).unwrap();
        assert_eq!(
            validate_regular_global_latitudes(&file, "latitude", nlat).unwrap(),
            LatitudeOrder::NorthToSouth
        );
        assert!(validate_regular_global_longitudes(&file, "longitude", nlon)
            .unwrap()
            .is_some());
        drop(file);
        let misplaced = write("misplaced", 0.1 * 180.0 / nlat as f32);
        let file = crate::open_netcdf(&misplaced).unwrap();
        assert!(validate_regular_global_latitudes(&file, "latitude", nlat).is_err());
        drop(file);
        let _ = std::fs::remove_file(regular);
        let _ = std::fs::remove_file(misplaced);
    }

    #[test]
    fn a_fill_value_is_left_out_and_all_fill_is_refused() {
        // Soil rasters fill the ocean with -1e36. A fill the domain excludes
        // is never read; one inside it is left out of its cell's statistic.
        let write = |tag: &str, values: &[f64]| {
            let path = std::env::temp_dir().join(format!(
                "earthmesh_threshold_fill_{tag}_{}.nc",
                std::process::id()
            ));
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", 16).unwrap();
            file.add_dimension("latitude", 2).unwrap();
            let mut variable = file
                .add_variable::<f64>("k_s_l1", &["longitude", "latitude"])
                .unwrap();
            variable.put_attribute("_FillValue", -1.0e36_f64).unwrap();
            variable.put_values(values, (.., ..)).unwrap();
            path
        };
        let coarse = HField::uniform(4, 2, 100.0).unwrap();
        let mut values = vec![3.0_f64; 32];
        values[0] = -1.0e36; // longitude 0, latitude 0: the first coarse cell
        let path = write("one", &values);
        let file = crate::open_netcdf(&path).unwrap();
        let stats = read_threshold_stats_on_hfield_for_criteria(
            &file, "k_s_l1", &coarse, None, None, false,
        )
        .expect("one fill among 32 cells is left out");
        assert_eq!(stats.samples.iter().sum::<usize>(), 31);
        assert!(stats.mean.iter().all(|&mean| (mean - 3.0).abs() < 1e-12));
        // The first coarse column, both latitudes, outside the domain.
        let mut active = vec![true; 4 * 2];
        active[0] = false;
        active[1] = false;
        let domain = HfieldDomainMask::dense(4, 2, active);
        let stats = read_threshold_stats_on_hfield_for_criteria(
            &file,
            "k_s_l1",
            &coarse,
            None,
            Some(&domain),
            false,
        )
        .expect("the fill is outside the domain");
        assert_eq!(stats.samples.iter().sum::<usize>(), 24);
        drop(file);
        let _ = std::fs::remove_file(path);

        // All fill: the source does not cover the domain.
        let path = write("all", &[-1.0e36; 32]);
        let file = crate::open_netcdf(&path).unwrap();
        let error = read_threshold_stats_on_hfield_for_criteria(
            &file, "k_s_l1", &coarse, None, None, false,
        )
        .expect_err("every cell is fill")
        .to_string();
        assert!(error.contains("does not cover this domain"), "{error}");
        drop(file);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn threshold_contract_mean_and_std_depend_on_source_support() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_threshold_contract_support_{}.nc",
            std::process::id()
        ));
        let values: Vec<f64> = [0.0, 0.0, 4.0, 4.0, 0.0, 4.0, 2.0, 2.0]
            .into_iter()
            .chain([0.0; 8])
            .flat_map(|value| [value; 2])
            .collect();
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 16).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        for name in ["lai", "sst", "typhoon"] {
            file.add_variable::<f64>(name, &["longitude", "latitude"])
                .unwrap()
                .put_values(&values, (.., ..))
                .unwrap();
        }
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let coarse = HField::uniform(4, 2, 100.0).unwrap();
        let fine = HField::uniform(8, 2, 100.0).unwrap();
        for name in ["lai", "sst", "typhoon"] {
            let parent = read_threshold_stats_on_hfield_for_criteria(
                &file, name, &coarse, None, None, false,
            )
            .unwrap();
            let child =
                read_threshold_stats_on_hfield_for_criteria(&file, name, &fine, None, None, false)
                    .unwrap();
            assert_eq!((parent.samples[0], child.samples[0]), (4, 2));
            assert_eq!(
                (parent.mean[0], child.mean[0], child.mean[2]),
                (2.0, 0.0, 4.0)
            );
            assert_eq!(parent.stddev[0], 2.0, "population, not sample std");
            assert_eq!((child.stddev[0], child.stddev[2]), (0.0, 0.0));
            assert!(
                parent.stddev[2] < 1.75 && child.stddev[4] > 1.75,
                "fine demand may occur beneath a quiet parent"
            );
        }
        drop(file);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn threshold_contract_independent_hits_remain_hard() {
        let mut field = HField::uniform(4, 2, 100.0).unwrap();
        let coarse_hits = [true, false, false, false, false, false, false, false];
        let fine_hits = [false, false, true, false, false, false, false, false];
        min_with_bool_matrix(&mut field, &coarse_hits, 50.0, None);
        min_with_bool_matrix(&mut field, &fine_hits, 25.0, None);
        // A later quiet level is not permission to discard either target.
        min_with_bool_matrix(&mut field, &[false; 8], 12.5, None);
        assert_eq!(field.get(0, 0), 50.0);
        assert_eq!(field.get(1, 0), 25.0);
        assert_eq!(field.get(0, 1), 100.0);
    }

    #[test]
    fn std_only_skips_nearest_mean_without_poisoning_shared_cache() {
        // The shared threshold path must not depend on the model domain or LAI.
        for mesh_type in [
            "landmesh",
            "oceanmesh",
            "atmosmesh",
            "atmos",
            "LOCmesh",
            "earthmesh",
        ] {
            for name in ["lai", "sst", "typhoon"] {
                let root = std::env::temp_dir()
                    .join(format!("earthmesh_std_only_cache_{}", std::process::id()));
                std::fs::create_dir_all(&root).unwrap();
                let path = root.join(format!("{name}.nc"));
                let mut file = crate::create_netcdf(&path).unwrap();
                file.add_dimension("longitude", 4).unwrap();
                file.add_dimension("latitude", 2).unwrap();
                file.add_variable::<f64>(name, &["longitude", "latitude"])
                    .unwrap()
                    .put_values(&[10.0, 1.0, 10.0, 1.0, 10.0, 1.0, 10.0, 1.0], (.., ..))
                    .unwrap();
                drop(file);
                let file = crate::open_netcdf(&path).unwrap();
                let mut field = HField::uniform(4, 4, 100.0).unwrap();
                let full =
                    read_threshold_stats_on_hfield_masked(&file, name, &field, None, None).unwrap();
                let std_only = read_threshold_stats_on_hfield_for_criteria(
                    &file, name, &field, None, None, false,
                )
                .unwrap();
                assert_eq!(std_only.stddev, full.stddev);
                assert_eq!(std_only.samples, full.samples);
                assert_eq!(full.mean[2], 10.0);
                assert_eq!(std_only.mean[2], 0.0, "unused fallback was not computed");
                drop(file);

                let mut refine = RefineConfig {
                    threshold_dir: root.display().to_string(),
                    ..RefineConfig::default()
                };
                let (flags, thresholds) = match name {
                    "lai" => (
                        &mut refine.refine_onelayer_lnd[..],
                        &mut refine.th_onelayer_lnd[..],
                    ),
                    "sst" => (
                        &mut refine.refine_onelayer_ocn[..],
                        &mut refine.th_onelayer_ocn[..],
                    ),
                    "typhoon" => (
                        &mut refine.refine_onelayer_atmos[..],
                        &mut refine.th_onelayer_atmos[..],
                    ),
                    _ => unreachable!(),
                };
                flags[0] = true;
                flags[1] = true;
                thresholds[0] = 5.0;
                thresholds[1] = 1.0;
                let mut cache = ThresholdStatsCache::new();
                apply_std_threshold_hfield_contributions_with_landtype_mask(
                    &mut field, &refine, mesh_type, 100.0, 1, 10.0, None, None, &mut cache, None,
                )
                .unwrap();
                assert_eq!(field.get(0, 2), 100.0);
                apply_mean_threshold_hfield_contributions_with_landtype_mask(
                    &mut field, &refine, mesh_type, 100.0, 1, 10.0, None, None, &mut cache, None,
                )
                .unwrap();
                assert_eq!(
                    field.get(0, 2),
                    50.0,
                    "mean must still fill empty bins after std cached partial stats"
                );
                assert_eq!(cache.len(), 2);
                std::fs::remove_dir_all(root).unwrap();
            }
        }
    }

    #[test]
    fn threshold_audit_counts_raw_union_without_changing_demands() {
        let mut actual = HField::uniform(4, 2, 100.0).unwrap();
        let mut expected = actual.clone();
        let domain =
            HfieldDomainMask::dense(4, 2, vec![true, false, true, true, true, true, true, true]);
        let mut bins = LandtypeBinStats::new(&actual, Some(&domain));
        bins.record(0, 1).unwrap();
        bins.record(0, 2).unwrap();
        bins.record(2, 1).unwrap();
        let refine = RefineConfig {
            refine_num_landtypes: true,
            th_num_landtypes: 1,
            ..RefineConfig::default()
        };
        let mut audit = ThresholdAudit::new(8);
        apply_landtype_basic_thresholds_from_bins(
            &mut actual,
            &bins,
            &refine,
            "landmesh",
            100.0,
            2,
            Some(&domain),
            Some(&mut audit),
        )
        .unwrap();
        apply_landtype_basic_thresholds_from_bins(
            &mut expected,
            &bins,
            &refine,
            "landmesh",
            100.0,
            2,
            Some(&domain),
            None,
        )
        .unwrap();
        assert_eq!(actual.values(), expected.values());
        assert_eq!(audit.criteria.len(), 2);
        for (index, row) in audit.criteria.iter().enumerate() {
            assert_eq!(row["target_level"], index + 1);
            assert_eq!(row["block_bins"], 1);
            assert_eq!(row["raw_hit_bins"], 1);
            assert_eq!(row["eligible_bins"], 7);
        }
        // Continuous one-shot demand overlaps the existing hit, also hits a
        // masked-out bin and one new bin. The union must not double-count.
        let active = [true, true, true, false, false, false, false, false];
        let samples = [4, 4, 2, 0, 0, 0, 0, 0];
        audit.record(
            &actual,
            Some(&domain),
            "lai_std",
            2,
            1,
            50.0,
            "one_shot_target_level",
            &active,
            Some(&samples),
        );
        assert_eq!(audit.raw_levels, [2, 0, 2, 0, 0, 0, 0, 0]);
        assert_eq!(audit.criteria[2]["raw_hit_bins"], 2);
        assert_eq!(audit.criteria[2]["valid_source_samples"], 6);
        assert_eq!(
            audit.criteria[2]["empty_source_bins_before_nearest_fallback"],
            5
        );
        assert_eq!(actual.values(), expected.values(), "reporting is read-only");
    }
    use earthmesh_mesh::LonLatDegrees;

    fn test_landtype_global_maxlc(path: &Path) -> i32 {
        read_landtype_mask_source_for_hfield(path).unwrap().maxlc
    }

    fn clear_test_landtype_maxlc_memory_cache(path: &Path) -> LandtypeMaxlcIdentity {
        let identity = landtype_maxlc_cache_identity(path).unwrap().unwrap();
        landtype_maxlc_cache().lock().unwrap().remove(&identity);
        identity
    }

    fn test_landtype_maxlc_scan_count(identity: &LandtypeMaxlcIdentity) -> usize {
        landtype_maxlc_scan_counts()
            .lock()
            .unwrap()
            .get(identity)
            .copied()
            .unwrap_or(0)
    }

    fn test_landtype_maxlc_cache_path(identity: &LandtypeMaxlcIdentity) -> PathBuf {
        landtype_maxlc_cache_path(&landtype_maxlc_cache_directories()[0], identity)
    }

    #[test]
    fn absent_group_and_disabled_group_read_as_none() {
        assert!(read_hfield_refine_options("&mkgrd\n NL%nxp = 6\n/\n")
            .unwrap()
            .is_none());
        let off = "&hfield\n NL%hfield_on = .false.\n NL%hfield_g = 0.3\n/\n";
        assert!(read_hfield_refine_options(off).unwrap().is_none());
    }

    #[test]
    fn present_group_parses_values_and_defaults() {
        let text =
            "&hfield\n NL%hfield_on = .true.\n NL%hfield_g = 0.15\n NL%hfield_max_level = 3\n/\n";
        let options = read_hfield_refine_options(text).unwrap().unwrap();
        assert!((options.g - 0.15).abs() < 1e-12);
        assert_eq!(options.max_level, Some(3));
        assert_eq!(options.base_m, None);
        assert_eq!(options.geographic_origin, None);
        assert_eq!((options.nlon, options.nlat), (720, 360));

        let bad = "&hfield\n NL%hfield_g = -1.0\n/\n";
        assert!(read_hfield_refine_options(bad).is_err());
    }

    #[test]
    fn hfield_group_rejects_unknown_fields() {
        let error = read_hfield_refine_options("&hfield\n NL%hfield_gr = 0.15\n/\n").unwrap_err();
        assert!(
            error
                .to_string()
                .contains("unknown &hfield field 'hfield_gr'"),
            "{error}"
        );
    }

    #[test]
    fn cartesian_geographic_origin_parses_and_maps_native_meters() {
        let text = "&hfield\n NL%hfield_origin_lon=120.0\n NL%hfield_origin_lat=30.0\n/\n";
        let options = read_hfield_refine_options(text).unwrap().unwrap();
        assert_eq!(options.geographic_origin, Some((120.0, 30.0)));
        let center = cartesian_xy_to_lonlat(0.0, 0.0, 120.0, 30.0);
        assert_eq!(center, (120.0, 30.0));
        let east = cartesian_xy_to_lonlat(100_000.0, 0.0, 120.0, 30.0);
        assert!(east.0 > 120.0);
        assert!((east.1 - 30.0).abs() < 0.01);

        assert!(read_hfield_refine_options("&hfield\n NL%hfield_origin_lon=120.0\n/\n").is_err());
    }

    #[test]
    fn hfield_is_opt_in_and_can_be_explicitly_disabled() {
        let implicit = read_hfield_refine_options("&mkgrd\n/\n").unwrap();
        assert!(implicit.is_none());

        let off = read_hfield_refine_options("&hfield\n NL%hfield_on=.false.\n/\n").unwrap();
        assert!(off.is_none());
    }

    #[test]
    fn regions_pin_levels_and_field_is_graded() {
        let regions = [RefinementRegion::Circle {
            center: LonLatDegrees::new(115.0, 25.0),
            radius_meters: 500_000.0,
            level: 2,
        }];
        let base = 100_000.0;
        let field = build_hfield_from_regions(&regions, base, 0.2, 360, 180).unwrap();
        let center = field.sample(115.0, 25.0);
        assert!(
            (center - base / 4.0).abs() < 1.0,
            "level-2 center should pin base/4, got {center}"
        );
        let far = field.sample(-65.0, -25.0);
        assert!((far - base).abs() < 1.0, "far field keeps base, got {far}");
        assert_eq!(field.level_at(115.0, 25.0, base, 5), 2);
    }

    #[test]
    fn geographic_hfield_rejects_out_of_sphere_latitude() {
        let regions = [RefinementRegion::Bbox {
            west_degrees: 170.0,
            east_degrees: -170.0,
            south_degrees: -10.0,
            north_degrees: 91.0,
            level: 1,
        }];

        let error = build_hfield_from_regions(&regions, 100_000.0, 0.2, 36, 18)
            .expect_err("geographic HField must reject invalid latitude");
        assert!(error.to_string().contains("latitude"));
    }

    #[test]
    fn region_hfield_a3_smoothing_baseline() {
        let base =
            2.0 * std::f64::consts::PI * earthmesh_hfield::EARTH_RADIUS_METERS / (5.0 * 64.0);
        let regions = [RefinementRegion::Circle {
            center: LonLatDegrees::new(120.0, 40.0),
            radius_meters: 2_000_000.0,
            level: 2,
        }];
        let field = build_hfield_from_regions(&regions, base, 0.2, 720, 360).unwrap();
        let levels = field.level_map(base, 2).unwrap();
        let mut histogram = [0; 3];
        for &level in &levels {
            histogram[usize::from(level)] += 1;
        }
        assert_eq!(histogram, [249_832, 2_920, 6_448]);
        let raw = build_raw_region_hfield(&regions, base, 720, 360, None).unwrap();
        let raw_levels = raw.level_map(base, 2).unwrap();
        assert_eq!(
            raw_levels.iter().filter(|&&level| level == 2).count(),
            5_298
        );
        assert!(raw_levels.iter().all(|&level| level == 0 || level == 2));
        assert!(raw_levels
            .iter()
            .zip(&levels)
            .all(|(raw, effective)| raw <= effective));
        let mut expanded = raw;
        expanded.limit_gradient(0.2).unwrap();
        let mut fingerprint = 0xcbf29ce484222325_u64;
        let mut millimeter_fingerprint = fingerprint;
        for j in 0..360 {
            for i in 0..720 {
                let h = field.get(i, j);
                assert_eq!(h.to_bits(), expanded.get(i, j).to_bits());
                fingerprint = (fingerprint ^ h.to_bits()).wrapping_mul(0x100000001b3);
                millimeter_fingerprint = (millimeter_fingerprint ^ (h * 1000.0).round() as u64)
                    .wrapping_mul(0x100000001b3);
            }
        }
        // Lock the pre-extraction continuous baseline without platform-libm bit sensitivity.
        assert_eq!(millimeter_fingerprint, 0xe006c5f3927c9101);
        eprintln!("A3_HFIELD_FINGERPRINT={fingerprint:016x}");
    }

    #[test]
    fn hfield_region_footprints_use_explicit_canonical_radius_metric() {
        let base = 1_000_000.0;
        let circle = RefinementRegion::Circle {
            center: LonLatDegrees::new(0.0, 0.0),
            radius_meters: 5_000_000.0,
            level: 1,
        };
        let circle_probe = LonLatDegrees::new(43.5, 0.5);
        assert!(
            !circle.contains_lonlat_canonical(circle_probe),
            "regression probe must distinguish Canonical stereographic and great-circle radii"
        );
        let circle_field =
            build_hfield_from_regions(std::slice::from_ref(&circle), base, 100.0, 360, 180)
                .unwrap();
        assert_eq!(circle_field.get(223, 90), base);

        let corridor = RefinementRegion::Corridor {
            points: vec![LonLatDegrees::new(-5.0, 0.0), LonLatDegrees::new(5.0, 0.0)],
            radius_meters: vec![100_000.0, 600_000.0],
            level: 1,
        };
        let corridor_field =
            build_hfield_from_regions(std::slice::from_ref(&corridor), base, 100.0, 360, 180)
                .unwrap();
        for (ilon, probe) in [
            (175, LonLatDegrees::new(-4.5, 2.5)),
            (184, LonLatDegrees::new(4.5, 2.5)),
        ] {
            let direct = corridor.contains_lonlat_canonical(probe);
            let hfield = corridor_field.get(ilon, 92) < base;
            assert_eq!(
                hfield, direct,
                "HField and direct Method-C must use the same interpolated corridor footprint at {probe:?}"
            );
        }
    }

    #[test]
    fn cartesian_regions_pin_levels_and_grade_in_native_meters() {
        let regions = [RefinementRegion::Circle {
            center: LonLatDegrees::new(1_000_000.0, -300_000.0),
            radius_meters: 100_000.0,
            level: 2,
        }];
        let base = 400_000.0;
        assert_eq!(
            cartesian_hfield_level_at(&regions, 1_000_000.0, -300_000.0, base, 0.2, 5),
            2
        );
        assert_eq!(
            cartesian_hfield_level_at(&regions, 3_000_000.0, -300_000.0, base, 0.2, 5),
            0
        );
    }

    #[test]
    fn cartesian_bbox_and_polygon_pin_hfield_levels() {
        let bbox = [RefinementRegion::Bbox {
            west_degrees: -200_000.0,
            east_degrees: 0.0,
            south_degrees: -100_000.0,
            north_degrees: 100_000.0,
            level: 1,
        }];
        let polygon = [RefinementRegion::Polygon {
            points: vec![
                LonLatDegrees::new(100_000.0, -100_000.0),
                LonLatDegrees::new(300_000.0, -100_000.0),
                LonLatDegrees::new(200_000.0, 100_000.0),
            ],
            level: 2,
        }];
        let base = 400_000.0;

        assert_eq!(
            cartesian_hfield_level_at(&bbox, -100_000.0, 0.0, base, 0.2, 5),
            1
        );
        assert_eq!(
            cartesian_hfield_level_at(&polygon, 200_000.0, 0.0, base, 0.2, 5),
            2
        );
        assert_eq!(
            cartesian_hfield_level_at(&polygon, 2_000_000.0, 0.0, base, 0.2, 5),
            0
        );
    }

    #[test]
    fn threshold_matrix_contributes_smaller_targets() {
        let mut field = HField::uniform(4, 2, 100.0).unwrap();
        let values = vec![0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0];

        min_with_threshold_matrix(&mut field, &values, 5.0, 25.0, None);

        assert_eq!(field.get(1, 0), 25.0);
        assert_eq!(field.get(0, 0), 100.0);
    }

    #[test]
    fn threshold_axis_names_do_not_match_arbitrary_x_or_y_substrings() {
        assert!(is_lon_dim("longitude"));
        assert!(is_lon_dim("nav_lon"));
        assert!(is_lon_dim("x"));
        assert!(is_lat_dim("latitude"));
        assert!(is_lat_dim("nav_lat"));
        assert!(is_lat_dim("y"));

        assert!(!is_lon_dim("pixel"));
        assert!(!is_lon_dim("x_index"));
        assert!(!is_lat_dim("quality"));
        assert!(!is_lat_dim("y_index"));
    }

    #[test]
    fn threshold_stats_aggregate_source_pixels_per_hfield_cell() {
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let source = vec![
            0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 0.0, 14.0, 0.0,
        ];

        let stats = threshold_stats_on_hfield_from_source(&source, 8, 2, &field);

        assert_eq!(stats.mean[field.nlat() + 1], 4.0);
        assert_eq!(stats.stddev[field.nlat() + 1], 2.0);
        assert_eq!(stats.mean[3 * field.nlat() + 1], 12.0);
        assert_eq!(stats.stddev[3 * field.nlat() + 1], 2.0);
    }

    #[test]
    fn threshold_stats_skip_maxlc_landtype_pixels_like_getref() {
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let source = vec![
            0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ];
        let mut landtypes = vec![vec![0, 1, 1]; 9];
        landtypes[4][1] = 9;
        let mask = (landtypes, 9);

        let stats =
            threshold_stats_on_hfield_from_source_masked(&source, 8, 2, &field, Some(&mask));

        assert_eq!(stats.mean[field.nlat() + 1], 2.0);
        assert_eq!(stats.stddev[field.nlat() + 1], 0.0);
    }

    #[test]
    fn streamed_threshold_stats_match_dense_maxlc_mask_for_axis_orders_and_float_types() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_stream_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let source = vec![
            0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 0.0, 14.0, 0.0,
        ];
        let mut landtypes = vec![vec![0, 1, 1]; 9];
        landtypes[4][1] = 9;
        let expected = threshold_stats_on_hfield_from_source_masked(
            &source,
            8,
            2,
            &field,
            Some(&(landtypes.clone(), 9)),
        );

        for (case, threshold_lat_lon, mask_lat_lon, threshold_f32) in
            [("f64", false, true, false), ("f32", true, false, true)]
        {
            let threshold_path = root.join(format!("threshold_{case}.nc"));
            let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
            threshold_file.add_dimension("longitude", 8).unwrap();
            threshold_file.add_dimension("latitude", 2).unwrap();
            let threshold_values = if threshold_lat_lon {
                let mut values = Vec::with_capacity(source.len());
                for j in 0..2 {
                    for i in 0..8 {
                        values.push(source[i * 2 + j]);
                    }
                }
                values
            } else {
                source.clone()
            };
            let threshold_dims = if threshold_lat_lon {
                &["latitude", "longitude"][..]
            } else {
                &["longitude", "latitude"][..]
            };
            if threshold_f32 {
                threshold_file
                    .add_variable::<f32>("lai", threshold_dims)
                    .unwrap()
                    .put_values(
                        &threshold_values
                            .iter()
                            .copied()
                            .map(|value| value as f32)
                            .collect::<Vec<_>>(),
                        (.., ..),
                    )
                    .unwrap();
            } else {
                threshold_file
                    .add_variable::<f64>("lai", threshold_dims)
                    .unwrap()
                    .put_values(&threshold_values, (.., ..))
                    .unwrap();
            }
            drop(threshold_file);

            let mask_path = root.join(format!("mask_{case}.nc"));
            let mut mask_file = crate::create_netcdf(&mask_path).unwrap();
            mask_file.add_dimension("longitude", 8).unwrap();
            mask_file.add_dimension("latitude", 2).unwrap();
            let mask_values = if mask_lat_lon {
                let mut values = Vec::with_capacity(16);
                for j in 0..2 {
                    for i in 0..8 {
                        values.push(landtypes[i + 1][j + 1] as i8);
                    }
                }
                values
            } else {
                let mut values = Vec::with_capacity(16);
                for i in 0..8 {
                    for j in 0..2 {
                        values.push(landtypes[i + 1][j + 1] as i8);
                    }
                }
                values
            };
            let mask_dims = if mask_lat_lon {
                &["latitude", "longitude"][..]
            } else {
                &["longitude", "latitude"][..]
            };
            mask_file
                .add_variable::<i8>("landtype", mask_dims)
                .unwrap()
                .put_values(&mask_values, (.., ..))
                .unwrap();
            drop(mask_file);

            let mask = read_landtype_mask_source_for_hfield(&mask_path).unwrap();
            let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
            let actual = read_threshold_stats_on_hfield_masked(
                &threshold_file,
                "lai",
                &field,
                Some(&mask),
                None,
            )
            .unwrap();

            assert_eq!(actual.mean, expected.mean, "mean mismatch for {case}");
            assert_eq!(actual.stddev, expected.stddev, "std mismatch for {case}");
        }
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_threshold_rows_are_north_to_south_including_nearest_fallback() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_north_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        // Canonical source order is north-to-south: j=0 is northern.
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0, 1.0, 10.0, 1.0, 10.0, 1.0, 10.0, 1.0], (.., ..))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();

        let same_resolution = HField::uniform(4, 2, 100.0).unwrap();
        let stats =
            read_threshold_stats_on_hfield_masked(&file, "lai", &same_resolution, None, None)
                .unwrap();
        assert_eq!(
            stats.mean[1], 10.0,
            "north value must land in north HField bin"
        );
        assert_eq!(
            stats.mean[0], 1.0,
            "south value must land in south HField bin"
        );

        let finer_latitude = HField::uniform(4, 4, 100.0).unwrap();
        let stats =
            read_threshold_stats_on_hfield_masked(&file, "lai", &finer_latitude, None, None)
                .unwrap();
        assert_eq!(
            stats.mean[2], 10.0,
            "empty northern bin inherits northern source"
        );
        assert_eq!(
            stats.mean[0], 1.0,
            "empty southern bin inherits southern source"
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn fine_active_row_without_source_center_uses_nearest_threshold_and_landtype_rows() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_fine_active_row_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let field = HField::uniform(4, 4, 100.0).unwrap();
        let mut active = vec![false; field.nlon() * field.nlat()];
        for i in 0..field.nlon() {
            active[i * field.nlat()] = true;
        }
        let domain = HfieldDomainMask::dense(field.nlon(), field.nlat(), active);
        let (_, active_lat) = active_hfield_axes(&field, Some(&domain));
        assert_eq!(
            active_source_latitude_window(&field, &active_lat, 2, LatitudeOrder::NorthToSouth,)
                .unwrap(),
            (1, 1, 1, 1),
            "fine southern row must select its nearest coarse source row"
        );

        let threshold_path = root.join("lai.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0, 1.0, 10.0, 1.0, 10.0, 1.0, 10.0, 1.0], (.., ..))
            .unwrap();
        drop(threshold_file);
        let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
        let stats = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            None,
            Some(&domain),
        )
        .unwrap();
        for i in 0..field.nlon() {
            assert_eq!(stats.mean[i * field.nlat()], 1.0);
        }

        let landtype_path = root.join("landtype.nc");
        let mut landtype_file = crate::create_netcdf(&landtype_path).unwrap();
        landtype_file.add_dimension("longitude", 4).unwrap();
        landtype_file.add_dimension("latitude", 2).unwrap();
        landtype_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[9, 1, 2, 1, 2, 1, 2, 1], (.., ..))
            .unwrap();
        drop(landtype_file);
        let bins = read_landtype_source_for_hfield(&landtype_path, &field, Some(&domain)).unwrap();
        for i in 0..field.nlon() {
            assert!(bins.contains_class(i * field.nlat(), 1));
        }

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_threshold_rows_follow_ascending_latitude_coordinate() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_ascending_lat_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("latitude", &["latitude"])
            .unwrap()
            .put_values(&[-45.0, 45.0], ..)
            .unwrap();
        // File rows are south-to-north because the latitude coordinate ascends.
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1.0, 10.0, 1.0, 10.0, 1.0, 10.0, 1.0, 10.0], (.., ..))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();

        let same_resolution = HField::uniform(4, 2, 100.0).unwrap();
        let stats =
            read_threshold_stats_on_hfield_masked(&file, "lai", &same_resolution, None, None)
                .unwrap();
        assert_eq!(stats.mean[1], 10.0, "north row follows coordinate values");
        assert_eq!(stats.mean[0], 1.0, "south row follows coordinate values");

        let finer_latitude = HField::uniform(4, 4, 100.0).unwrap();
        let stats =
            read_threshold_stats_on_hfield_masked(&file, "lai", &finer_latitude, None, None)
                .unwrap();
        assert_eq!(stats.mean[2], 10.0, "nearest fallback preserves north");
        assert_eq!(stats.mean[0], 1.0, "nearest fallback preserves south");
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn streamed_threshold_columns_follow_wrapped_and_descending_longitude_coordinates() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_longitude_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        for (case, coordinates, values) in [
            (
                "wrapped",
                [0.0, 90.0, 180.0, 270.0],
                [10.0, 10.0, 20.0, 20.0, 30.0, 30.0, 40.0, 40.0],
            ),
            (
                "descending",
                [270.0, 180.0, 90.0, 0.0],
                [40.0, 40.0, 30.0, 30.0, 20.0, 20.0, 10.0, 10.0],
            ),
        ] {
            let path = root.join(format!("{case}.nc"));
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", 4).unwrap();
            file.add_dimension("latitude", 2).unwrap();
            file.add_variable::<f64>("longitude", &["longitude"])
                .unwrap()
                .put_values(&coordinates, ..)
                .unwrap();
            file.add_variable::<f64>("lai", &["longitude", "latitude"])
                .unwrap()
                .put_values(&values, (.., ..))
                .unwrap();
            drop(file);
            let file = crate::open_netcdf(&path).unwrap();
            let field = HField::uniform(4, 2, 100.0).unwrap();
            let stats =
                read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None).unwrap();
            assert_eq!(
                [stats.mean[1], stats.mean[3], stats.mean[5], stats.mean[7]],
                [30.0, 40.0, 10.0, 20.0],
                "{case}"
            );
        }

        let path = root.join("non_monotonic.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("longitude", &["longitude"])
            .unwrap()
            .put_values(&[0.0, 90.0, 45.0, 180.0], ..)
            .unwrap();
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1.0; 8], (.., ..))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let error =
            read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None).unwrap_err();
        assert!(error.to_string().contains("strictly monotonic"), "{error}");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn regional_threshold_stats_match_full_scan_across_dateline() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_regional_dateline_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("threshold.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 8).unwrap();
        threshold_file.add_dimension("latitude", 4).unwrap();
        threshold_file
            .add_variable::<f64>("longitude", &["longitude"])
            .unwrap()
            .put_values(&[0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0], ..)
            .unwrap();
        let values = (0..32).map(|value| value as f64).collect::<Vec<_>>();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(threshold_file);

        let mask_path = root.join("mask.nc");
        let mut mask_file = crate::create_netcdf(&mask_path).unwrap();
        mask_file.add_dimension("longitude", 8).unwrap();
        mask_file.add_dimension("latitude", 4).unwrap();
        mask_file
            .add_variable::<f64>("longitude", &["longitude"])
            .unwrap()
            .put_values(&[0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0], ..)
            .unwrap();
        let mut mask_values = vec![1_i8; 32];
        mask_values[4] = 9;
        mask_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&mask_values, (.., ..))
            .unwrap();
        drop(mask_file);

        let field = HField::uniform(8, 4, 100.0).unwrap();
        let domain = HfieldDomainMask::new(
            8,
            4,
            &GridRegion::Bbox {
                west: 135.0,
                east: -135.0,
                south: -45.0,
                north: 45.0,
            },
        );
        let mask = read_landtype_mask_source_for_hfield(&mask_path).unwrap();
        let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
        let global = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            Some(&mask),
            None,
        )
        .unwrap();
        let regional = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            Some(&mask),
            Some(&domain),
        )
        .unwrap();

        for i in 0..field.nlon() {
            for j in 0..field.nlat() {
                let out = i * field.nlat() + j;
                if domain.is_active(i, j) {
                    assert_eq!(regional.mean[out], global.mean[out], "mean ({i},{j})");
                    assert_eq!(regional.stddev[out], global.stddev[out], "std ({i},{j})");
                }
            }
        }
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_threshold_rows_leave_out_fill_and_reject_non_finite_values() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_invalid_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let cases = [
            ("fill", Some(("_FillValue", -9999.0)), -9999.0),
            ("missing", Some(("missing_value", -8888.0)), -8888.0),
            ("nan", None, f64::NAN),
            ("infinite", None, f64::INFINITY),
        ];
        for (case, attribute, invalid_value) in cases {
            let path = root.join(format!("{case}.nc"));
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", 4).unwrap();
            file.add_dimension("latitude", 2).unwrap();
            let mut variable = file
                .add_variable::<f64>("lai", &["longitude", "latitude"])
                .unwrap();
            if let Some((name, value)) = attribute {
                variable.put_attribute(name, value).unwrap();
            }
            variable
                .put_values(
                    &[invalid_value, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
                    (.., ..),
                )
                .unwrap();
            drop(file);
            let file = crate::open_netcdf(&path).unwrap();
            let field = HField::uniform(4, 4, 100.0).unwrap();
            if attribute.is_some() {
                // A declared fill or missing value is the source saying "no
                // data here": left out of the statistic, never averaged in.
                for stats in [
                    read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None)
                        .expect(case),
                    read_threshold_stats_on_hfield_for_criteria(
                        &file, "lai", &field, None, None, false,
                    )
                    .expect(case),
                ] {
                    assert_eq!(stats.samples.iter().sum::<usize>(), 7, "{case}");
                    assert!(
                        stats
                            .mean
                            .iter()
                            .zip(&stats.samples)
                            .all(|(&mean, &n)| n == 0 || (mean - 1.0).abs() < 1e-12),
                        "{case}"
                    );
                }
                continue;
            }
            let error = read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None)
                .expect_err(case);
            assert!(
                error.to_string().contains("missing/non-finite"),
                "{case}: {error}"
            );
            let error = read_threshold_stats_on_hfield_for_criteria(
                &file, "lai", &field, None, None, false,
            )
            .expect_err(case);
            assert!(
                error.to_string().contains("missing/non-finite"),
                "{case}: {error}"
            );
        }
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_threshold_rows_leave_out_default_netcdf_fill() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_default_fill_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_value(1.0, (0, 0))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        // Seven cells were never written and hold the default fill: they are
        // left out, and only the one written value is a sample.
        let stats = read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None)
            .expect("unwritten cells are left out");
        assert_eq!(stats.samples.iter().sum::<usize>(), 1);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn streamed_threshold_rows_unpack_scale_factor_and_add_offset() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_packed_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        let mut variable = file
            .add_variable::<i16>("lai", &["longitude", "latitude"])
            .unwrap();
        variable.put_attribute("_FillValue", -32767_i16).unwrap();
        variable.put_attribute("scale_factor", 0.5_f64).unwrap();
        variable.put_attribute("add_offset", 10.0_f64).unwrap();
        variable
            .put_values(
                &[-32767_i16, 4_i16, 4_i16, 4_i16, 4_i16, 4_i16, 4_i16, 4_i16],
                (.., ..),
            )
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let stats = read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None)
            .expect("packed threshold layer should unpack after fill check");
        assert_eq!(stats.samples.iter().sum::<usize>(), 7);
        assert!(stats
            .mean
            .iter()
            .zip(&stats.samples)
            .all(|(&mean, &n)| n == 0 || (mean - 12.0).abs() < 1e-12));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn streamed_threshold_rows_leave_out_integer_default_netcdf_fill() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_integer_fill_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i16>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_value(1, (0, 0))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        // Seven cells were never written and hold the default fill: they are
        // left out, and only the one written value is a sample.
        let stats = read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None)
            .expect("unwritten cells are left out");
        assert_eq!(stats.samples.iter().sum::<usize>(), 1);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn streamed_threshold_rows_require_identifiable_axes() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_bad_axes_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("row", 4).unwrap();
        file.add_dimension("column", 2).unwrap();
        file.add_variable::<f64>("lai", &["row", "column"])
            .unwrap()
            .put_values(&[1.0; 8], (.., ..))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let error =
            read_threshold_stats_on_hfield_masked(&file, "lai", &field, None, None).unwrap_err();
        assert!(error
            .to_string()
            .contains("identify longitude and latitude axes"));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn std_thresholds_contribute_to_hfield_without_mean_flag() {
        // The shared threshold path must not depend on the model domain or LAI.
        for mesh_type in [
            "landmesh",
            "oceanmesh",
            "atmosmesh",
            "atmos",
            "LOCmesh",
            "earthmesh",
        ] {
            for name in ["lai", "sst", "typhoon"] {
                let root = std::env::temp_dir()
                    .join(format!("earthmesh_hfield_lai_std_{}", std::process::id()));
                let _ = std::fs::remove_dir_all(&root);
                std::fs::create_dir_all(&root).unwrap();
                let path = root.join(format!("{name}.nc"));
                let values = vec![
                    0.0_f64, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                    0.0,
                ];
                let mut file = crate::create_netcdf(&path).unwrap();
                file.add_dimension("longitude", 8).unwrap();
                file.add_dimension("latitude", 2).unwrap();
                file.add_variable::<f64>(name, &["longitude", "latitude"])
                    .unwrap()
                    .put_values(&values, (.., ..))
                    .unwrap();
                drop(file);

                let mut refine = RefineConfig {
                    threshold_dir: root.display().to_string(),
                    ..RefineConfig::default()
                };
                let (flags, thresholds) = match name {
                    "lai" => (
                        &mut refine.refine_onelayer_lnd[..],
                        &mut refine.th_onelayer_lnd[..],
                    ),
                    "sst" => (
                        &mut refine.refine_onelayer_ocn[..],
                        &mut refine.th_onelayer_ocn[..],
                    ),
                    "typhoon" => (
                        &mut refine.refine_onelayer_atmos[..],
                        &mut refine.th_onelayer_atmos[..],
                    ),
                    _ => unreachable!(),
                };
                flags[1] = true;
                thresholds[1] = 1.0;
                let mut field = HField::uniform(4, 2, 100.0).unwrap();

                let applied = apply_std_threshold_hfield_contributions(
                    &mut field, &refine, mesh_type, 100.0, 1, 10.0,
                )
                .unwrap();

                assert_eq!(applied, 1);
                assert_eq!(field.get(0, 1), 50.0);
                assert_eq!(field.get(1, 1), 100.0);
                let _ = std::fs::remove_dir_all(root);
            }
        }
    }

    #[test]
    fn mean_and_std_thresholds_share_one_stats_read_without_reordering_limiters() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_lai_mean_std_cache_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("lai.nc");
        let values = vec![
            0.0_f64, 0.0, 2.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ];
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(file);

        let mut refine = RefineConfig {
            threshold_dir: root.display().to_string(),
            ..RefineConfig::default()
        };
        refine.refine_onelayer_lnd[0] = true;
        refine.refine_onelayer_lnd[1] = true;
        refine.th_onelayer_lnd[0] = 1.0;
        refine.th_onelayer_lnd[1] = 1.0;
        let mut actual = HField::uniform(4, 2, 100.0).unwrap();
        let mut cache = ThresholdStatsCache::new();

        apply_mean_threshold_hfield_contributions_with_landtype_mask(
            &mut actual,
            &refine,
            "landmesh",
            100.0,
            1,
            10.0,
            None,
            None,
            &mut cache,
            None,
        )
        .unwrap();
        assert_eq!(cache.len(), 1);
        apply_std_threshold_hfield_contributions_with_landtype_mask(
            &mut actual,
            &refine,
            "landmesh",
            100.0,
            1,
            10.0,
            None,
            None,
            &mut cache,
            None,
        )
        .unwrap();

        assert_eq!(
            cache.len(),
            1,
            "mean/std must reuse the same ThresholdStats"
        );
        assert_eq!(actual.get(1, 1), 50.0);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn strict_support_coordinates_preserve_reordered_global_samples_and_reject_non_global_layouts()
    {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_strict_coordinates_{}.nc",
            std::process::id()
        ));
        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let mut baseline: Option<ThresholdStats> = None;
        for lat_lon in [false, true] {
            for variant in 0..8 {
                let mut lon: Vec<f64> = (0..8).map(|i| -157.5 + i as f64 * 45.0).collect();
                let mut lat: Vec<f64> = vec![67.5, 22.5, -22.5, -67.5];
                match variant {
                    1 => {
                        lon.reverse();
                        lat.reverse();
                    }
                    2 => {
                        lon = (0..8).map(|i| 22.5 + i as f64 * 45.0).collect();
                    }
                    3 => {
                        lon = (0..8).map(|i| 337.5 - i as f64 * 45.0).collect();
                        lat.reverse();
                    }
                    4 => lon[3] += 1.0,           // Nonuniform longitude.
                    5 => lon[7] = lon[0] + 360.0, // Duplicate seam.
                    6 => lat[2] += 1.0,           // Non-global latitude centers.
                    _ => {
                        if variant == 7 {
                            lon = (0..8).map(|i| i as f64).collect();
                        }
                    }
                }
                let mut file = crate::create_netcdf(&path).unwrap();
                file.add_dimension("longitude", 8).unwrap();
                file.add_dimension("latitude", 4).unwrap();
                file.add_variable::<f64>("longitude", &["longitude"])
                    .unwrap()
                    .put_values(&lon, ..)
                    .unwrap();
                file.add_variable::<f64>("latitude", &["latitude"])
                    .unwrap()
                    .put_values(&lat, ..)
                    .unwrap();
                let value = |i: usize, j: usize| {
                    let canonical_i =
                        ((earthmesh_hfield::wrap_lon_degrees(lon[i]) + 180.0) / 45.0).floor();
                    let canonical_j = ((90.0 - lat[j]) / 45.0).floor();
                    10.0 * canonical_i + canonical_j
                };
                let mut values = Vec::new();
                if lat_lon {
                    for j in 0..4 {
                        for i in 0..8 {
                            values.push(value(i, j));
                        }
                    }
                } else {
                    for i in 0..8 {
                        for j in 0..4 {
                            values.push(value(i, j));
                        }
                    }
                }
                let dims = if lat_lon {
                    ["latitude", "longitude"]
                } else {
                    ["longitude", "latitude"]
                };
                file.add_variable::<f64>("lai", &dims)
                    .unwrap()
                    .put_values(&values, (.., ..))
                    .unwrap();
                drop(file);
                let file = crate::open_netcdf(&path).unwrap();
                let result = read_numeric_support(&file, "lai", &grid, None, None, 45.0);
                if variant >= 4 {
                    assert!(result.is_err(), "invalid coordinate variant {variant}");
                } else {
                    let stats = result.unwrap();
                    assert_eq!(
                        stats.samples.iter().sum::<usize>(),
                        32,
                        "seam samples counted exactly once"
                    );
                    if let Some(expected) = &baseline {
                        assert_eq!(stats.samples, expected.samples);
                        assert_eq!(stats.mean, expected.mean);
                        assert_eq!(stats.stddev, expected.stddev);
                    } else {
                        baseline = Some(stats);
                    }
                }
            }
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn support_reader_rejects_curvilinear_coordinate_alias() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_curvilinear_alias_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("nav_lon", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[0.0; 8], (.., ..))
            .unwrap();
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1.0; 8], (.., ..))
            .unwrap();
        drop(file);

        let file = crate::open_netcdf(&path).unwrap();
        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let error = read_numeric_support(&file, "lai", &grid, None, None, 0.0).unwrap_err();
        assert!(
            error.to_string().contains("1-D global coordinate"),
            "{error}"
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn support_reader_rejects_overflowed_statistics() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_overflowed_stats_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1.0e308; 8], (.., ..))
            .unwrap();
        drop(file);

        let file = crate::open_netcdf(&path).unwrap();
        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let error = read_numeric_support(&file, "lai", &grid, None, None, 0.0).unwrap_err();
        assert!(error.to_string().contains("overflowed"), "{error}");
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn landtype_support_excludes_maxlc_before_denominators() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_support_maxlc_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[9, 1, 2, 1, 2, 1, 2, 1], (.., ..))
            .unwrap();
        drop(file);

        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let bins = read_landtype_support(&path, &grid, None, 0.0).unwrap();
        assert_eq!(bins.total_samples(), 7);
        assert_eq!(bins.total_at(1), 0, "maxlc support is not counted as total");
        assert!(!bins.contains_class(1, 9));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn parallel_tile_binning_matches_the_one_sample_loop_bin_for_bin() {
        // Two tiles, both storage orders, a domain mask, missing values, the
        // excluded class, and one HField column met at both ends of a tile
        // (the seam wrap) -- counts and class order must be the serial loop's.
        let field = HField::uniform(12, 6, four_by_two_parent_m()).unwrap();
        let mask = HfieldDomainMask::dense(12, 6, (0..72).map(|index| index % 7 != 3).collect());
        let mut state = 0x1234_5678_9abc_def1_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for lat_lon in [true, false] {
            for domain in [None, Some(&mask)] {
                let mut serial = LandtypeBinStats::new(&field, domain);
                let mut parallel = LandtypeBinStats::new(&field, domain);
                let (lon_count, lat_count) = (40usize, 30usize);
                let rows = (0..lat_count)
                    .map(|local| (local, local * 6 / lat_count))
                    .collect::<Vec<_>>();
                for tile_index in 0..2 {
                    let raw = (0..lon_count * lat_count)
                        .map(|_| match next() % 13 {
                            0 => -99, // missing
                            1..=4 => 0,
                            k => (k as i8 - 4).min(7), // 7 is excluded below
                        })
                        .collect::<Vec<i8>>();
                    let tile = TileView {
                        raw: &raw,
                        lat_lon,
                        lon_count,
                        lat_count,
                        missing: &[-99.0],
                        excluded: Some(7),
                        domain,
                        nlat: 6,
                    };
                    // Columns land in HField columns 4 per step; the last two
                    // wrap back to the tile's first HField column.
                    let base = tile_index * 5;
                    let mut columns = (0..lon_count - 2)
                        .map(|local| (local, (base + local / 8) % 12))
                        .collect::<Vec<_>>();
                    columns.push((lon_count - 2, base));
                    columns.push((lon_count - 1, base));
                    let a = bin_tile_serial(&mut serial, &tile, &columns, &rows).unwrap();
                    let b = bin_tile(&mut parallel, &tile, &columns, &rows).unwrap();
                    assert_eq!(a, b);
                }
                for out in 0..72 {
                    assert_eq!(serial.total_at(out), parallel.total_at(out), "bin {out}");
                    assert_eq!(serial.ocean_at(out), parallel.ocean_at(out), "bin {out}");
                    assert_eq!(serial.land_at(out), parallel.land_at(out), "bin {out}");
                    assert_eq!(
                        serial.class_counts_at(out),
                        parallel.class_counts_at(out),
                        "bin {out}: class order included"
                    );
                }
                assert!(
                    serial.total_samples() > 1000,
                    "the fixture must count samples"
                );
            }
        }
    }

    #[test]
    fn landtype_support_all_maxlc_returns_empty_bins() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_support_all_maxlc_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[9; 8], (.., ..))
            .unwrap();
        drop(file);

        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let bins = read_landtype_support(&path, &grid, None, 0.0).unwrap();
        assert_eq!(bins.total_samples(), 0);
        assert_eq!(bins.total_at(0), 0);
        assert!(bins.class_counts_at(0).is_empty());
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn continuous_thresholds_do_not_open_placeholder_landtype_source() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_continuous_without_landtype_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("lai.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0; 8], (.., ..))
            .unwrap();
        drop(threshold_file);

        let mut refine = RefineConfig {
            refine_cal: true,
            max_iter_cal: 1,
            threshold_dir: root.display().to_string(),
            ..RefineConfig::default()
        };
        refine.refine_onelayer_lnd[0] = true;
        refine.th_onelayer_lnd[0] = 1.0;
        let config = EarthmeshConfig {
            landtype_file: "/tmp".to_string(),
            ..EarthmeshConfig::default()
        };
        let options = HfieldRefineOptions {
            g: 10.0,
            max_level: Some(1),
            base_m: Some(four_by_two_parent_m()),
            geographic_origin: None,
            nlon: 4,
            nlat: 2,
            explicit_raster_shape: true,
            target_cells_geojson: None,
            target_levels_json: None,
        };

        let field = build_composed_hfield(
            &[],
            &refine,
            "landmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            None,
        )
        .unwrap();

        assert_eq!(field.values(), &[four_by_two_parent_m() / 2.0; 8]);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn continuous_thresholds_keep_real_landtype_maxlc_mask_without_landtype_criteria() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_continuous_real_landtype_mask_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("lai.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0; 8], (.., ..))
            .unwrap();
        drop(threshold_file);
        let landtype_path = root.join("landtype.nc");
        let mut landtype_file = crate::create_netcdf(&landtype_path).unwrap();
        landtype_file.add_dimension("longitude", 4).unwrap();
        landtype_file.add_dimension("latitude", 2).unwrap();
        landtype_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[9, 1, 1, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(landtype_file);

        let mut refine = RefineConfig {
            refine_cal: true,
            max_iter_cal: 1,
            threshold_dir: root.display().to_string(),
            ..RefineConfig::default()
        };
        refine.refine_onelayer_lnd[0] = true;
        refine.th_onelayer_lnd[0] = 1.0;
        let config = EarthmeshConfig {
            landtype_file: landtype_path.display().to_string(),
            ..EarthmeshConfig::default()
        };
        let options = HfieldRefineOptions {
            g: 10.0,
            max_level: Some(1),
            base_m: Some(four_by_two_parent_m()),
            geographic_origin: None,
            nlon: 4,
            nlat: 2,
            explicit_raster_shape: true,
            target_cells_geojson: None,
            target_levels_json: None,
        };

        let field = build_composed_hfield(
            &[],
            &refine,
            "landmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            None,
        )
        .unwrap();

        assert_eq!(
            field.get(0, 1),
            four_by_two_parent_m() / 2.0,
            "shared support projects the neighboring valid threshold hit over the maxlc pixel"
        );
        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let mask = support_landtype_mask(&landtype_path, true).unwrap();
        let file = crate::open_netcdf(&threshold_path).unwrap();
        let stats = read_numeric_support(&file, "lai", &grid, Some(&mask), None, 0.0).unwrap();
        assert_eq!(
            stats.samples.iter().sum::<usize>(),
            7,
            "maxlc source sample is excluded before stats"
        );
        let identity = landtype_maxlc_cache_identity(&landtype_path)
            .unwrap()
            .unwrap();
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn land_mesh_threshold_statistics_leave_the_ocean_out() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_land_mask_ocean_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("slope.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("slope", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0; 8], (.., ..))
            .unwrap();
        drop(threshold_file);
        let landtype_path = root.join("landtype.nc");
        let mut landtype_file = crate::create_netcdf(&landtype_path).unwrap();
        landtype_file.add_dimension("longitude", 4).unwrap();
        landtype_file.add_dimension("latitude", 2).unwrap();
        landtype_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[0, 0, 17, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(landtype_file);
        let grid = HField::uniform(4, 2, four_by_two_parent_m()).unwrap();
        let file = crate::open_netcdf(&threshold_path).unwrap();
        let samples = |land_surface| {
            let mask = support_landtype_mask(&landtype_path, land_surface).unwrap();
            read_numeric_support(&file, "slope", &grid, Some(&mask), None, 0.0)
                .unwrap()
                .samples
                .iter()
                .sum::<usize>()
        };
        assert_eq!(
            samples(true),
            5,
            "land mesh: ocean and inland water left out"
        );
        assert_eq!(
            samples(false),
            7,
            "other meshes: only inland water left out"
        );
        let identity = landtype_maxlc_cache_identity(&landtype_path)
            .unwrap()
            .unwrap();
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn landtype_basic_thresholds_contribute_to_hfield() {
        let landtypes = vec![
            vec![0, 0, 0],
            vec![0, 1, 1],
            vec![0, 2, 1],
            vec![0, 1, 1],
            vec![0, 1, 1],
            vec![0, 0, 1],
            vec![0, 1, 1],
            vec![0, 1, 1],
            vec![0, 1, 1],
        ];
        let mut refine = RefineConfig {
            refine_num_landtypes: true,
            th_num_landtypes: 1,
            refine_area_mainland: true,
            th_area_mainland: 0.75,
            refine_sea_ratio: true,
            th_sea_ratio: [0.4, 0.6],
            ..RefineConfig::default()
        };
        for mesh_type in [
            "landmesh",
            "oceanmesh",
            "atmos",
            "atmosmesh",
            "LOCmesh",
            "earthmesh",
        ] {
            assert!(has_threshold_hfield_sources(&refine, mesh_type));
            let mut field = HField::uniform(4, 2, 100.0).unwrap();
            let applied = apply_landtype_basic_thresholds_from_source(
                &mut field, &landtypes, 9, &refine, mesh_type, 100.0, 2,
            )
            .unwrap();

            assert_eq!(applied, 3, "{mesh_type}");
            assert_eq!(field.get(0, 1), 25.0, "{mesh_type}");
            assert_eq!(field.get(2, 1), 25.0, "{mesh_type}");
            assert_eq!(field.get(1, 1), 100.0, "{mesh_type}");
        }

        refine.refine_num_landtypes = false;
        refine.refine_area_mainland = false;
        refine.refine_sea_ratio = false;
        assert!(!has_threshold_hfield_sources(&refine, "atmosmesh"));
    }

    #[test]
    fn a_land_type_count_is_asked_over_each_levels_parent_cell() {
        // One class per h-field cell, changing every cell. A per-cell count can
        // never exceed one, so asking the question there answers "homogeneous"
        // everywhere however heterogeneous the map is -- which is what the code
        // did before: the neighbourhood was the raster cell, whose size comes
        // from the base resolution, not from the cell being decided.
        //
        // 36x18 cells make each 10 degrees, about 1111 km. With 4444 km base
        // cells the level ladder asks over blocks of 4, 2 and 1 cells, so the
        // coarse levels see four distinct classes and the finest sees one.
        let (nlon, nlat) = (36usize, 18usize);
        let mut landtypes = vec![vec![0_i32; nlat + 1]; nlon + 1];
        for lon in 1..=nlon {
            for lat in 1..=nlat {
                landtypes[lon][lat] = (lon % 4 + 1) as i32;
            }
        }
        let refine = RefineConfig {
            refine_num_landtypes: true,
            th_num_landtypes: 1,
            ..RefineConfig::default()
        };
        let base_m = 4_444_000.0;

        let mut field = HField::uniform(nlon, nlat, base_m).unwrap();
        let applied = apply_landtype_basic_thresholds_from_source(
            &mut field,
            &landtypes,
            4,
            &refine,
            "earthmesh",
            base_m,
            3,
        )
        .unwrap();
        assert_eq!(applied, 1);

        // Every cell is heterogeneous at the two coarse levels and homogeneous
        // at the finest, so the field settles one level short of the target.
        let coarsest = base_m / 2.0;
        let finest = base_m / 8.0;
        let mut seen_refined = false;
        for i in 0..nlon {
            for j in 0..nlat {
                let h = field.get(i, j);
                assert!(
                    h <= coarsest + 1.0,
                    "cell {i},{j} left at {h}, coarser than one level"
                );
                assert!(
                h > finest - 1.0,
                "cell {i},{j} refined to {h}; the finest level sees one class and must not fire"
            );
                seen_refined |= h < base_m;
            }
        }
        assert!(seen_refined, "a heterogeneous map must refine somewhere");
    }

    #[test]
    fn streamed_landtype_basic_thresholds_match_dense_for_both_axis_orders() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_stream_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let longitude_major = vec![
            1_i8, 1, // HField bin (0, 0): two distinct land classes.
            2, 1, 1, 1, 1, 1, 0, 1, // HField bin (2, 0): 50% ocean.
            1, 1, 1, 1, 1, 9, // maxlc is land but excluded as a class.
        ];
        let dense = vec![
            vec![0, 0, 0],
            vec![0, 1, 1],
            vec![0, 2, 1],
            vec![0, 1, 1],
            vec![0, 1, 1],
            vec![0, 0, 1],
            vec![0, 1, 1],
            vec![0, 1, 1],
            vec![0, 1, 9],
        ];
        let refine = RefineConfig {
            refine_num_landtypes: true,
            th_num_landtypes: 1,
            refine_area_mainland: true,
            th_area_mainland: 0.75,
            refine_sea_ratio: true,
            th_sea_ratio: [0.4, 0.6],
            ..RefineConfig::default()
        };

        let mut expected = HField::uniform(4, 2, 100.0).unwrap();
        apply_landtype_basic_thresholds_from_source(
            &mut expected,
            &dense,
            9,
            &refine,
            "earthmesh",
            100.0,
            2,
        )
        .unwrap();

        for lat_lon in [false, true] {
            let path = root.join(if lat_lon { "lat_lon.nc" } else { "lon_lat.nc" });
            let mut file = crate::create_netcdf(&path).unwrap();
            file.add_dimension("longitude", 8).unwrap();
            file.add_dimension("latitude", 2).unwrap();
            let values = if lat_lon {
                let mut transposed = Vec::with_capacity(longitude_major.len());
                for j in 0..2 {
                    for i in 0..8 {
                        transposed.push(longitude_major[i * 2 + j]);
                    }
                }
                transposed
            } else {
                longitude_major.clone()
            };
            let dimensions = if lat_lon {
                &["latitude", "longitude"][..]
            } else {
                &["longitude", "latitude"][..]
            };
            file.add_variable::<i8>("landtype", dimensions)
                .unwrap()
                .put_values(&values, (.., ..))
                .unwrap();
            drop(file);

            let mut actual = HField::uniform(4, 2, 100.0).unwrap();
            let stats = read_landtype_source_for_hfield(&path, &actual, None).unwrap();
            let applied = apply_landtype_basic_thresholds_from_bins(
                &mut actual,
                &stats,
                &refine,
                "earthmesh",
                100.0,
                2,
                None,
                None,
            )
            .unwrap();

            assert_eq!(applied, 3);
            assert_eq!(actual.values(), expected.values());
            assert_eq!(actual.get(0, 1), 25.0, "north distinct/mainland thresholds");
            assert_eq!(actual.get(2, 1), 25.0, "north sea-ratio threshold");
            assert_eq!(actual.get(0, 0), 100.0, "south must remain coarse");
            assert_eq!(actual.get(1, 1), 100.0, "uniform land remains coarse");
        }
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_landtype_rows_follow_ascending_latitude_coordinate() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_ascending_lat_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("latitude", &["latitude"])
            .unwrap()
            .put_values(&[-45.0, 45.0], ..)
            .unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[0, 1, 0, 1, 0, 1, 0, 1], (.., ..))
            .unwrap();
        drop(file);

        let field = HField::uniform(4, 2, 100.0).unwrap();
        let bins = read_landtype_source_for_hfield(&path, &field, None).unwrap();
        for i in 0..4 {
            assert_eq!(bins.ocean_at(i * 2), 1, "south row {i}");
            assert_eq!(bins.land_at(i * 2 + 1), 1, "north row {i}");
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn regional_landtype_stream_reads_only_active_hfield_bins() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_regional_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 4).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1; 32], (.., ..))
            .unwrap();
        drop(file);

        let field = HField::uniform(8, 4, 100.0).unwrap();
        let domain = HfieldDomainMask::new(
            8,
            4,
            &GridRegion::Bbox {
                west: 0.0,
                east: 90.0,
                south: 0.0,
                north: 90.0,
            },
        );
        let bins = read_landtype_source_for_hfield(&path, &field, Some(&domain)).unwrap();

        assert_eq!(bins.total_samples(), 4);
        for i in 0..field.nlon() {
            for j in 0..field.nlat() {
                assert_eq!(
                    bins.total_at(i * field.nlat() + j),
                    usize::from(domain.is_active(i, j))
                );
            }
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn whole_row_bands_give_the_statistics_one_band_gives() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_threshold_bands_{}.nc",
            std::process::id()
        ));
        let (nlon, nlat) = (48usize, 24usize);
        let values: Vec<f64> = (0..nlon * nlat)
            .map(|k| ((k * 37 % 101) as f64).sin() * 50.0 + 100.0)
            .collect();
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("lat", nlat).unwrap();
        file.add_dimension("lon", nlon).unwrap();
        file.add_variable::<f64>("dem", &["lat", "lon"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(file);
        let file = crate::open_netcdf(&path).unwrap();
        // Otherwise the bands are never taken and this compares one read twice.
        assert!(netcdf_is_contiguous(&file.variable("dem").unwrap()));
        let field = HField::uniform(8, 4, 100.0).unwrap();
        let read = |rows: Option<usize>| {
            TEST_BAND_ROWS.with(|cell| cell.set(rows));
            let stats = read_threshold_stats_on_hfield_for_criteria(
                &file, "dem", &field, None, None, false,
            )
            .unwrap();
            TEST_BAND_ROWS.with(|cell| cell.set(None));
            stats
        };
        let one = read(None);
        for rows in [1, 5, 7] {
            let banded = read(Some(rows));
            assert_eq!(banded.samples, one.samples, "{rows} rows per band");
            for (a, b) in banded.mean.iter().zip(&one.mean) {
                assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{rows}: {a} {b}");
            }
            for (a, b) in banded.stddev.iter().zip(&one.stddev) {
                assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{rows}: {a} {b}");
            }
        }
        drop(file);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn the_water_class_follows_the_land_type_scheme() {
        // IGBP: 17 classes, 17 water. USGS 24-category: 16 water, 24 ice.
        assert_eq!(landtype_water_class(17), 17);
        assert_eq!(landtype_water_class(24), 16);
        assert_eq!(landtype_water_class(20), 16);
        // A source of its own keeps "the largest class is water".
        assert_eq!(landtype_water_class(9), 9);
    }

    #[test]
    fn a_usgs_mask_leaves_out_its_lakes_and_keeps_its_ice() {
        let root =
            std::env::temp_dir().join(format!("earthmesh_hfield_usgs_mask_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype_usgs.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[0, 2, 16, 24, 7, 7, 7, 7], (.., ..))
            .unwrap();
        drop(file);
        let mask = read_landtype_mask_source_for_hfield(&path).unwrap();
        assert!(mask.excludes(16), "USGS water bodies are not land");
        assert!(!mask.excludes(24), "USGS snow and ice is land");
        assert!(!mask.excludes(2));
        assert!(!mask.excludes(0), "other meshes keep the ocean");
        let land = support_landtype_mask(&path, true).unwrap();
        assert!(land.excludes(0), "a land mesh leaves the ocean out");
        assert!(land.excludes(16) && !land.excludes(24) && !land.excludes(2));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn landtype_global_maxlc_persistent_cache_hits_after_memory_cache_is_cleared() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_sidecar_hit_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1, 2, 9, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(file);

        assert_eq!(test_landtype_global_maxlc(&path), 9);
        let identity = clear_test_landtype_maxlc_memory_cache(&path);
        assert_eq!(test_landtype_maxlc_scan_count(&identity), 1);
        assert_eq!(test_landtype_global_maxlc(&path), 9);
        assert_eq!(test_landtype_maxlc_scan_count(&identity), 1);
        assert_eq!(
            read_landtype_maxlc_cache(&identity),
            Some(9),
            "the second lookup must be served by the exact persisted record"
        );
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[cfg(unix)]
    #[test]
    fn landtype_global_maxlc_cache_hits_when_source_directory_is_read_only() {
        use std::os::unix::fs::PermissionsExt;

        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_read_only_cache_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1, 2, 5, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(file);

        let identity = clear_test_landtype_maxlc_memory_cache(&path);
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let original_permissions = std::fs::metadata(&root).unwrap().permissions();
        let mut read_only = original_permissions.clone();
        read_only.set_mode(0o555);
        std::fs::set_permissions(&root, read_only).unwrap();

        assert_eq!(test_landtype_global_maxlc(&path), 5);
        clear_test_landtype_maxlc_memory_cache(&path);
        assert_eq!(test_landtype_global_maxlc(&path), 5);
        assert_eq!(
            test_landtype_maxlc_scan_count(&identity),
            1,
            "the persistent user cache must not depend on source-directory writes"
        );

        std::fs::set_permissions(&root, original_permissions).unwrap();
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn concurrent_landtype_maxlc_cache_writers_leave_one_valid_record() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_concurrent_cache_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        std::fs::write(&path, b"identity-only fixture").unwrap();
        let identity = landtype_maxlc_cache_identity(&path).unwrap().unwrap();
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));

        let writers = (0..4)
            .map(|_| {
                let identity = identity.clone();
                std::thread::spawn(move || write_landtype_maxlc_cache(&identity, 9))
            })
            .collect::<Vec<_>>();
        for writer in writers {
            writer.join().unwrap().unwrap();
        }

        assert_eq!(read_landtype_maxlc_cache(&identity), Some(9));
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn landtype_open_rejects_path_replacement_before_binding_cache_identity() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_open_identity_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        let replacement = root.join("replacement.nc");
        for (fixture, nlon) in [(&path, 4), (&replacement, 5)] {
            let mut file = crate::create_netcdf(fixture).unwrap();
            file.add_dimension("longitude", nlon).unwrap();
            file.add_dimension("latitude", 2).unwrap();
            file.add_variable::<i8>("landtype", &["longitude", "latitude"])
                .unwrap()
                .put_values(&vec![1_i8; nlon * 2], (.., ..))
                .unwrap();
        }

        let error = match open_landtype_netcdf_with(&path, |path| {
            std::fs::remove_file(path)?;
            std::fs::rename(&replacement, path)?;
            crate::open_netcdf(path).map_err(crate::netcdf_to_io_error)
        }) {
            Ok(_) => panic!("a replaced path must not be bound to the old cache identity"),
            Err(error) => error,
        };
        assert!(
            error.to_string().contains("changed while opening NetCDF"),
            "{error}"
        );

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn landtype_global_maxlc_persistent_cache_invalidates_when_source_identity_changes() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_sidecar_invalidate_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1, 2, 3, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(file);

        assert_eq!(test_landtype_global_maxlc(&path), 3);
        let old_identity = clear_test_landtype_maxlc_memory_cache(&path);
        let old_modified = std::fs::metadata(&path).unwrap().modified().unwrap();
        let mut file = netcdf::append(&path).unwrap();
        file.variable_mut("landtype")
            .unwrap()
            .put_value(7, (0, 0))
            .unwrap();
        drop(file);
        std::fs::File::options()
            .write(true)
            .open(&path)
            .unwrap()
            .set_modified(old_modified + std::time::Duration::from_secs(1))
            .unwrap();
        let new_identity = clear_test_landtype_maxlc_memory_cache(&path);
        assert_ne!(new_identity, old_identity);

        assert_eq!(test_landtype_global_maxlc(&path), 7);
        assert_eq!(test_landtype_maxlc_scan_count(&old_identity), 1);
        assert_eq!(test_landtype_maxlc_scan_count(&new_identity), 1);
        assert_eq!(read_landtype_maxlc_cache(&new_identity), Some(7));
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&new_identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn landtype_global_maxlc_recovers_exactly_from_a_corrupt_sidecar() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_sidecar_corrupt_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("landtype.nc");
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1, 2, 6, 1, 1, 1, 1, 1], (.., ..))
            .unwrap();
        drop(file);

        assert_eq!(test_landtype_global_maxlc(&path), 6);
        let identity = clear_test_landtype_maxlc_memory_cache(&path);
        std::fs::write(test_landtype_maxlc_cache_path(&identity), b"not valid json").unwrap();

        assert_eq!(test_landtype_global_maxlc(&path), 6);
        assert_eq!(test_landtype_maxlc_scan_count(&identity), 2);
        clear_test_landtype_maxlc_memory_cache(&path);
        assert_eq!(test_landtype_global_maxlc(&path), 6);
        assert_eq!(
            test_landtype_maxlc_scan_count(&identity),
            2,
            "the exact recovery scan must replace the corrupt sidecar"
        );
        let _ = std::fs::remove_file(test_landtype_maxlc_cache_path(&identity));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn regional_landtype_stream_excludes_the_global_not_local_maxlc() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_regional_maxlc_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 4).unwrap();
        let mut values = vec![1_i8; 32];
        values[0] = 9; // True global maxlc, outside the regional window.
        values[4 * 4] = 2; // Largest regional class; it must remain a valid class.
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(file);

        let field = HField::uniform(8, 4, 100.0).unwrap();
        let domain = HfieldDomainMask::new(
            8,
            4,
            &GridRegion::Bbox {
                west: 0.0,
                east: 90.0,
                south: 0.0,
                north: 90.0,
            },
        );
        let bins = read_landtype_source_for_hfield(&path, &field, Some(&domain)).unwrap();

        assert!(
            bins.contains_class(4 * field.nlat() + 3, 2),
            "a regional maximum is a valid class when a larger global maxlc exists"
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn subcell_region_without_active_hfield_centers_has_no_threshold_contribution() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_empty_subcell_region_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let landtype_path = root.join("landtype.nc");
        let mut landtype_file = crate::create_netcdf(&landtype_path).unwrap();
        landtype_file.add_dimension("longitude", 8).unwrap();
        landtype_file.add_dimension("latitude", 4).unwrap();
        landtype_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1_i8; 32], (.., ..))
            .unwrap();
        drop(landtype_file);

        let threshold_path = root.join("threshold.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 8).unwrap();
        threshold_file.add_dimension("latitude", 4).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1.0_f64; 32], (.., ..))
            .unwrap();
        drop(threshold_file);

        let field = HField::uniform(8, 4, 100.0).unwrap();
        let domain = HfieldDomainMask::new(
            8,
            4,
            &GridRegion::Bbox {
                west: 0.0,
                east: 1.0,
                south: 0.0,
                north: 1.0,
            },
        );
        assert!((0..field.nlon()).all(|i| (0..field.nlat()).all(|j| !domain.is_active(i, j))));

        let bins = read_landtype_source_for_hfield(&landtype_path, &field, Some(&domain)).unwrap();
        assert_eq!(bins.total_samples(), 0);

        let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
        let stats = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            None,
            Some(&domain),
        )
        .unwrap();
        assert_eq!(stats.mean, vec![0.0; field.nlon() * field.nlat()]);
        assert_eq!(stats.stddev, vec![0.0; field.nlon() * field.nlat()]);

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn streamed_landtype_columns_follow_wrapped_longitude_coordinate() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_longitude_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 4).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<f64>("longitude", &["longitude"])
            .unwrap()
            .put_values(&[0.0, 90.0, 180.0, 270.0], ..)
            .unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1, 1, 2, 2, 3, 3, 4, 9], (.., ..))
            .unwrap();
        drop(file);

        let field = HField::uniform(4, 2, 100.0).unwrap();
        let bins = read_landtype_source_for_hfield(&path, &field, None).unwrap();
        for (i, expected) in [3, 4, 1, 2].into_iter().enumerate() {
            assert!(bins.contains_class(i * 2 + 1, expected), "bin {i}");
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn landtype_basic_and_mask_readers_require_identifiable_axes() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_bad_axes_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("row", 4).unwrap();
        file.add_dimension("column", 2).unwrap();
        file.add_variable::<i8>("landtype", &["row", "column"])
            .unwrap()
            .put_values(&[1; 8], (.., ..))
            .unwrap();
        drop(file);

        let field = HField::uniform(4, 2, 100.0).unwrap();
        for error in [
            read_landtype_source_for_hfield(&path, &field, None).unwrap_err(),
            read_landtype_mask_source_for_hfield(&path).unwrap_err(),
        ] {
            assert!(
                error
                    .to_string()
                    .contains("identify longitude and latitude axes"),
                "{error}"
            );
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn nearest_threshold_fallback_keeps_maxlc_pixels_masked() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_nearest_mask_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("lai.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0, 1.0, 10.0, 1.0, 10.0, 1.0, 10.0, 1.0], (.., ..))
            .unwrap();
        drop(threshold_file);

        let mask_path = root.join("landtype.nc");
        let mut mask_file = crate::create_netcdf(&mask_path).unwrap();
        mask_file.add_dimension("longitude", 4).unwrap();
        mask_file.add_dimension("latitude", 2).unwrap();
        mask_file
            .add_variable::<f64>("latitude", &["latitude"])
            .unwrap()
            .put_values(&[-45.0, 45.0], ..)
            .unwrap();
        mask_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[0, 9, 0, 9, 0, 9, 0, 9], (.., ..))
            .unwrap();
        drop(mask_file);

        let mask = read_landtype_mask_source_for_hfield(&mask_path).unwrap();
        let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
        let field = HField::uniform(4, 4, 100.0).unwrap();
        let stats = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            Some(&mask),
            None,
        )
        .unwrap();
        assert_eq!(&stats.mean[..4], &[1.0, 1.0, 0.0, 0.0]);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn threshold_landtype_mask_skips_default_fill_pixels() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hfield_threshold_landtype_fill_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let threshold_path = root.join("lai.nc");
        let mut threshold_file = crate::create_netcdf(&threshold_path).unwrap();
        threshold_file.add_dimension("longitude", 4).unwrap();
        threshold_file.add_dimension("latitude", 2).unwrap();
        threshold_file
            .add_variable::<f64>("lai", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[10.0; 8], (.., ..))
            .unwrap();
        drop(threshold_file);

        let mask_path = root.join("landtype.nc");
        let mut mask_file = crate::create_netcdf(&mask_path).unwrap();
        mask_file.add_dimension("longitude", 4).unwrap();
        mask_file.add_dimension("latitude", 2).unwrap();
        let mut landtype = mask_file
            .add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap();
        for i in 0..4 {
            landtype.put_value(9, (i, 0)).unwrap();
        }
        drop(mask_file);

        let mask = read_landtype_mask_source_for_hfield(&mask_path).unwrap();
        let threshold_file = crate::open_netcdf(&threshold_path).unwrap();
        let field = HField::uniform(4, 2, 100.0).unwrap();
        let stats = read_threshold_stats_on_hfield_masked(
            &threshold_file,
            "lai",
            &field,
            Some(&mask),
            None,
        )
        .unwrap();
        assert_eq!(stats.mean, vec![0.0; 8]);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn calculated_mask_scopes_only_thresholds_before_composition() {
        let root = std::env::temp_dir().join(format!("hfield_cal_mask_{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let mask = root.join("mask.nml");
        std::fs::write(&mask, "bbox_num = 1\nbbox_refine = 0\n0 90 90 0\n").unwrap();
        let land = root.join("land.nc");
        let mut file = crate::create_netcdf(&land).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        let mut values = [1_i8; 16];
        values[0] = 0;
        values[8] = 0;
        values[15] = 2;
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(file);
        let refine = RefineConfig {
            refine_cal: true,
            max_iter_cal: 1,
            refine_sea_ratio: true,
            th_sea_ratio: [0.4, 0.6],
            mask_refine_cal_type: "bbox".into(),
            mask_refine_cal_fprefix: mask.display().to_string(),
            ..RefineConfig::default()
        };
        let config = EarthmeshConfig {
            landtype_file: land.display().to_string(),
            ..EarthmeshConfig::default()
        };
        let options = HfieldRefineOptions {
            g: 10.0,
            base_m: Some(four_by_two_parent_m()),
            nlon: 4,
            nlat: 2,
            ..HfieldRefineOptions::default()
        };
        let specified = [RefinementRegion::Bbox {
            west_degrees: -90.0,
            east_degrees: 0.0,
            south_degrees: 0.0,
            north_degrees: 90.0,
            level: 1,
        }];
        let field = build_composed_hfield(
            &specified,
            &refine,
            "landmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            None,
        )
        .unwrap();
        assert_eq!(
            field.get(2, 1),
            four_by_two_parent_m() / 2.0,
            "in-mask sea-ratio criterion still works on land"
        );
        assert_eq!(
            field.get(0, 1),
            four_by_two_parent_m(),
            "distant out-of-mask hotspot is ignored"
        );
        assert_eq!(
            field.get(1, 1),
            four_by_two_parent_m() / 2.0,
            "specified source outside threshold mask survives"
        );
        let domain = GridRegion::Bbox {
            west: -180.0,
            east: -1.0,
            south: 0.0,
            north: 90.0,
        };
        let field = build_composed_hfield(
            &specified,
            &refine,
            "landmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            Some(&domain),
        )
        .unwrap();
        assert_eq!(
            field.get(2, 1),
            four_by_two_parent_m(),
            "output-domain support centers do not include the eastern threshold hotspot"
        );
        assert_eq!(
            field.get(1, 1),
            four_by_two_parent_m() / 2.0,
            "specified source inside output domain survives the empty threshold-mask intersection"
        );
        // A real mask with no raster sample centers must not become global.
        std::fs::write(&mask, "bbox_num = 1\nbbox_refine = 0\n1 2 2 1\n").unwrap();
        let field = build_composed_hfield(
            &[],
            &refine,
            "landmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            None,
        )
        .unwrap();
        assert!(field
            .level_map(four_by_two_parent_m(), 1)
            .unwrap()
            .iter()
            .all(|&level| level == 0));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn composed_hfield_reads_landtype_basic_sources_without_regions() {
        let path = std::env::temp_dir().join(format!(
            "earthmesh_hfield_landtype_basic_{}.nc",
            std::process::id()
        ));
        let _ = std::fs::remove_file(&path);
        let values = vec![1_i8, 1, 2, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1];
        let mut file = crate::create_netcdf(&path).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 2).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&values, (.., ..))
            .unwrap();
        drop(file);

        let refine = RefineConfig {
            refine_cal: true,
            max_iter_cal: 1,
            refine_sea_ratio: true,
            th_sea_ratio: [0.4, 0.6],
            ..RefineConfig::default()
        };
        let config = EarthmeshConfig {
            landtype_file: path.display().to_string(),
            ..EarthmeshConfig::default()
        };
        let options = HfieldRefineOptions {
            g: 10.0,
            max_level: Some(1),
            base_m: Some(four_by_two_parent_m()),
            geographic_origin: None,
            nlon: 4,
            nlat: 2,
            explicit_raster_shape: true,
            target_cells_geojson: None,
            target_levels_json: None,
        };

        let field = build_composed_hfield(
            &[],
            &refine,
            "oceanmesh",
            Some(&config),
            four_by_two_parent_m(),
            &options,
            1,
            None,
        )
        .unwrap();

        assert_eq!(field.get(2, 1), four_by_two_parent_m() / 2.0);
        assert_eq!(
            field.get(1, 1),
            four_by_two_parent_m() / 2.0,
            "whole source-support footprint projects west of its ocean sample too"
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn regional_domain_discards_unrelated_global_hfield_demand() {
        let mut field = HField::uniform(360, 180, 25.0).unwrap();
        let domain = GridRegion::Bbox {
            west: 108.0,
            east: 120.0,
            south: 18.0,
            north: 26.0,
        };

        constrain_hfield_to_domain(&mut field, Some(&domain), 100.0, 0.2).unwrap();

        assert_eq!(field.level_at(114.0, 22.0, 100.0, 2), 2);
        assert_eq!(field.level_at(8.5, 43.8, 100.0, 2), 0);
    }

    #[test]
    fn regional_thresholds_are_scoped_before_gradient_limiting() {
        let mut field = HField::uniform(360, 180, 100_000.0).unwrap();
        let domain = GridRegion::Bbox {
            west: 108.0,
            east: 120.0,
            south: 18.0,
            north: 26.0,
        };
        let domain = HfieldDomainMask::new(360, 180, &domain);
        min_with_bool_matrix(&mut field, &vec![true; 360 * 180], 25_000.0, Some(&domain));
        field.limit_gradient(0.2).unwrap();

        assert_eq!(field.level_at(114.0, 22.0, 100_000.0, 2), 2);
        assert_eq!(field.level_at(8.5, 43.8, 100_000.0, 2), 0);
    }

    #[test]
    fn regional_specified_sources_are_scoped_before_gradient_limiting() {
        let domain = GridRegion::Bbox {
            west: 108.0,
            east: 120.0,
            south: 18.0,
            north: 26.0,
        };
        let outside = RefinementRegion::Circle {
            center: LonLatDegrees::new(107.0, 22.0),
            radius_meters: 50_000.0,
            level: 2,
        };
        let field = build_hfield_from_regions_in_domain(
            &[outside],
            100_000.0,
            0.2,
            360,
            180,
            Some(&HfieldDomainMask::new(360, 180, &domain)),
        )
        .unwrap();

        assert_eq!(field.level_at(108.5, 22.5, 100_000.0, 2), 0);
    }
}
