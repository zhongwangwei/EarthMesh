//! Smooth continuous target cell-size field `h*(x)` for `DensityScvt`.
//!
//! Builds a gradient-limited spherical size field from a `RasterLevelField`,
//! smooths its transition shoulders in `log h` without ever coarsening refined
//! cells, and provides bilinear spherical lookup `h_at(p)` plus the SCVT
//! density `rho_at(p) = (h_base / h_at(p))^4`.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::f64::consts::PI;

use rayon::prelude::*;

use crate::mother_geometry::P;
use crate::requirement::RasterLevelField;

/// Continuous Lipschitz-limited target spacing (unit-sphere radians).
pub(crate) struct SmoothSizeField {
    nlon: usize,
    nlat: usize,
    #[cfg(test)]
    pub(crate) h_base: f64,
    pub(crate) h_crystal: f64,
    pub(crate) a_base: f64,
    gradation: f64,
    refined_alpha: f64,
    /// Smoothed cell size per raster cell (row-major from south-west).
    size: Vec<f64>,
    /// Precomputed `size[k].ln()` for allocation- and `ln()`-free bilinear lookups.
    log_size: Vec<f64>,
    log_h_crystal: f64,
    last_calibrated_target: Option<usize>,
    last_bg_scale: f64,
    applied_bg_scale: Option<f64>,
    /// Unsmoothed upper bound per raster cell (never coarsened past this).
    raw_cap: Vec<f64>,
    /// True where the raster requested level > 0 (never coarsened by calibration).
    is_refined: Vec<bool>,
}

#[cfg(test)]
#[inline]
pub(crate) fn raster_cell_center(nlon: usize, nlat: usize, i: usize, j: usize) -> P {
    let lat = (-90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64).to_radians();
    let lon = (-180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64).to_radians();
    let cl = lat.cos();
    [cl * lon.cos(), cl * lon.sin(), lat.sin()]
}

#[inline]
fn arc_dist(a: P, b: P) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    let chord = (dx * dx + dy * dy + dz * dz).sqrt();
    2.0 * (0.5 * chord).min(1.0).asin()
}

impl SmoothSizeField {
    /// Build a smooth size field on the unit sphere for requested base
    /// subdivision `base_nxp` initialized on a slightly finer crystalline
    /// mother grid `crystal_base_nxp`.
    ///
    /// `a_base` / `h_base` stay tied to `base_nxp` for exact level
    /// certification, while `h_crystal` gives refined cells built-in area
    /// headroom from step 0.
    pub(crate) fn new(
        raster: &RasterLevelField,
        base_nxp: usize,
        crystal_base_nxp: usize,
        refined_alpha: f64,
        gradation_rings_per_level: usize,
    ) -> Self {
        Self::new_with_gradation_mult(
            raster,
            base_nxp,
            crystal_base_nxp,
            refined_alpha,
            gradation_rings_per_level,
            8.4,
            28.5,
        )
    }

    pub(crate) fn new_with_gradation_mult(
        raster: &RasterLevelField,
        base_nxp: usize,
        crystal_base_nxp: usize,
        refined_alpha: f64,
        gradation_rings_per_level: usize,
        rings_mult: f64,
        min_rings: f64,
    ) -> Self {
        let n0 = base_nxp.max(1) as f64;
        let a_base = 4.0 * PI / (10.0 * n0 * n0 + 2.0);
        #[cfg(test)]
        let h_base = a_base.sqrt();
        let nc = crystal_base_nxp.max(1) as f64;
        let a_crystal = 4.0 * PI / (10.0 * nc * nc + 2.0);
        let h_crystal = a_crystal.sqrt();
        let (nlon, nlat) = (raster.nlon(), raster.nlat());
        let levels = raster.levels();

        // Gradation slope g = ln(2) / max(min_rings, rings_mult * rings_per_level), clamped to [0.012, 0.080].
        let rings = (gradation_rings_per_level.max(1) as f64 * rings_mult).max(min_rings);
        let gradation = (2.0_f64.ln() / rings).clamp(0.012, 0.080);

        let is_refined: Vec<bool> = levels.iter().map(|&level| level > 0).collect();
        let raw_cap: Vec<f64> = levels
            .iter()
            .map(|&level| {
                if level == 0 {
                    h_crystal
                } else {
                    (refined_alpha * h_crystal * 2.0_f64.powi(-(level.min(60) as i32)))
                        .min(h_crystal)
                }
            })
            .collect();

        let mut field = Self {
            nlon,
            nlat,
            #[cfg(test)]
            h_base,
            h_crystal,
            a_base,
            gradation,
            refined_alpha,
            size: raw_cap.clone(),
            log_size: vec![0.0; raw_cap.len()],
            log_h_crystal: h_crystal.ln(),
            last_calibrated_target: None,
            last_bg_scale: 1.0,
            applied_bg_scale: Some(1.0),
            raw_cap,
            is_refined,
        };
        field.enforce_lipschitz_and_smooth(h_crystal);
        field
    }

    /// Tighten the target size around raster cells that failed requirements.
    /// Caller should invoke `calibrate_background_for_cell_count` afterward so
    /// extra resolution is borrowed gently from `L = 0` far-field cells.
    pub(crate) fn tighten_cells(&mut self, cells: &[usize], factor: f64) {
        self.last_calibrated_target = None;
        self.applied_bg_scale = None;
        for &idx in cells {
            if idx < self.raw_cap.len() {
                let next = self.raw_cap[idx] * factor;
                if next < self.raw_cap[idx] {
                    self.raw_cap[idx] = next;
                    self.is_refined[idx] = true;
                }
            }
        }
    }

    fn build_coarse_proxy(&self, stride: usize) -> Self {
        let k = stride.max(2);
        let c_nlon = self.nlon.div_ceil(k);
        let c_nlat = self.nlat.div_ceil(k);
        let mut raw_cap = vec![self.h_crystal; c_nlon * c_nlat];
        let mut is_refined = vec![false; c_nlon * c_nlat];
        for cj in 0..c_nlat {
            let j0 = cj * k;
            let j1 = (j0 + k).min(self.nlat);
            for ci in 0..c_nlon {
                let i0 = ci * k;
                let i1 = (i0 + k).min(self.nlon);
                let mut best = f64::INFINITY;
                let mut any_ref = false;
                for j in j0..j1 {
                    let row = j * self.nlon;
                    for i in i0..i1 {
                        let idx = row + i;
                        best = best.min(self.raw_cap[idx]);
                        any_ref |= self.is_refined[idx];
                    }
                }
                let cidx = cj * c_nlon + ci;
                raw_cap[cidx] = best;
                is_refined[cidx] = any_ref;
            }
        }
        Self {
            nlon: c_nlon,
            nlat: c_nlat,
            #[cfg(test)]
            h_base: self.h_base,
            h_crystal: self.h_crystal,
            a_base: self.a_base,
            gradation: self.gradation,
            refined_alpha: self.refined_alpha,
            size: raw_cap.clone(),
            log_size: vec![0.0; raw_cap.len()],
            log_h_crystal: self.log_h_crystal,
            last_calibrated_target: None,
            last_bg_scale: 1.0,
            applied_bg_scale: None,
            raw_cap,
            is_refined,
        }
    }

    /// Self-consistent Gersho calibration: bisects background scale
    /// `bg_scale in [0.55, 1.45]` on `L = 0` cells while keeping every `L > 0`
    /// (and tightened border) cell's `raw_cap` strictly unchanged, targeting
    /// `predicted_cell_count() ~= 0.98 * target_cells`.
    pub(crate) fn calibrate_background_for_cell_count(&mut self, target_cells: usize) -> f64 {
        if self.last_calibrated_target == Some(target_cells) {
            return self.last_bg_scale;
        }
        let goal = (0.98 * target_cells as f64).round().max(12.0) as usize;
        let tol = (goal / 400).max(2) as isize;
        let mut lo = 0.55_f64;
        let mut hi = 1.45_f64;

        // First check scale = 1.0 (reusing existing smooth field when valid).
        if self.applied_bg_scale != Some(1.0) {
            self.enforce_lipschitz_and_smooth(self.h_crystal);
            self.applied_bg_scale = Some(1.0);
        }
        let pred_one = self.predicted_cell_count();
        if (pred_one as isize - goal as isize).abs() <= tol {
            self.last_calibrated_target = Some(target_cells);
            self.last_bg_scale = 1.0;
            return 1.0;
        }

        // Larger bg_scale -> larger h in L=0 -> smaller predicted_cell_count.
        // Short-circuit immediately when clamped at either bound (2 evals instead of 14).
        if pred_one < goal {
            self.enforce_lipschitz_and_smooth(lo * self.h_crystal);
            self.applied_bg_scale = Some(lo);
            let pred_lo = self.predicted_cell_count();
            if pred_lo <= goal || (pred_lo as isize - goal as isize).abs() <= tol {
                self.last_calibrated_target = Some(target_cells);
                self.last_bg_scale = lo;
                return lo;
            }
            hi = 1.0;
        } else {
            self.enforce_lipschitz_and_smooth(hi * self.h_crystal);
            self.applied_bg_scale = Some(hi);
            let pred_hi = self.predicted_cell_count();
            if pred_hi >= goal || (pred_hi as isize - goal as isize).abs() <= tol {
                self.last_calibrated_target = Some(target_cells);
                self.last_bg_scale = hi;
                return hi;
            }
            lo = 1.0;
        }

        let mut chosen = 0.5 * (lo + hi);
        let mut already_computed = false;
        if self.nlon * self.nlat > 518_400 {
            let stride = (self.nlat / 360).max(2);
            let mut proxy = self.build_coarse_proxy(stride);
            for _ in 0..12 {
                let mid = 0.5 * (lo + hi);
                proxy.enforce_lipschitz_and_smooth(mid * proxy.h_crystal);
                let pred = proxy.predicted_cell_count();
                if (pred as isize - goal as isize).abs() <= tol || hi - lo < 1.0e-3 {
                    chosen = mid;
                    break;
                }
                if pred > goal {
                    lo = mid;
                } else {
                    hi = mid;
                }
                chosen = 0.5 * (lo + hi);
            }
        } else {
            for _ in 0..13 {
                let mid = 0.5 * (lo + hi);
                self.enforce_lipschitz_and_smooth(mid * self.h_crystal);
                self.applied_bg_scale = Some(mid);
                let pred = self.predicted_cell_count();
                if (pred as isize - goal as isize).abs() <= tol || hi - lo < 1.0e-3 {
                    chosen = mid;
                    already_computed = true;
                    break;
                }
                if pred > goal {
                    lo = mid;
                } else {
                    hi = mid;
                }
                chosen = 0.5 * (lo + hi);
            }
        }
        if !already_computed {
            self.enforce_lipschitz_and_smooth(chosen * self.h_crystal);
            self.applied_bg_scale = Some(chosen);
        }
        self.last_calibrated_target = Some(target_cells);
        self.last_bg_scale = chosen;
        chosen
    }

    #[inline]
    fn dilate_tile_mask(src: &[bool], ntx: usize, nty: usize, dst: &mut [bool]) {
        dst.fill(false);
        for ty in 0..nty {
            for tx in 0..ntx {
                if !src[ty * ntx + tx] {
                    continue;
                }
                for dty in [-1i64, 0, 1] {
                    let yy = ty as i64 + dty;
                    if yy < 0 || yy >= nty as i64 {
                        continue;
                    }
                    let row = (yy as usize) * ntx;
                    for dtx in [-1i64, 0, 1] {
                        let xx = (tx as i64 + dtx).rem_euclid(ntx as i64) as usize;
                        dst[row + xx] = true;
                    }
                }
            }
        }
    }

    fn enforce_lipschitz_and_smooth(&mut self, bg_cap: f64) {
        const TILE: usize = 16;
        let nlon = self.nlon;
        let nlat = self.nlat;
        let len = self.size.len();
        let ntx = nlon.div_ceil(TILE);
        let nty = nlat.div_ceil(TILE);
        let ntiles = ntx * nty;
        let gradation = self.gradation;
        let raw_cap_cal: Vec<f64> = self
            .raw_cap
            .iter()
            .zip(self.is_refined.iter())
            .map(|(&cap, &refined)| if refined { cap } else { bg_cap })
            .collect();
        // Pre-Dijkstra spherical min-dilation rounds the inner transition shoulder
        // outward by ~1.5 deg so unclamped log(h) smoothing stays below the
        // requirement cap inside refined zones with no C^0 cliff.
        let dlat_rad = PI / nlat as f64;
        let dilate_steps = ((0.026 / dlat_rad).round() as usize).clamp(1, 3);
        let mut tile_non_bg = vec![false; ntiles];
        for j in 0..nlat {
            let ty_base = (j / TILE) * ntx;
            let row = j * nlon;
            for i in 0..nlon {
                if raw_cap_cal[row + i] < bg_cap {
                    tile_non_bg[ty_base + i / TILE] = true;
                }
            }
        }
        let mut next_tile_non_bg = vec![false; ntiles];
        let mut dilated = raw_cap_cal.clone();
        let mut dilate_next = vec![bg_cap; len];
        let use_par_tiles = len >= 131_072;
        for _ in 0..dilate_steps {
            Self::dilate_tile_mask(&tile_non_bg, ntx, nty, &mut next_tile_non_bg);
            let active_mask = &next_tile_non_bg;
            let run_tile_row = |ty: usize, out_chunk: &mut [f64]| {
                let j_start = ty * TILE;
                let chunk_rows = out_chunk.len() / nlon;
                let t_row = ty * ntx;
                for tx in 0..ntx {
                    if !active_mask[t_row + tx] {
                        continue;
                    }
                    let i_start = tx * TILE;
                    let i_end = (i_start + TILE).min(nlon);
                    for local_j in 0..chunk_rows {
                        let j = j_start + local_j;
                        let out_row = &mut out_chunk[local_j * nlon..(local_j + 1) * nlon];
                        let row_base = j * nlon;
                        for (i, out_val) in out_row.iter_mut().enumerate().take(i_end).skip(i_start)
                        {
                            let idx = row_base + i;
                            let mut best = dilated[idx];
                            for dj in [-1i64, 0, 1] {
                                let jj = j as i64 + dj;
                                if jj < 0 || jj >= nlat as i64 {
                                    continue;
                                }
                                let ju = jj as usize;
                                for di in [-1i64, 0, 1] {
                                    if di == 0 && dj == 0 {
                                        continue;
                                    }
                                    let iu = (i as i64 + di).rem_euclid(nlon as i64) as usize;
                                    best = best.min(dilated[ju * nlon + iu]);
                                }
                            }
                            *out_val = best;
                        }
                    }
                }
            };
            if use_par_tiles {
                dilate_next
                    .par_chunks_mut(nlon * TILE)
                    .enumerate()
                    .for_each(|(ty, out_chunk)| run_tile_row(ty, out_chunk));
            } else {
                dilate_next
                    .chunks_mut(nlon * TILE)
                    .enumerate()
                    .for_each(|(ty, out_chunk)| run_tile_row(ty, out_chunk));
            }
            std::mem::swap(&mut dilated, &mut dilate_next);
            std::mem::swap(&mut tile_non_bg, &mut next_tile_non_bg);
        }
        self.size.copy_from_slice(&dilated);

        // Precompute cell centers along rows to avoid repeated trig inside Dijkstra.
        let mut cos_lat = Vec::with_capacity(nlat);
        let mut sin_lat = Vec::with_capacity(nlat);
        for j in 0..nlat {
            let lat = (-90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64).to_radians();
            cos_lat.push(lat.cos());
            sin_lat.push(lat.sin());
        }
        let mut cos_lon = Vec::with_capacity(nlon);
        let mut sin_lon = Vec::with_capacity(nlon);
        for i in 0..nlon {
            let lon = (-180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64).to_radians();
            cos_lon.push(lon.cos());
            sin_lon.push(lon.sin());
        }
        let center_of = |i: usize, j: usize| -> P {
            [cos_lat[j] * cos_lon[i], cos_lat[j] * sin_lon[i], sin_lat[j]]
        };

        // Precompute latitude-invariant 8-neighbor gradation step lengths
        // (rotational symmetry in longitude eliminates `arc_dist`/`asin`/`sqrt` from Dijkstra).
        let mut grad_step = vec![[0.0_f64; 9]; nlat];
        for (j, row_steps) in grad_step.iter_mut().enumerate() {
            let here = center_of(0, j);
            for dj in [-1i64, 0, 1] {
                let jj = j as i64 + dj;
                if jj < 0 || jj >= nlat as i64 {
                    continue;
                }
                let ju = jj as usize;
                for di in [-1i64, 0, 1] {
                    if di == 0 && dj == 0 {
                        continue;
                    }
                    let iu = di.rem_euclid(nlon as i64) as usize;
                    let dir_idx = ((dj + 1) as usize) * 3 + (di + 1) as usize;
                    row_steps[dir_idx] = gradation * arc_dist(here, center_of(iu, ju));
                }
            }
        }

        // Spherical 8-neighbor Lipschitz Dijkstra limiter:
        // h[nb] <= h[u] + g * arc(u, nb), keeping cell-scale dh/dr uniform across
        // the entire transition zone.
        let mut heap: BinaryHeap<Reverse<(u64, usize)>> = self
            .size
            .iter()
            .enumerate()
            .filter(|(_, &h)| h < bg_cap)
            .map(|(idx, &h)| Reverse((h.to_bits(), idx)))
            .collect();

        while let Some(Reverse((bits, idx))) = heap.pop() {
            let h = f64::from_bits(bits);
            if h > self.size[idx] {
                continue;
            }
            let (i, j) = (idx % nlon, idx / nlon);
            let steps_j = &grad_step[j];
            for dj in [-1i64, 0, 1] {
                let jj = j as i64 + dj;
                if jj < 0 || jj >= nlat as i64 {
                    continue;
                }
                let row_base = (jj as usize) * nlon;
                let dj_off = ((dj + 1) as usize) * 3;
                for di in [-1i64, 0, 1] {
                    if di == 0 && dj == 0 {
                        continue;
                    }
                    let iu = if di < 0 {
                        if i == 0 {
                            nlon - 1
                        } else {
                            i - 1
                        }
                    } else if di > 0 {
                        if i + 1 >= nlon {
                            0
                        } else {
                            i + 1
                        }
                    } else {
                        i
                    };
                    let other = row_base + iu;
                    let cand = h + steps_j[dj_off + (di + 1) as usize];
                    if cand < self.size[other] {
                        self.size[other] = cand;
                        heap.push(Reverse((cand.to_bits(), other)));
                    }
                }
            }
        }

        // Exact active-tile windowed metric-adaptive log(h) spherical diffusion:
        // outer sigma ~= 6.5 deg (~7 coarse cells), scaled locally by
        // (h / h_crystal)^1.15 so refined inner shoulders stay smooth without
        // triggering post-diffusion clamping. Pixels outside the expanding
        // halo around non-background tiles remain identically `log_bg`.
        let dlat_deg = 180.0 / nlat as f64;
        let max_smooth = if nlat > 720 { 180.0 } else { 360.0 };
        let smooth_passes = (2.0 * (6.5 / dlat_deg).powi(2))
            .round()
            .clamp(12.0, max_smooth) as usize;
        let h_c_inv = 1.0 / self.h_crystal.max(1.0e-12);
        let log_bg = bg_cap.ln();

        tile_non_bg.fill(false);
        for j in 0..nlat {
            let ty_base = (j / TILE) * ntx;
            let row = j * nlon;
            for i in 0..nlon {
                let idx = row + i;
                if self.size[idx] < bg_cap || self.is_refined[idx] {
                    tile_non_bg[ty_base + i / TILE] = true;
                }
            }
        }

        let base_alpha = (bg_cap * h_c_inv).clamp(0.12, 1.0).powf(1.15);
        let mut alpha_loc = vec![base_alpha; len];
        let mut log_h = vec![log_bg; len];
        let mut next_log = vec![log_bg; len];
        for ty in 0..nty {
            let t_row = ty * ntx;
            let j_start = ty * TILE;
            let j_end = (j_start + TILE).min(nlat);
            for tx in 0..ntx {
                if !tile_non_bg[t_row + tx] {
                    continue;
                }
                let i_start = tx * TILE;
                let i_end = (i_start + TILE).min(nlon);
                for j in j_start..j_end {
                    let row = j * nlon;
                    for i in i_start..i_end {
                        let idx = row + i;
                        let sz = self.size[idx];
                        if sz < bg_cap {
                            alpha_loc[idx] = (sz * h_c_inv).clamp(0.12, 1.0).powf(1.15);
                            log_h[idx] = sz.ln();
                        } else {
                            alpha_loc[idx] = (bg_cap * h_c_inv).clamp(0.12, 1.0).powf(1.15);
                        }
                    }
                }
            }
        }

        let rows_per_chunk = TILE;
        let chunk_len = nlon * rows_per_chunk;
        let mut dilate_stride = TILE;
        if !nlon.is_multiple_of(TILE) {
            dilate_stride = dilate_stride.min(nlon % TILE);
        }
        if !nlat.is_multiple_of(TILE) {
            dilate_stride = dilate_stride.min(nlat % TILE);
        }
        let dilate_stride = dilate_stride.max(1);
        let mut active_tile_count = tile_non_bg.iter().filter(|&&b| b).count();
        for pass in 0..smooth_passes {
            if active_tile_count == 0 {
                break;
            }
            let use_full_grid = active_tile_count * 2 >= ntiles;
            let dilated_this_pass = !use_full_grid && pass % dilate_stride == 0;
            if dilated_this_pass {
                Self::dilate_tile_mask(&tile_non_bg, ntx, nty, &mut next_tile_non_bg);
                active_tile_count = next_tile_non_bg.iter().filter(|&&b| b).count();
            }
            let active_mask = if dilated_this_pass {
                &next_tile_non_bg
            } else {
                &tile_non_bg
            };
            next_log
                .par_chunks_mut(chunk_len)
                .enumerate()
                .for_each(|(ty, out_chunk)| {
                    let j_start = ty * rows_per_chunk;
                    let chunk_rows = out_chunk.len() / nlon;
                    if use_full_grid {
                        for local_j in 0..chunk_rows {
                            let j = j_start + local_j;
                            let out_row = &mut out_chunk[local_j * nlon..(local_j + 1) * nlon];
                            for (i, out_val) in out_row.iter_mut().enumerate() {
                                let idx = j * nlon + i;
                                let c_log = log_h[idx];
                                let i_prev = if i == 0 { nlon - 1 } else { i - 1 };
                                let i_next = if i + 1 >= nlon { 0 } else { i + 1 };
                                let mut sum = 2.0 * c_log;
                                let mut w_sum = 2.0_f64;
                                for dj in [-1i64, 0, 1] {
                                    let jj = j as i64 + dj;
                                    if jj < 0 || jj >= nlat as i64 {
                                        continue;
                                    }
                                    let ju = jj as usize;
                                    let lat_w = cos_lat[ju].max(1.0e-3);
                                    let row_base = ju * nlon;
                                    for (di, iu) in [(-1i64, i_prev), (0, i), (1, i_next)] {
                                        if di == 0 && dj == 0 {
                                            continue;
                                        }
                                        let w = if di == 0 || dj == 0 {
                                            lat_w
                                        } else {
                                            0.5 * lat_w
                                        };
                                        sum += w * log_h[row_base + iu];
                                        w_sum += w;
                                    }
                                }
                                let avg = sum / w_sum;
                                let blended = c_log + alpha_loc[idx] * (avg - c_log);
                                *out_val = blended.min(log_bg);
                            }
                        }
                    } else {
                        let t_row = ty * ntx;
                        for tx in 0..ntx {
                            if !active_mask[t_row + tx] {
                                continue;
                            }
                            let i_start = tx * TILE;
                            let i_end = (i_start + TILE).min(nlon);
                            for local_j in 0..chunk_rows {
                                let j = j_start + local_j;
                                let out_row = &mut out_chunk[local_j * nlon..(local_j + 1) * nlon];
                                let row_idx = j * nlon;
                                for (i, out_val) in
                                    out_row.iter_mut().enumerate().take(i_end).skip(i_start)
                                {
                                    let idx = row_idx + i;
                                    let c_log = log_h[idx];
                                    let i_prev = if i == 0 { nlon - 1 } else { i - 1 };
                                    let i_next = if i + 1 >= nlon { 0 } else { i + 1 };
                                    let mut sum = 2.0 * c_log;
                                    let mut w_sum = 2.0_f64;
                                    for dj in [-1i64, 0, 1] {
                                        let jj = j as i64 + dj;
                                        if jj < 0 || jj >= nlat as i64 {
                                            continue;
                                        }
                                        let ju = jj as usize;
                                        let lat_w = cos_lat[ju].max(1.0e-3);
                                        let row_base = ju * nlon;
                                        for (di, iu) in [(-1i64, i_prev), (0, i), (1, i_next)] {
                                            if di == 0 && dj == 0 {
                                                continue;
                                            }
                                            let w = if di == 0 || dj == 0 {
                                                lat_w
                                            } else {
                                                0.5 * lat_w
                                            };
                                            sum += w * log_h[row_base + iu];
                                            w_sum += w;
                                        }
                                    }
                                    let avg = sum / w_sum;
                                    let blended = c_log + alpha_loc[idx] * (avg - c_log);
                                    *out_val = blended.min(log_bg);
                                }
                            }
                        }
                    }
                });
            std::mem::swap(&mut log_h, &mut next_log);
            if dilated_this_pass {
                std::mem::swap(&mut tile_non_bg, &mut next_tile_non_bg);
            }
        }

        // Post-smoothing exp(), safety ceiling, and log_size update only on active tiles
        // (inactive tiles stay identically bg_cap / log_bg).
        self.size.fill(bg_cap);
        self.log_size.resize(len, log_bg);
        self.log_size.fill(log_bg);
        let safety_mult = (0.986 / self.refined_alpha.max(0.5)).clamp(1.0, 1.07);
        let write_all = active_tile_count * 2 >= ntiles;
        for ty in 0..nty {
            let t_row = ty * ntx;
            let j_start = ty * TILE;
            let j_end = (j_start + TILE).min(nlat);
            for tx in 0..ntx {
                if !write_all && !tile_non_bg[t_row + tx] {
                    continue;
                }
                let i_start = tx * TILE;
                let i_end = (i_start + TILE).min(nlon);
                for j in j_start..j_end {
                    let row = j * nlon;
                    for i in i_start..i_end {
                        let idx = row + i;
                        let lh = log_h[idx];
                        let mut sz = lh.exp();
                        if self.is_refined[idx] {
                            sz = sz.min(raw_cap_cal[idx] * safety_mult);
                        }
                        self.size[idx] = sz;
                        self.log_size[idx] = if (sz.ln() - lh).abs() <= 1.0e-15 {
                            lh
                        } else {
                            sz.ln()
                        };
                    }
                }
            }
        }
    }

    #[inline]
    pub(crate) fn nlon(&self) -> usize {
        self.nlon
    }

    #[inline]
    pub(crate) fn nlat(&self) -> usize {
        self.nlat
    }

    /// Ratio of coarsest to finest smoothed target spacing across the sphere.
    #[inline]
    pub(crate) fn contrast_ratio(&self) -> f64 {
        let mut lo = f64::INFINITY;
        let mut hi = 0.0_f64;
        for &h in &self.size {
            if h.is_finite() && h > 0.0 {
                lo = lo.min(h);
                hi = hi.max(h);
            }
        }
        if lo.is_finite() && lo > 0.0 && hi > 0.0 {
            (hi / lo).max(1.0)
        } else {
            1.0
        }
    }

    /// Minimum and maximum positive smoothed target spacing across the sphere.
    #[inline]
    pub(crate) fn h_min_max(&self) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = 0.0_f64;
        for &h in &self.size {
            if h.is_finite() && h > 0.0 {
                lo = lo.min(h);
                hi = hi.max(h);
            }
        }
        if lo.is_finite() && lo > 0.0 && hi > 0.0 {
            (lo, hi)
        } else {
            (self.h_crystal, self.h_crystal)
        }
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn has_refinement(&self) -> bool {
        self.raw_cap.iter().any(|&h| h < self.h_crystal)
    }

    #[inline]
    pub(crate) fn raster_index(&self, p: P) -> usize {
        let lat = p[2].clamp(-1.0, 1.0).asin().to_degrees();
        let lon = p[1].atan2(p[0]).to_degrees();
        let j = (((lat + 90.0) / 180.0 * self.nlat as f64).floor().max(0.0) as usize)
            .min(self.nlat - 1);
        let i = (((lon + 180.0) / 360.0 * self.nlon as f64).floor()).rem_euclid(self.nlon as f64)
            as usize;
        j * self.nlon + i.min(self.nlon - 1)
    }

    /// Continuous bilinear interpolation of `ln(h*(p))` on the unit sphere.
    #[inline]
    pub(crate) fn log_h_at(&self, p: P) -> f64 {
        let lat = p[2].clamp(-1.0, 1.0).asin().to_degrees();
        let lon = p[1].atan2(p[0]).to_degrees();

        let fx = (lon + 180.0) / 360.0 * self.nlon as f64 - 0.5;
        let fy = (lat + 90.0) / 180.0 * self.nlat as f64 - 0.5;

        let i0_signed = fx.floor() as isize;
        let tx = (fx - i0_signed as f64).clamp(0.0, 1.0);
        let i0 = i0_signed.rem_euclid(self.nlon as isize) as usize;
        let i1 = if i0 + 1 >= self.nlon { 0 } else { i0 + 1 };

        let fy_clamped = fy.clamp(0.0, (self.nlat - 1) as f64);
        let j0 = (fy_clamped.floor() as usize).min(self.nlat - 1);
        let j1 = (j0 + 1).min(self.nlat - 1);
        let ty = (fy_clamped - j0 as f64).clamp(0.0, 1.0);

        let r0 = j0 * self.nlon;
        let r1 = j1 * self.nlon;
        let l00 = self.log_size[r0 + i0];
        let l10 = self.log_size[r0 + i1];
        let l01 = self.log_size[r1 + i0];
        let l11 = self.log_size[r1 + i1];

        let l0 = l00 + tx * (l10 - l00);
        let l1 = l01 + tx * (l11 - l01);
        l0 + ty * (l1 - l0)
    }

    /// Continuous bilinear interpolation of `h*(p)` on the unit sphere.
    #[inline]
    pub(crate) fn h_at(&self, p: P) -> f64 {
        self.log_h_at(p).exp()
    }

    /// SCVT density `rho(p) = (h_crystal / h*(p))^4`.
    #[cfg(test)]
    #[inline]
    pub(crate) fn rho_at(&self, p: P) -> f64 {
        const LOG_MIN_H: f64 = -27.631_021_115_928_547; // (1e-12_f64).ln()
        (4.0 * (self.log_h_crystal - self.log_h_at(p).max(LOG_MIN_H))).exp()
    }

    /// Homotopy SCVT density `rho(p)^beta = (h_crystal / h*(p))^(4 * beta)`.
    #[inline]
    pub(crate) fn rho_pow_at(&self, p: P, beta: f64) -> f64 {
        const LOG_MIN_H: f64 = -27.631_021_115_928_547; // (1e-12_f64).ln()
        ((4.0 * beta) * (self.log_h_crystal - self.log_h_at(p).max(LOG_MIN_H))).exp()
    }

    /// Clone this smooth size field clamped from below at `h_min` for
    /// progressive octave-by-octave relaxation without re-running Dijkstra.
    pub(crate) fn with_min_spacing(&self, h_min: f64) -> Self {
        let log_min = h_min.max(1.0e-12).ln();
        let size = self.size.iter().map(|&h| h.max(h_min)).collect();
        let log_size = self.log_size.iter().map(|&lh| lh.max(log_min)).collect();
        Self {
            nlon: self.nlon,
            nlat: self.nlat,
            #[cfg(test)]
            h_base: self.h_base,
            h_crystal: self.h_crystal,
            a_base: self.a_base,
            gradation: self.gradation,
            refined_alpha: self.refined_alpha,
            size,
            log_size,
            log_h_crystal: self.log_h_crystal,
            last_calibrated_target: None,
            last_bg_scale: self.last_bg_scale,
            applied_bg_scale: None,
            raw_cap: self.raw_cap.clone(),
            is_refined: self.is_refined.clone(),
        }
    }

    /// Predicted total Voronoi cell count `round(int_{S^2} dA / h*(x)^2)`.
    pub(crate) fn predicted_cell_count(&self) -> usize {
        let dlon = 2.0 * PI / self.nlon as f64;
        let dlat = PI / self.nlat as f64;
        let mut total = 0.0_f64;
        for j in 0..self.nlat {
            let lat_s = -0.5 * PI + j as f64 * dlat;
            let lat_n = lat_s + dlat;
            let band_area = dlon * (lat_n.sin() - lat_s.sin());
            let mut row_inv = 0.0_f64;
            let base = j * self.nlon;
            for i in 0..self.nlon {
                let h = self.size[base + i].max(1.0e-12);
                row_inv += 1.0 / (h * h);
            }
            total += band_area * row_inv;
        }
        total.round().max(12.0) as usize
    }

    /// Theoretical hexagonal Gersho lower bound for the SCVT energy on `n_cells`.
    pub(crate) fn gersho_energy_lower_bound(&self, n_cells: usize) -> f64 {
        const C_HEX: f64 = 5.0 / (18.0 * 1.732_050_807_568_877_2);
        let a_c = self.h_crystal * self.h_crystal;
        let s = a_c * self.predicted_cell_count() as f64;
        C_HEX * s * s / n_cells.max(1) as f64
    }

    /// Exact Lipschitz ratio check on the raster for tests.
    #[cfg(test)]
    pub(crate) fn max_lipschitz_ratio(&self) -> f64 {
        let mut worst = 0.0_f64;
        for j in 0..self.nlat {
            for i in 0..self.nlon {
                let idx = j * self.nlon + i;
                let here = raster_cell_center(self.nlon, self.nlat, i, j);
                let h_here = self.size[idx];
                for (di, dj) in [(1isize, 0isize), (0, 1)] {
                    let jj = j as isize + dj;
                    if jj < 0 || jj >= self.nlat as isize {
                        continue;
                    }
                    let iu = (i as isize + di).rem_euclid(self.nlon as isize) as usize;
                    let ju = jj as usize;
                    let d = arc_dist(here, raster_cell_center(self.nlon, self.nlat, iu, ju));
                    if d > 0.0 {
                        let diff = (self.size[ju * self.nlon + iu] - h_here).abs();
                        worst = worst.max(diff / d);
                    }
                }
            }
        }
        worst
    }
}
