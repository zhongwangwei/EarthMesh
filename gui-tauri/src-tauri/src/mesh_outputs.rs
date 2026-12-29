//! Mesh quality and map-overlay command handlers.

use std::{
    fs,
    io::Read,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
    time::{SystemTime, UNIX_EPOCH},
};

use crate::engine::resolve_mkgrd;
use crate::mesh_paths::{existing_file_path, gridfile_dir};
use crate::quality::{parse_quality_summary, MeshQuality};

const MERIT_SURFACE_PREVIEW_STRIDE: u32 = 50;
const MERIT_RIVER_CELL_MIN_FRACTION: f64 = 0.001;
const MAP_PREVIEW_PAGE_LIMIT: u32 = 50_000;
const MAP_PREVIEW_IPC_LIMIT_BYTES: u64 = 64 * 1024 * 1024;
static ANALYSIS_DIR_SEQUENCE: AtomicU64 = AtomicU64::new(0);

pub(crate) fn map_preview_cell_limit(requested: Option<u32>) -> u32 {
    requested
        .unwrap_or(MAP_PREVIEW_PAGE_LIMIT)
        .min(MAP_PREVIEW_PAGE_LIMIT)
}

pub(crate) fn read_preview_geojson(path: &Path, limit_bytes: u64) -> Result<String, String> {
    let mut bytes = Vec::new();
    fs::File::open(path)
        .map_err(|error| format!("open {}: {error}", path.display()))?
        .take(limit_bytes.saturating_add(1))
        .read_to_end(&mut bytes)
        .map_err(|error| format!("read {}: {error}", path.display()))?;
    if bytes.len() as u64 > limit_bytes {
        return Err(format!(
            "map preview {} exceeds IPC limit of {limit_bytes} bytes",
            path.display()
        ));
    }
    String::from_utf8(bytes).map_err(|error| format!("read {}: {error}", path.display()))
}

pub(crate) fn create_unique_analysis_dir(base: &Path, label: &str) -> Result<PathBuf, String> {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    for _ in 0..128 {
        let sequence = ANALYSIS_DIR_SEQUENCE.fetch_add(1, Ordering::Relaxed);
        let candidate = base.join(format!(
            ".earthmesh-studio-{label}-{}-{nanos}-{sequence}",
            std::process::id()
        ));
        match fs::create_dir(&candidate) {
            Ok(()) => return Ok(candidate),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(format!("mkdir {}: {error}", candidate.display())),
        }
    }
    Err(format!(
        "could not allocate a unique {label} workspace under {}",
        base.display()
    ))
}

fn with_analysis_scratch<T>(
    base: &Path,
    label: &str,
    operation: impl FnOnce(&Path) -> Result<T, String>,
) -> Result<T, String> {
    let scratch = create_unique_analysis_dir(base, label)?;
    let result = operation(&scratch);
    let cleanup = fs::remove_dir_all(&scratch)
        .map_err(|error| format!("remove analysis workspace {}: {error}", scratch.display()));
    match (result, cleanup) {
        (Ok(value), Ok(())) => Ok(value),
        (Ok(_), Err(error)) => Err(error),
        (Err(error), Ok(())) => Err(error),
        (Err(error), Err(cleanup)) => Err(format!("{error}; additionally, {cleanup}")),
    }
}

pub(crate) fn checked_mesh_kind(kind: Option<&str>) -> Result<&'static str, String> {
    match kind.map(str::trim) {
        None | Some("hex") => Ok("hex"),
        Some("tri") => Ok("tri"),
        Some(other) => Err(format!("mesh kind must be tri or hex, got {other:?}")),
    }
}

fn resolve_landtype_file(
    path: Option<&str>,
    gridfile_dir: &Path,
) -> Result<Option<PathBuf>, String> {
    let Some(path) = path.map(str::trim) else {
        return Ok(None);
    };
    if path.is_empty() || path.eq_ignore_ascii_case("none") {
        return Ok(None);
    }
    let direct = Path::new(path);
    if direct.is_absolute() {
        return direct
            .is_file()
            .then(|| direct.to_path_buf())
            .map(Some)
            .ok_or_else(|| format!("landtype file not found: {path}"));
    }
    for base in gridfile_dir.ancestors() {
        if let Some(found) = existing_file_path(path, base) {
            return Ok(Some(found));
        }
    }
    Err(format!("landtype file not found: {path}"))
}

pub(crate) fn validate_merit_mesh_bbox(w: f64, e: f64, s: f64, n: f64) -> Result<(), String> {
    if ![w, e, s, n].iter().all(|value| value.is_finite())
        || !(-180.0..=180.0).contains(&w)
        || !(-180.0..=180.0).contains(&e)
        || !(-90.0..=90.0).contains(&s)
        || !(-90.0..=90.0).contains(&n)
        || w == e
        || s >= n
    {
        return Err("invalid MERIT-Hydro mesh bbox".to_string());
    }
    Ok(())
}

/// Run `mkgrd.x --mesh-quality <gridfile> <dir> --kind <tri|hex>` and parse the
/// resulting `quality_summary.json` for the Quality dashboard.
#[tauri::command]
pub(crate) fn mesh_quality(
    gridfile: String,
    kind: Option<String>,
    min_angle_deg: Option<f64>,
    on_violation: Option<String>,
    land_surface: Option<bool>,
) -> Result<MeshQuality, String> {
    let kind = checked_mesh_kind(kind.as_deref())?;
    let dir = gridfile_dir(&gridfile)?;
    let quality_namelist = quality_namelist_for_gui(
        min_angle_deg.unwrap_or(25.0),
        on_violation.as_deref().unwrap_or("warn"),
    )?;
    // Measure hexagon cells for hex/atmos (MPAS) meshes, triangles for FVCOM —
    // matching the cell view the map renders, so the reported angles are the real
    // cell angles (≈120° for hexagons), not the dual triangles (≈60°).
    // Quality artifacts are intentionally retained because the returned DTO
    // links to the Markdown and worst-cell reports. Each call gets its own
    // directory, so simultaneous IPC requests cannot overwrite one another.
    let quality_dir = create_unique_analysis_dir(&dir, "quality")?;
    let quality_path = quality_dir.join("studio_quality.nml");
    fs::write(&quality_path, quality_namelist)
        .map_err(|e| format!("write {}: {e}", quality_path.display()))?;
    let bin = resolve_mkgrd()?;
    let mut cmd = Command::new(&bin);
    cmd.args(["--mesh-quality", &gridfile])
        .arg(&quality_dir)
        .arg(&quality_path)
        .args(["--kind", kind]);
    if land_surface == Some(true) {
        cmd.arg("--land-surface");
    }
    let out = cmd
        .output()
        .map_err(|e| format!("run --mesh-quality ({bin}): {e}"))?;
    if !out.status.success() {
        return Err(format!(
            "mesh-quality failed: {}",
            String::from_utf8_lossy(&out.stderr)
        ));
    }
    let json_path = quality_dir.join("quality_summary.json");
    let text =
        fs::read_to_string(&json_path).map_err(|e| format!("read {}: {e}", json_path.display()))?;
    parse_quality_summary(&text, &quality_dir)
}

pub(crate) fn quality_namelist_for_gui(
    min_angle_deg: f64,
    on_violation: &str,
) -> Result<String, String> {
    if !min_angle_deg.is_finite() || !(0.0..180.0).contains(&min_angle_deg) {
        return Err("quality min_angle_deg must be finite and between 0 and 180".to_string());
    }
    let policy = match on_violation.trim() {
        // This IPC only reads an existing grid. A failed gate must still return
        // its report; Project owns blocking and AutoRefine decisions.
        "warn" | "block" | "auto_refine" => "warn",
        other => return Err(format!("unknown quality policy {other:?}")),
    };
    Ok(format!(
        "&quality\n  NL%min_angle_warn_deg = {min_angle_deg}\n  NL%min_angle_fail_deg = {}\n  NL%on_violation = '{policy}'\n/\n",
        min_angle_deg.min(5.0)
    ))
}

/// Run `mkgrd.x --gridfile-cell-polygons <gridfile> <out.geojson> --kind <hex|tri>`
/// and return the GeoJSON text for the frontend to overlay on the map.
#[tauri::command]
pub(crate) fn mesh_cell_polygons(
    gridfile: String,
    kind: String,
    start_cell: Option<u32>,
    max_cells: Option<u32>,
    cell_stride: Option<u32>,
    bbox: Option<[f64; 4]>,
) -> Result<String, String> {
    let kind = checked_mesh_kind(Some(&kind))?;
    let max_cells = map_preview_cell_limit(max_cells);
    let dir = gridfile_dir(&gridfile)?;
    with_analysis_scratch(&dir, "cells", |scratch| {
        let out_geojson = scratch.join("mesh_cells.geojson");
        let bin = resolve_mkgrd()?;
        let mut cmd = Command::new(&bin);
        cmd.arg("--gridfile-cell-polygons")
            .arg(&gridfile)
            .arg(&out_geojson)
            .arg("--kind")
            .arg(kind);
        cmd.arg("--start-cell")
            .arg(start_cell.unwrap_or(0).to_string());
        cmd.arg("--max-cells").arg(max_cells.to_string());
        cmd.arg("--cell-stride")
            .arg(cell_stride.unwrap_or(1).max(1).to_string());
        if let Some([west, south, east, north]) = bbox {
            cmd.arg("--bbox")
                .args([west, south, east, north].map(|value| value.to_string()));
        }
        let res = cmd
            .output()
            .map_err(|e| format!("run --gridfile-cell-polygons ({bin}): {e}"))?;
        if !res.status.success() {
            return Err(format!(
                "cell-polygons failed: {}",
                String::from_utf8_lossy(&res.stderr)
            ));
        }
        read_preview_geojson(&out_geojson, MAP_PREVIEW_IPC_LIMIT_BYTES)
    })
}

/// Classify final mesh cells against real MERIT-Hydro river/coast/surface masks.
#[tauri::command]
#[allow(clippy::too_many_arguments)]
pub(crate) fn mesh_merit_cells(
    gridfile: String,
    kind: String,
    merit_root: String,
    w: f64,
    e: f64,
    s: f64,
    n: f64,
    stride: Option<u32>,
    cell_stride: Option<u32>,
    landtype_file: Option<String>,
    r2_width_m: f64,
    r2_upa_km2: f64,
    r3_width_m: f64,
    r3_upa_km2: f64,
) -> Result<String, String> {
    validate_merit_mesh_bbox(w, e, s, n)?;
    let kind = checked_mesh_kind(Some(&kind))?;
    if [r2_width_m, r2_upa_km2, r3_width_m, r3_upa_km2]
        .iter()
        .any(|value| !value.is_finite() || *value <= 0.0)
        || r3_width_m < r2_width_m
        || r3_upa_km2 < r2_upa_km2
    {
        return Err(
            "MERIT-Hydro thresholds must be finite, positive, and ordered R3 >= R2".to_string(),
        );
    }
    if !Path::new(&merit_root).is_dir() {
        return Err(format!("MERIT-Hydro directory not found: {merit_root}"));
    }
    let dir = gridfile_dir(&gridfile)?;
    let landtype_file = resolve_landtype_file(landtype_file.as_deref(), &dir)?;
    with_analysis_scratch(&dir, "merit", |out_dir| {
        let cells = out_dir.join("mesh_cells.geojson");
        let merit_hydro_dir = out_dir.join("merit_hydro");
        let merit_surface_dir = out_dir.join("merit_surface");
        let landtype_cells = out_dir.join("landtype_cell_mask.geojson");
        let river_cells = out_dir.join("river_cell_intersections.geojson");
        let coast_cells = out_dir.join("coast_cell_intersections.geojson");
        let classified = out_dir.join("mesh_cells_merit.geojson");
        let bin = resolve_mkgrd()?;

        let res = Command::new(&bin)
            .arg("--gridfile-cell-polygons")
            .arg(&gridfile)
            .arg(&cells)
            .arg("--kind")
            .arg(kind)
            .arg("--max-cells")
            .arg(MAP_PREVIEW_PAGE_LIMIT.to_string())
            .arg("--cell-stride")
            .arg(cell_stride.unwrap_or(1).max(1).to_string())
            .output()
            .map_err(|e| format!("run --gridfile-cell-polygons ({bin}): {e}"))?;
        if !res.status.success() {
            return Err(format!(
                "cell-polygons failed: {}",
                String::from_utf8_lossy(&res.stderr)
            ));
        }

        let res = Command::new(&bin)
            .arg("--merit-hydro-geojson")
            .arg(&merit_root)
            .arg(&merit_hydro_dir)
            .arg("--bbox")
            .arg(w.to_string())
            .arg(s.to_string())
            .arg(e.to_string())
            .arg(n.to_string())
            .arg("--stride")
            .arg("1")
            .arg("--r2-width-m")
            .arg(r2_width_m.to_string())
            .arg("--r2-upa-km2")
            .arg(r2_upa_km2.to_string())
            .arg("--r3-width-m")
            .arg(r3_width_m.to_string())
            .arg("--r3-upa-km2")
            .arg(r3_upa_km2.to_string())
            .arg("--skip-surface-mask")
            .output()
            .map_err(|e| format!("run --merit-hydro-geojson ({bin}): {e}"))?;
        if !res.status.success() {
            return Err(format!(
                "MERIT-Hydro river/coast masks failed: {}",
                String::from_utf8_lossy(&res.stderr)
            ));
        }

        let res = Command::new(&bin)
            .arg("--hydro-cell-intersections")
            .arg(&cells)
            .arg(merit_hydro_dir.join("merit_river_masks.geojson"))
            .arg(&river_cells)
            .arg("--classes")
            .arg("R2,R3")
            .arg("--min-fraction")
            .arg(MERIT_RIVER_CELL_MIN_FRACTION.to_string())
            .arg("--domain-bbox")
            .arg(w.to_string())
            .arg(s.to_string())
            .arg(e.to_string())
            .arg(n.to_string())
            .output()
            .map_err(|e| format!("run --hydro-cell-intersections ({bin}): {e}"))?;
        if !res.status.success() {
            return Err(format!(
                "river intersections failed: {}",
                String::from_utf8_lossy(&res.stderr)
            ));
        }

        let background = if let Some(landtype) = &landtype_file {
            let res = Command::new(&bin)
                .arg("--landtype-cell-mask")
                .arg(&cells)
                .arg(landtype)
                .arg(&landtype_cells)
                .output()
                .map_err(|e| format!("run --landtype-cell-mask ({bin}): {e}"))?;
            if !res.status.success() {
                return Err(format!(
                    "landtype cell mask failed: {}",
                    String::from_utf8_lossy(&res.stderr)
                ));
            }
            landtype_cells.as_path()
        } else {
            let res = Command::new(&bin)
                .arg("--merit-hydro-geojson")
                .arg(&merit_root)
                .arg(&merit_surface_dir)
                .arg("--bbox")
                .arg(w.to_string())
                .arg(s.to_string())
                .arg(e.to_string())
                .arg(n.to_string())
                .arg("--stride")
                .arg(
                    stride
                        .unwrap_or(MERIT_SURFACE_PREVIEW_STRIDE)
                        .max(1)
                        .to_string(),
                )
                .output()
                .map_err(|e| format!("run --merit-hydro-geojson ({bin}): {e}"))?;
            if !res.status.success() {
                return Err(format!(
                    "MERIT-Hydro surface masks failed: {}",
                    String::from_utf8_lossy(&res.stderr)
                ));
            }

            let res = Command::new(&bin)
                .arg("--hydro-cell-intersections")
                .arg(&cells)
                .arg(merit_hydro_dir.join("merit_coast_masks.geojson"))
                .arg(&coast_cells)
                .arg("--classes")
                .arg("COAST_LAND,COAST_OCEAN")
                .arg("--min-fraction")
                .arg("0")
                .arg("--domain-bbox")
                .arg(w.to_string())
                .arg(s.to_string())
                .arg(e.to_string())
                .arg(n.to_string())
                .output()
                .map_err(|e| format!("run --hydro-cell-intersections ({bin}): {e}"))?;
            if !res.status.success() {
                return Err(format!(
                    "coast intersections failed: {}",
                    String::from_utf8_lossy(&res.stderr)
                ));
            }
            cells.as_path()
        };

        let mut cmd = Command::new(&bin);
        cmd.arg("--hydro-complete-cell-mask")
            .arg(background)
            .arg(&classified)
            .arg("--river-geojson")
            .arg(&river_cells);
        if landtype_file.is_none() {
            cmd.arg("--coast-geojson")
                .arg(&coast_cells)
                .arg("--surface-geojson")
                .arg(merit_surface_dir.join("merit_surface_masks.geojson"));
        }
        let res = cmd
            .output()
            .map_err(|e| format!("run --hydro-complete-cell-mask ({bin}): {e}"))?;
        if !res.status.success() {
            return Err(format!(
                "complete cell mask failed: {}",
                String::from_utf8_lossy(&res.stderr)
            ));
        }

        read_preview_geojson(&classified, MAP_PREVIEW_IPC_LIMIT_BYTES)
    })
}
