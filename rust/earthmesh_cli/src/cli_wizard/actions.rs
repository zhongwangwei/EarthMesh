use std::env;
use std::fs;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

use earthmesh_project::{
    DomainConfig, MeshCellKind, ModelFormat, MpasNetcdfFormat, ProjectConfig, ProjectLayerRole,
    RegionShape,
};

use super::prompt::{ChoiceOption, PromptError, TerminalIo};
use super::WizardAction;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RunMode {
    DryRun,
    Execute,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum MpasFormatChoice {
    KeepProject,
    Cdf5,
    Netcdf4,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum QualityModeChoice {
    Standalone,
    ProjectBound,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HydroChoice {
    MeritGeojson,
    CamaGeojson,
    Workflow,
}

struct RunDraft {
    project_path: String,
    mode: RunMode,
    mpas_format: MpasFormatChoice,
    max_tris: Option<usize>,
    quiet: bool,
}

pub(super) fn run_guided_models<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
) -> Result<(), PromptError> {
    io.banner(
        "Supported Model Specifications",
        "Declarative ModelFormat::ALL metadata (read-only; no files created).",
    )?;
    io.writeln(&format!(
        "  {:<12} {:<7} {:<24} {:<12} {:<6} {:<6} {}",
        io.bold("MODEL"),
        io.bold("CELL"),
        io.bold("UNIFORM OBJECTIVE"),
        io.bold("ORIENTATION"),
        io.bold("NO 5-7"),
        io.bold("CDF-5"),
        io.bold("EXT"),
    ))?;
    for fmt in ModelFormat::ALL {
        let spec = fmt.spec();
        let cell = match spec.required_cell {
            Some(MeshCellKind::Tri) => "Tri",
            Some(MeshCellKind::Hex) => "Hex",
            None => "Tri|Hex",
        };
        let obj = format!("{:?}", spec.uniform_objective);
        let orient = format!("{:?}", spec.icosahedron_orientation);
        let no57 = if spec.forbids_5_7_pairs { "yes" } else { "no" };
        let cdf5 = if spec.supports_mpas_netcdf_format {
            "yes"
        } else {
            "no"
        };
        let ext = spec.file_extension.unwrap_or("nc4/nc");
        io.writeln(&format!(
            "  {:<12} {:<7} {:<24} {:<12} {:<6} {:<6} {}",
            spec.canonical_name, cell, obj, orient, no57, cdf5, ext
        ))?;
    }
    io.writeln("")?;
    io.hint("Direct command: earthmesh_cli models")
}

pub(super) fn run_guided_check<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    initial_path: Option<PathBuf>,
) -> Result<bool, PromptError> {
    io.banner(
        "Project Preflight Check",
        "Read-only schema validation, namelist lowering, and referenced-file check.",
    )?;
    let path = match initial_path {
        Some(path) => path,
        None => match pick_project_path(io, None, true)? {
            Some(path) => path,
            None => return Ok(true),
        },
    };
    let project = match load_project_from_path(&path) {
        Ok(project) => project,
        Err(err) => {
            io.error(&format!("Failed to load {}: {err}", path.display()))?;
            return Ok(false);
        }
    };
    let spec = project.target.model_format.spec();
    io.section(&format!("Project: {}", path.display()))?;
    io.kv_row("name", &project.metadata.name)?;
    io.kv_row("model_format", spec.canonical_name)?;
    io.kv_row(
        "uniform_objective",
        &format!("{:?}", spec.uniform_objective),
    )?;
    io.kv_row(
        "orientation",
        &format!("{:?}", spec.icosahedron_orientation),
    )?;
    io.kv_row(
        "target",
        &format!("{:?} / {:?}", project.target.kind, project.target.cell),
    )?;
    io.kv_row("backend", &format!("{:?}", project.refinement.backend))?;
    if let Some(fmt) = project.delivery.mpas_netcdf_format {
        io.kv_row("mpas_netcdf_format", fmt.engine_str())?;
    }

    match project.validate() {
        Ok(()) => io.ok("ProjectConfig::validate() passed.")?,
        Err(err) => {
            io.error(&format!("validate() failed: {err}"))?;
            return Ok(false);
        }
    }
    let _lowered = match project.try_lower() {
        Ok(l) => l,
        Err(err) => {
            io.error(&format!("try_lower() failed: {err}"))?;
            return Ok(false);
        }
    };
    io.ok("ProjectConfig::try_lower() passed.")?;

    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));
    let resolve_ref = |raw: &str| {
        let p = Path::new(raw);
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            base_dir.join(p)
        }
    };
    let mut missing = 0usize;
    for layer in &project.data_layers {
        if layer.enabled && !layer.path.trim().is_empty() {
            let resolved = resolve_ref(&layer.path);
            if !resolved.exists() {
                missing += 1;
                io.warn(&format!(
                    "data_layer '{}' ({:?}) missing: {}",
                    layer.id,
                    layer.role,
                    resolved.display()
                ))?;
            } else if layer.role == ProjectLayerRole::LandType {
                io.ok(&format!("LandType layer found: {}", resolved.display()))?;
            }
        }
    }
    if let DomainConfig::Regional {
        shape: RegionShape::Shapefile { path: rpath } | RegionShape::Close { path: rpath, .. },
        ..
    } = &project.domain
    {
        let resolved = resolve_ref(rpath);
        if !resolved.exists() {
            missing += 1;
            io.warn(&format!(
                "regional domain file missing: {}",
                resolved.display()
            ))?;
        }
    }
    if let Some(hydro) = &project.hydro_coast {
        if !hydro.merit_root.trim().is_empty() {
            let resolved = resolve_ref(&hydro.merit_root);
            if !resolved.is_dir() {
                missing += 1;
                io.warn(&format!(
                    "hydro_coast merit_root missing or not a directory: {}",
                    resolved.display()
                ))?;
            }
        }
    }
    let hydro_cama = project
        .hydro_coast
        .as_ref()
        .and_then(|h| h.cama_root.as_deref());
    let coupled_cama = project
        .coupling
        .as_ref()
        .filter(|c| c.identify_river_mouth)
        .and_then(|c| c.cama_root.as_deref());
    for (section, root) in [("hydro_coast", hydro_cama), ("coupling", coupled_cama)] {
        if let Some(cama_root) = root.map(str::trim).filter(|s| !s.is_empty()) {
            let resolved = resolve_ref(cama_root);
            if !resolved.is_dir() {
                missing += 1;
                io.warn(&format!(
                    "{section} cama_root missing or not a directory: {}",
                    resolved.display()
                ))?;
            }
        }
    }
    if let Some(close) = &project.refinement.specified_close {
        if !close.path.trim().is_empty() {
            let resolved = resolve_ref(&close.path);
            if !resolved.exists() {
                missing += 1;
                io.warn(&format!(
                    "specified_close file missing: {}",
                    resolved.display()
                ))?;
            }
        }
    }
    if let Some(tr) = &project.refinement.threshold_region {
        let maybe_path = match tr {
            RegionShape::Shapefile { path: p } | RegionShape::Close { path: p, .. } => {
                Some(p.as_str())
            }
            _ => None,
        };
        if let Some(p) = maybe_path {
            let resolved = resolve_ref(p);
            if !resolved.exists() {
                missing += 1;
                io.warn(&format!(
                    "threshold_region file missing: {}",
                    resolved.display()
                ))?;
            }
        }
    }
    if let Some(merge) = &project.refinement.certified.merge {
        for (idx, crit) in merge.criteria.iter().enumerate() {
            let resolved = resolve_ref(&crit.path);
            if !resolved.exists() {
                missing += 1;
                io.warn(&format!(
                    "certified.merge criterion {} missing: {}",
                    idx + 1,
                    resolved.display()
                ))?;
            }
        }
    }
    if missing == 0 {
        io.ok("All enabled referenced files exist.")?;
    } else {
        io.warn(&format!("{missing} referenced file(s) missing on disk."))?;
    }
    io.hint(&format!(
        "Direct command: earthmesh_cli check {}",
        path.display()
    ))?;
    Ok(true)
}

pub(super) fn run_guided_run<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    initial_path: Option<PathBuf>,
) -> Result<Option<WizardAction>, PromptError> {
    io.banner(
        "Guided Project Run",
        "Safe default is Dry-run (prints lowered namelist, writes zero files).",
    )?;

    let mut draft = RunDraft {
        project_path: initial_path
            .as_ref()
            .map(|p| p.display().to_string())
            .unwrap_or_default(),
        mode: RunMode::DryRun,
        mpas_format: MpasFormatChoice::KeepProject,
        max_tris: None,
        quiet: false,
    };

    let mut step = if initial_path.is_some() {
        1usize
    } else {
        0usize
    };
    let fixed_project = initial_path.is_some();

    loop {
        match step {
            0 => {
                let default =
                    (!draft.project_path.is_empty()).then_some(draft.project_path.as_str());
                match pick_project_path(io, default, true) {
                    Ok(Some(path)) => {
                        if path != Path::new(&draft.project_path) {
                            draft.mpas_format = MpasFormatChoice::KeepProject;
                            draft.project_path = path.display().to_string();
                        }
                        step = 1;
                    }
                    Ok(None) | Err(PromptError::Back | PromptError::Cancelled) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(err) => return Err(err),
                }
            }
            1 => {
                let project = match load_project_from_path(Path::new(&draft.project_path)) {
                    Ok(p) => p,
                    Err(err) => {
                        io.error(&format!("Cannot load {}: {err}", draft.project_path))?;
                        if fixed_project {
                            return Err(PromptError::Io(format!(
                                "cannot load {}: {err}",
                                draft.project_path
                            )));
                        }
                        step = 0;
                        continue;
                    }
                };
                io.navigation_hint(!fixed_project, false)?;
                let mode_options = [
                    ChoiceOption::new(
                        RunMode::DryRun,
                        "Dry-run (print namelist)",
                        "Safe preview — writes zero files",
                    ),
                    ChoiceOption::with_command(
                        RunMode::Execute,
                        "Run mesh generation now",
                        "Execute --project and generate mesh artifacts",
                        "earthmesh_cli --project <file>",
                    ),
                ];
                let default_idx = if draft.mode == RunMode::DryRun { 0 } else { 1 };
                match io.prompt_choice("Execution mode", &mode_options, default_idx, !fixed_project)
                {
                    Ok(mode) => {
                        draft.mode = mode;
                        if project
                            .target
                            .model_format
                            .spec()
                            .supports_mpas_netcdf_format
                        {
                            step = 2;
                        } else if mode == RunMode::Execute {
                            step = 3;
                        } else {
                            step = 4;
                        }
                    }
                    Err(PromptError::Back) if !fixed_project => step = 0,
                    Err(PromptError::Back | PromptError::Cancelled) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(err) => return Err(err),
                }
            }
            2 => {
                let fmt_options = [
                    ChoiceOption::new(
                        MpasFormatChoice::KeepProject,
                        "Keep project setting",
                        "Use delivery.mpas_netcdf_format from YAML",
                    ),
                    ChoiceOption::new(
                        MpasFormatChoice::Cdf5,
                        "cdf5",
                        "Override to NC_64BIT_DATA (.nc)",
                    ),
                    ChoiceOption::new(
                        MpasFormatChoice::Netcdf4,
                        "netcdf4",
                        "Override to NetCDF-4 (.nc4)",
                    ),
                ];
                let default_idx = match draft.mpas_format {
                    MpasFormatChoice::KeepProject => 0,
                    MpasFormatChoice::Cdf5 => 1,
                    MpasFormatChoice::Netcdf4 => 2,
                };
                match io.prompt_choice("MPAS format override", &fmt_options, default_idx, true) {
                    Ok(choice) => {
                        draft.mpas_format = choice;
                        step = if draft.mode == RunMode::Execute { 3 } else { 4 };
                    }
                    Err(PromptError::Back) => step = 1,
                    Err(PromptError::Cancelled) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(err) => return Err(err),
                }
            }
            3 => {
                match io.prompt_line(
                    "Optional --max-tris limit (blank for none)",
                    draft.max_tris.map(|v| v.to_string()).as_deref(),
                    true,
                    true,
                    |v| {
                        if v.is_empty() {
                            return Ok(());
                        }
                        v.parse::<usize>()
                            .ok()
                            .filter(|n| *n > 0)
                            .map(|_| ())
                            .ok_or_else(|| "Enter a positive integer or leave blank.".into())
                    },
                ) {
                    Ok(raw) => {
                        draft.max_tris = if raw.is_empty() {
                            None
                        } else {
                            raw.parse::<usize>().ok()
                        };
                        step = 4;
                    }
                    Err(PromptError::Back) => {
                        let project = load_project_from_path(Path::new(&draft.project_path)).ok();
                        let supports_mpas = project.is_some_and(|p| {
                            p.target.model_format.spec().supports_mpas_netcdf_format
                        });
                        step = if supports_mpas { 2 } else { 1 };
                    }
                    Err(PromptError::Cancelled) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(err) => return Err(err),
                }
            }
            4 => {
                let project = load_project_from_path(Path::new(&draft.project_path))
                    .map_err(PromptError::Io)?;
                let override_fmt = match draft.mpas_format {
                    MpasFormatChoice::KeepProject => None,
                    MpasFormatChoice::Cdf5 => Some(MpasNetcdfFormat::Cdf5),
                    MpasFormatChoice::Netcdf4 => Some(MpasNetcdfFormat::Netcdf4),
                }
                .filter(|_| {
                    project
                        .target
                        .model_format
                        .spec()
                        .supports_mpas_netcdf_format
                });
                io.section("Run Summary")?;
                io.kv_row("project", &draft.project_path)?;
                io.kv_row(
                    "mode",
                    if draft.mode == RunMode::DryRun {
                        "Dry-run (no files written)"
                    } else {
                        "Execute mesh generation"
                    },
                )?;
                if let Some(fmt) = override_fmt {
                    io.kv_row("mpas_format", fmt.engine_str())?;
                }
                if let Some(max_tris) = draft.max_tris {
                    io.kv_row("max_tris", &max_tris.to_string())?;
                }

                let confirm_label = if draft.mode == RunMode::DryRun {
                    "Preview lowered namelist now?"
                } else {
                    "Start mesh generation now?"
                };
                match io.prompt_confirm(confirm_label, true, true) {
                    Ok(true) => {
                        if draft.mode == RunMode::DryRun {
                            let mut preview_project = project.clone();
                            if let Some(fmt) = override_fmt {
                                preview_project.delivery.mpas_netcdf_format = Some(fmt);
                            }
                            let lowered = preview_project.try_lower().map_err(PromptError::Io)?;
                            io.section("Lowered Namelist Preview (dry-run)")?;
                            for line in lowered.to_namelist().lines() {
                                io.writeln(&format!("  {line}"))?;
                            }
                            io.ok("Dry-run completed; zero files were written.")?;
                            return Ok(None);
                        }
                        return Ok(Some(WizardAction::RunProject {
                            path: PathBuf::from(&draft.project_path),
                            quiet: draft.quiet,
                            mpas_format: override_fmt,
                            max_tris: draft.max_tris,
                        }));
                    }
                    Ok(false) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(PromptError::Back) => {
                        if draft.mode == RunMode::Execute {
                            step = 3;
                        } else if project
                            .target
                            .model_format
                            .spec()
                            .supports_mpas_netcdf_format
                        {
                            step = 2;
                        } else {
                            step = 1;
                        }
                    }
                    Err(PromptError::Cancelled) => {
                        io.info("Run cancelled; no files were written.")?;
                        return Ok(None);
                    }
                    Err(err) => return Err(err),
                }
            }
            _ => unreachable!(),
        }
    }
}

pub(super) fn run_guided_quality<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    initial_gridfile: Option<PathBuf>,
) -> Result<Option<WizardAction>, PromptError> {
    io.banner(
        "Guided Quality Report",
        "Inspect a generated gridfile via --mesh-quality or --project-quality.",
    )?;
    let mode_options = [
        ChoiceOption::with_command(
            QualityModeChoice::Standalone,
            "Standalone gridfile",
            "Analyze any .nc4 / .nc gridfile",
            "earthmesh_cli --mesh-quality <gridfile>",
        ),
        ChoiceOption::with_command(
            QualityModeChoice::ProjectBound,
            "Project-bound quality",
            "Evaluate against project thresholds and contract",
            "earthmesh_cli --project-quality <yaml> <gridfile> <out_dir>",
        ),
    ];
    let mode = match io.prompt_choice("Quality mode", &mode_options, 0, true) {
        Ok(m) => m,
        Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
        Err(err) => return Err(err),
    };
    let gridfile_default = initial_gridfile.map(|p| p.display().to_string());
    let gridfile = match io.prompt_line(
        "Gridfile path (.nc4 / .nc)",
        gridfile_default.as_deref(),
        true,
        false,
        |_| Ok(()),
    ) {
        Ok(p) => PathBuf::from(p),
        Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
        Err(err) => return Err(err),
    };
    let out_dir = match io.prompt_line("Output directory", Some("quality_out"), true, false, |_| {
        Ok(())
    }) {
        Ok(p) => PathBuf::from(p),
        Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
        Err(err) => return Err(err),
    };
    match mode {
        QualityModeChoice::Standalone => {
            let kind_options = [
                ChoiceOption::new("hex", "hex", "Hexagonal / Voronoi dual cells (MPAS, CoLM)"),
                ChoiceOption::new("tri", "tri", "Triangular primal cells (ICON, FVCOM)"),
            ];
            let kind = match io.prompt_choice("Cell view (--kind)", &kind_options, 0, true) {
                Ok(k) => k.to_string(),
                Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
                Err(err) => return Err(err),
            };
            let land_surface =
                match io.prompt_confirm("Apply --land-surface island policy?", false, true) {
                    Ok(v) => v,
                    Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
                    Err(err) => return Err(err),
                };
            Ok(Some(WizardAction::MeshQuality {
                gridfile,
                out_dir,
                kind,
                land_surface,
            }))
        }
        QualityModeChoice::ProjectBound => {
            let project_path = match pick_project_path(io, None, true) {
                Ok(Some(p)) => p,
                Ok(None) | Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
                Err(err) => return Err(err),
            };
            Ok(Some(WizardAction::ProjectQuality {
                project_path,
                gridfile,
                out_dir,
            }))
        }
    }
}

pub(super) fn run_guided_hydro<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
) -> Result<Option<WizardAction>, PromptError> {
    loop {
        io.banner(
            "Hydro / Coast Submenu",
            "Select a hydrology export or refinement workflow (0 or back returns).",
        )?;
        let items = [
            (
                HydroChoice::MeritGeojson,
                "MERIT-Hydro GeoJSON export",
                "earthmesh_cli --merit-hydro-geojson",
            ),
            (
                HydroChoice::CamaGeojson,
                "CaMa reach GeoJSON export",
                "earthmesh_cli --cama-reach-geojson",
            ),
            (
                HydroChoice::Workflow,
                "Complete hydro workflow",
                "earthmesh_cli --hydro-workflow",
            ),
        ];
        for (idx, (_, label, cmd)) in items.iter().enumerate() {
            io.writeln(&format!(
                "  {} {:<30} {}",
                io.cyan(&format!("[{}]", idx + 1)),
                label,
                io.dim(cmd)
            ))?;
        }
        io.writeln(&format!("  {} Back", io.cyan("[0]")))?;

        let sel = match io.prompt_menu_choice("Select hydro task", items.len(), true) {
            Ok(0) | Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
            Ok(n) => items[n - 1].0,
            Err(err) => return Err(err),
        };
        match sel {
            HydroChoice::MeritGeojson => {
                let merit_root = match io.prompt_line(
                    "MERIT-Hydro root directory",
                    None,
                    true,
                    false,
                    |_| Ok(()),
                ) {
                    Ok(v) => PathBuf::from(v),
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                let out_dir =
                    match io.prompt_line("Output directory", Some("hydro_out"), true, false, |_| {
                        Ok(())
                    }) {
                        Ok(v) => PathBuf::from(v),
                        Err(PromptError::Back | PromptError::Cancelled) => continue,
                        Err(err) => return Err(err),
                    };
                let bbox = match prompt_bbox_args(io) {
                    Ok(b) => b,
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                return Ok(Some(WizardAction::MeritHydroGeojson {
                    merit_root,
                    out_dir,
                    bbox,
                }));
            }
            HydroChoice::CamaGeojson => {
                let map_dir =
                    match io.prompt_line("CaMa map directory", None, true, false, |_| Ok(())) {
                        Ok(v) => PathBuf::from(v),
                        Err(PromptError::Back | PromptError::Cancelled) => continue,
                        Err(err) => return Err(err),
                    };
                let out_file = match io.prompt_line(
                    "Output GeoJSON path",
                    Some("cama_reaches.geojson"),
                    true,
                    false,
                    |_| Ok(()),
                ) {
                    Ok(v) => PathBuf::from(v),
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                let bbox = match prompt_bbox_args(io) {
                    Ok(b) => b,
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                let dx_km = match io.prompt_f64("Target dx (km)", Some(10.0), true, |v| {
                    if v <= 0.0 {
                        Err("Target dx must be > 0.".into())
                    } else {
                        Ok(())
                    }
                }) {
                    Ok(v) => v,
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                return Ok(Some(WizardAction::CamaReachGeojson {
                    map_dir,
                    out_file,
                    bbox,
                    target_dx_km: dx_km,
                }));
            }
            HydroChoice::Workflow => {
                let cells =
                    match io.prompt_line("Cell polygons GeoJSON", None, true, false, |_| Ok(())) {
                        Ok(v) => PathBuf::from(v),
                        Err(PromptError::Back | PromptError::Cancelled) => continue,
                        Err(err) => return Err(err),
                    };
                let corridors =
                    match io.prompt_line("Corridors GeoJSON", None, true, false, |_| Ok(())) {
                        Ok(v) => PathBuf::from(v),
                        Err(PromptError::Back | PromptError::Cancelled) => continue,
                        Err(err) => return Err(err),
                    };
                let out_dir = match io.prompt_line(
                    "Output directory",
                    Some("hydro_workflow_out"),
                    true,
                    false,
                    |_| Ok(()),
                ) {
                    Ok(v) => PathBuf::from(v),
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                let classes =
                    match io.prompt_line("Classes", Some("R2,R3"), true, false, |_| Ok(())) {
                        Ok(v) => v,
                        Err(PromptError::Back | PromptError::Cancelled) => continue,
                        Err(err) => return Err(err),
                    };
                let max_level = match io.prompt_usize("Max level", Some(3), 1, 5, true) {
                    Ok(v) => v,
                    Err(PromptError::Back | PromptError::Cancelled) => continue,
                    Err(err) => return Err(err),
                };
                return Ok(Some(WizardAction::HydroWorkflow {
                    cells_geojson: cells,
                    corridors_geojson: corridors,
                    out_dir,
                    classes,
                    max_level,
                }));
            }
        }
    }
}

fn prompt_bbox_args<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
) -> Result<[f64; 4], PromptError> {
    let w = io.prompt_f64("Bbox west lon", Some(100.0), true, |v| {
        if (-180.0..=180.0).contains(&v) {
            Ok(())
        } else {
            Err("Lon must be in -180..=180.".into())
        }
    })?;
    let s = io.prompt_f64("Bbox south lat", Some(15.0), true, |v| {
        if (-90.0..=90.0).contains(&v) {
            Ok(())
        } else {
            Err("Lat must be in -90..=90.".into())
        }
    })?;
    let e = io.prompt_f64("Bbox east lon", Some(125.0), true, |v| {
        if !(-180.0..=180.0).contains(&v) {
            return Err("Lon must be in -180..=180.".into());
        }
        if v == w {
            return Err("East lon must differ from west lon.".into());
        }
        Ok(())
    })?;
    let n = io.prompt_f64("Bbox north lat", Some(35.0), true, |v| {
        if !(-90.0..=90.0).contains(&v) {
            return Err("Lat must be in -90..=90.".into());
        }
        if v <= s {
            return Err("North lat must be > south lat.".into());
        }
        Ok(())
    })?;
    Ok([w, s, e, n])
}

pub(super) fn discover_project_files() -> Vec<PathBuf> {
    let mut found = Vec::new();
    let mut dirs = Vec::new();
    if let Ok(cwd) = env::current_dir() {
        dirs.push(cwd.clone());
        let examples = cwd.join("examples").join("projects");
        if examples.is_dir() {
            dirs.push(examples);
        }
    }
    for dir in dirs {
        let Ok(entries) = fs::read_dir(dir) else {
            continue;
        };
        let mut local: Vec<PathBuf> = entries
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.is_file()
                    && p.extension()
                        .and_then(|ext| ext.to_str())
                        .is_some_and(|ext| {
                            matches!(ext.to_ascii_lowercase().as_str(), "yaml" | "yml" | "json")
                        })
            })
            .collect();
        local.sort();
        for path in local {
            if !found.contains(&path) {
                found.push(path);
            }
        }
        if found.len() >= 12 {
            break;
        }
    }
    found.truncate(12);
    found
}

pub(super) fn pick_project_path<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    default: Option<&str>,
    allow_back: bool,
) -> Result<Option<PathBuf>, PromptError> {
    let discovered = discover_project_files();
    if !discovered.is_empty() && default.is_none() {
        io.section("Discovered Project Files")?;
        let display_names: Vec<String> =
            discovered.iter().map(|p| p.display().to_string()).collect();
        let mut options: Vec<ChoiceOption<'_, Option<usize>>> = display_names
            .iter()
            .enumerate()
            .map(|(i, name)| ChoiceOption::new(Some(i), name, ""))
            .collect();
        options.push(ChoiceOption::new(
            None,
            "Enter a path manually",
            "Type any YAML/JSON path",
        ));
        if let Some(idx) = io.prompt_choice("Choose project file", &options, 0, allow_back)? {
            return Ok(Some(discovered[idx].clone()));
        }
    }
    let path = io.prompt_line("Project YAML/JSON path", default, allow_back, false, |v| {
        let lower = v.to_ascii_lowercase();
        if !lower.ends_with(".yaml") && !lower.ends_with(".yml") && !lower.ends_with(".json") {
            return Err("Project path must end with .yaml, .yml, or .json.".into());
        }
        Ok(())
    })?;
    Ok(Some(PathBuf::from(path)))
}

pub(super) fn load_project_from_path(path: &Path) -> Result<ProjectConfig, String> {
    let text = fs::read_to_string(path).map_err(|err| format!("read {}: {err}", path.display()))?;
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase();
    if ext == "json" {
        ProjectConfig::from_json(&text)
    } else {
        ProjectConfig::from_yaml(&text)
    }
}
