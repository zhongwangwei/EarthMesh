use std::env;
use std::fs;
use std::path::{Path, PathBuf};

use super::super::cli_args::{parse_nonnegative_i32, parse_positive_usize, usage};
use super::super::cli_mkgrd_output::{
    infer_restart_refine_initial_gridfile_arg, print_mask_restart_area_judge_report,
    print_mask_restart_ocean_report, print_mask_restart_patch_report, print_refine_pipeline_report,
    print_top_level_dispatch_report, write_restart_refine_namelist,
};
use super::prepare::{prepare_mkgrd_namelist, PreparedMkgrdInput, ProjectRunSpec};

pub(crate) fn run_mkgrd_or_project(
    first: String,
    mut args: impl Iterator<Item = String>,
) -> Result<(), String> {
    let prepared = prepare_mkgrd_namelist(first, &mut args)?;
    let cleanup_dir = prepared.cleanup_dir.clone();
    let project_run_dir = prepared.project_run_dir.clone();
    let result = run_prepared_mkgrd(prepared, args);
    if let Some(path) = cleanup_dir {
        if let Err(err) = fs::remove_dir_all(&path) {
            if err.kind() != std::io::ErrorKind::NotFound {
                eprintln!("earthmesh_cli: warning: cleanup {}: {err}", path.display());
            }
        }
    }
    if let Err(message) = &result {
        // A failed run used to take its whole directory with it, including the
        // quality report the failure had just pointed at -- "report=<path>"
        // followed by nothing at that path. Diagnostics are what a failure is
        // for, so the directory stays and the message says where.
        if let Some(path) = project_run_dir {
            if quality_report_paths(&path).next().is_some() {
                eprintln!(
                    "earthmesh_cli: run directory kept for diagnosis: {}",
                    path.display()
                );
            } else if let Err(err) = fs::remove_dir_all(&path) {
                if err.kind() != std::io::ErrorKind::NotFound {
                    eprintln!("earthmesh_cli: warning: cleanup {}: {err}", path.display());
                }
            }
        }
        let _ = message;
    }
    result
}

struct TempPathGuard(Option<PathBuf>);

impl Drop for TempPathGuard {
    fn drop(&mut self) {
        if let Some(path) = self.0.take() {
            let result = if path.is_dir() {
                fs::remove_dir_all(&path)
            } else {
                fs::remove_file(&path)
            };
            let _ = result;
        }
    }
}

fn rewrite_mkgrd_mpas_netcdf_format(
    input: &str,
    format: earthmesh_project::MpasNetcdfFormat,
) -> Result<String, String> {
    let value = format!("'{}'", format.engine_str());
    let out = earthmesh_core::rewrite_namelist_group_fields(
        input,
        "mkgrd",
        "NL",
        &[("mpas_netcdf_format", &value)],
    )
    .map_err(|err| format!("cannot apply --mpas-format: {err}"))?;
    earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&out).map_err(|err| {
        format!("failed to validate namelist after --mpas-format override: {err}")
    })?;
    Ok(out)
}

fn stage_namelist_with_mpas_format(
    source_path: &str,
    format: earthmesh_project::MpasNetcdfFormat,
) -> Result<(String, PathBuf), String> {
    let raw = fs::read_to_string(source_path)
        .map_err(|err| format!("failed to read namelist {source_path}: {err}"))?;
    let updated = rewrite_mkgrd_mpas_netcdf_format(&raw, format)?;
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let file_name = format!(".earthmesh-mpas-fmt-{}-{nanos}.nml", std::process::id());
    let source = Path::new(source_path);
    let sibling_parent = match source.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => env::current_dir().map_err(|err| err.to_string())?,
    };
    let sibling_path = sibling_parent.join(&file_name);
    match fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&sibling_path)
    {
        Ok(mut file) => {
            use std::io::Write;
            file.write_all(updated.as_bytes()).map_err(|err| {
                let _ = fs::remove_file(&sibling_path);
                format!("write staged namelist {}: {err}", sibling_path.display())
            })?;
            Ok((sibling_path.to_string_lossy().into_owned(), sibling_path))
        }
        Err(_) => {
            let dir =
                env::temp_dir().join(format!("earthmesh-mpas-fmt-{}-{nanos}", std::process::id()));
            fs::create_dir_all(&dir)
                .map_err(|err| format!("create temp dir {}: {err}", dir.display()))?;
            let path = dir.join("override.nml");
            fs::write(&path, updated).map_err(|err| {
                let _ = fs::remove_dir_all(&dir);
                format!("write staged namelist {}: {err}", path.display())
            })?;
            Ok((path.to_string_lossy().into_owned(), dir))
        }
    }
}

/// Quality reports under a run directory, if the run got far enough to write
/// any. Their presence is what makes a failed run worth keeping.
fn quality_report_paths(run_dir: &std::path::Path) -> impl Iterator<Item = PathBuf> + use<> {
    let mut found = Vec::new();
    let mut stack = vec![run_dir.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let Ok(entries) = fs::read_dir(&dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                stack.push(path);
            } else if path.file_name().is_some_and(|name| {
                name.to_string_lossy().starts_with("quality_summary")
                    || name.to_string_lossy() == "run_manifest.json"
            }) {
                found.push(path);
            }
        }
    }
    found.into_iter()
}

fn run_prepared_mkgrd(
    prepared: PreparedMkgrdInput,
    mut args: impl Iterator<Item = String>,
) -> Result<(), String> {
    let project_workdir = prepared.project_run_dir.clone();
    let mut namelist = prepared.namelist;
    let mut project = prepared.project;
    let mut max_tris = match project.as_ref() {
        Some(spec) => project_triangle_budget(&spec.config)?,
        None => namelist_triangle_budget(&namelist),
    };
    let mut run_refine_passthrough = false;
    let mut run_refine_landtype_source = false;
    let mut run_mask_restart_ocean = false;
    let mut run_mask_restart_patch = false;
    let mut run_mask_restart_area_judge = false;
    let mut run_mask_restart_area_judge_refine = false;
    let mut run_mask_restart_area_judge_refine_landtype_source = false;
    let mut source_gridnum_perdegree: Option<usize> = None;
    let mut source_nlons: Option<usize> = None;
    let mut source_nlats: Option<usize> = None;
    let mut source_first_triangle_id: usize = 1;
    let mut restart_refine_initial_gridfile: Option<PathBuf> = None;
    let mut mask_restart_max_iter: i32 = 0;
    let mut mask_postproc_num_vertex: Option<usize> = None;
    let mut quiet = false;
    let mut cli_mpas_format: Option<earthmesh_project::MpasNetcdfFormat> = None;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--quiet" => {
                quiet = true;
            }
            "--mpas-format" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--mpas-format requires netcdf4 or cdf5"))?;
                cli_mpas_format = Some(
                    earthmesh_project::MpasNetcdfFormat::parse_str(&value)
                        .map_err(|msg| usage(&msg))?,
                );
            }
            "--max-tris" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--max-tris requires a value"))?;
                max_tris = parse_positive_usize("--max-tris", &value)?;
            }
            "--run-refine-passthrough" => {
                run_refine_passthrough = true;
            }
            "--run-refine-landtype-source" => {
                run_refine_landtype_source = true;
            }
            "--run-mask-restart-ocean" => {
                run_mask_restart_ocean = true;
            }
            "--run-mask-restart-patch" => {
                run_mask_restart_patch = true;
            }
            "--run-mask-restart-area-judge" => {
                run_mask_restart_area_judge = true;
            }
            "--run-mask-restart-area-judge-refine" => {
                run_mask_restart_area_judge_refine = true;
            }
            "--run-mask-restart-area-judge-refine-landtype-source" => {
                run_mask_restart_area_judge_refine_landtype_source = true;
            }
            "--restart-refine-initial-gridfile" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--restart-refine-initial-gridfile requires a value"))?;
                restart_refine_initial_gridfile = Some(PathBuf::from(value));
            }
            "--source-gridnum-perdegree" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--source-gridnum-perdegree requires a value"))?;
                source_gridnum_perdegree =
                    Some(parse_positive_usize("--source-gridnum-perdegree", &value)?);
            }
            "--source-nlons" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--source-nlons requires a value"))?;
                source_nlons = Some(parse_positive_usize("--source-nlons", &value)?);
            }
            "--source-nlats" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--source-nlats requires a value"))?;
                source_nlats = Some(parse_positive_usize("--source-nlats", &value)?);
            }
            "--source-first-triangle-id" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--source-first-triangle-id requires a value"))?;
                source_first_triangle_id =
                    parse_positive_usize("--source-first-triangle-id", &value)?;
            }
            "--mask-restart-max-iter" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--mask-restart-max-iter requires a value"))?;
                mask_restart_max_iter = parse_nonnegative_i32("--mask-restart-max-iter", &value)?;
            }
            "--mask-postproc-num-vertex" => {
                let value = args
                    .next()
                    .ok_or_else(|| usage("--mask-postproc-num-vertex requires a value"))?;
                mask_postproc_num_vertex =
                    Some(parse_positive_usize("--mask-postproc-num-vertex", &value)?);
            }
            "-h" | "--help" => return Err(usage("")),
            other => return Err(usage(&format!("unknown argument {other}"))),
        }
    }

    let mut _mpas_override_cleanup = TempPathGuard(None);
    if let Some(fmt) = cli_mpas_format {
        if let Some(spec) = project.as_mut() {
            if !matches!(
                spec.config.target.model_format,
                earthmesh_project::ModelFormat::Mpas
                    | earthmesh_project::ModelFormat::MpasOcean
                    | earthmesh_project::ModelFormat::MpasSimple
            ) {
                return Err(format!(
                    "--mpas-format requires an MPAS target (Mpas, MpasOcean, or MpasSimple), got {:?}",
                    spec.config.target.model_format
                ));
            }
            spec.config.delivery.mpas_netcdf_format = Some(fmt);
        } else {
            let (staged_path, temp_dir) = stage_namelist_with_mpas_format(&namelist, fmt)?;
            namelist = staged_path;
            _mpas_override_cleanup.0 = Some(temp_dir);
        }
    }

    let has_explicit_execution_mode = run_refine_passthrough
        || run_refine_landtype_source
        || run_mask_restart_ocean
        || run_mask_restart_patch
        || run_mask_restart_area_judge
        || run_mask_restart_area_judge_refine
        || run_mask_restart_area_judge_refine_landtype_source;
    if has_explicit_execution_mode && project.is_some() {
        return Err(
            "project execution requires the default --project path for final mesh admission and model delivery; remove explicit low-level execution switches, or use a standalone namelist for low-level execution"
                .to_string(),
        );
    }

    let contents = fs::read_to_string(&namelist)
        .map_err(|err| format!("failed to read namelist {namelist}: {err}"))?;
    let config = earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&contents)
        .map_err(|err| format!("failed to parse namelist {namelist}: {err}"))?;
    let worker_count =
        usize::try_from(config.openmp).map_err(|_| "NL%openmp must be positive".to_string())?;
    earthmesh_mesh::configure_global_thread_pool(worker_count).map_err(|err| err.to_string())?;

    let workdir = match project_workdir {
        Some(path) => path,
        None => env::current_dir().map_err(|err| err.to_string())?,
    };
    if !has_explicit_execution_mode {
        let mut auto_refine_state = project
            .as_ref()
            .filter(|spec| {
                spec.config.quality.on_violation == earthmesh_project::ViolationPolicy::AutoRefine
                    && !spec.config.refinement.backend.owns_quality_repair()
            })
            .map(|spec| {
                let target_nxp = spec.config.try_lower()?.mkgrd.requested_nxp();
                Ok::<_, String>(earthmesh_project::AutoRefineState::new(
                    spec.config.refinement.max_passes,
                    target_nxp,
                ))
            })
            .transpose()?;
        let mut pending_quality_repair: Option<(
            earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport,
            PathBuf,
        )> = None;
        let mut last_acceptable_report = None;
        let mut last_acceptable_quality = None;
        let mut report = loop {
            let (engine_result, candidate_namelist) = if let Some((report, path)) =
                pending_quality_repair.take()
            {
                (Ok(report), Some(path))
            } else {
                (
                    earthmesh_cli::mkgrd_default_restart_handoff::run_mkgrd_default_with_base_delivery(
                        PathBuf::from(&namelist),
                        &workdir,
                        max_tris,
                        mask_restart_max_iter,
                        restart_refine_initial_gridfile.as_deref(),
                        source_gridnum_perdegree,
                        source_first_triangle_id,
                        mask_postproc_num_vertex,
                        project.is_none(),
                    ),
                    None,
                )
            };
            let report = match engine_result {
                Ok(report) => report,
                Err(err) => {
                    let message = err.to_string();
                    if let Some(state) = auto_refine_state.as_mut() {
                        if let earthmesh_project::AutoRefineAction::AbortEngine { pass, message } =
                            state.transition(earthmesh_project::AutoRefineEvent::EngineFailed(
                                message.clone(),
                            ))
                        {
                            return Err(format!(
                                "auto_refine engine failed at pass {pass}: {message}"
                            ));
                        }
                    }
                    return Err(message);
                }
            };
            let was_quality_repair_candidate = candidate_namelist.is_some();
            let Some(spec) = project.as_mut() else {
                break report;
            };
            if spec.config.quality.on_violation != earthmesh_project::ViolationPolicy::AutoRefine {
                break report;
            }
            let Some(gridfile) = final_gridfile(&report) else {
                return Err(
                    "auto_refine requires a completed gridfile-producing project run".to_string(),
                );
            };
            let quality_namelist = candidate_namelist
                .as_deref()
                .unwrap_or_else(|| std::path::Path::new(&namelist));
            let quality = project_quality_report_with_namelist(spec, gridfile, quality_namelist)?;
            let verdict = quality.verdict;
            let current_pass = auto_refine_state
                .as_ref()
                .map(earthmesh_project::AutoRefineState::current_pass)
                .unwrap_or(spec.config.refinement.max_passes);
            eprintln!(
                "earthmesh_cli: auto_refine quality={} level={}",
                verdict.as_str(),
                current_pass
            );
            if spec.config.refinement.backend.owns_quality_repair() {
                let owner = match spec.config.refinement.backend {
                    earthmesh_project::RefinementBackend::Certified => "CMRC",
                    earthmesh_project::RefinementBackend::Cvsm => "CVSM",
                    _ => unreachable!("only repair-owning backends enter this branch"),
                };
                let reason = match verdict {
                    earthmesh_quality::QualityLevel::Pass => "internal quality gates passed",
                    earthmesh_quality::QualityLevel::Warn => {
                        "transactional backend kept its certified mesh; Method-C local repair is not applicable"
                    }
                    earthmesh_quality::QualityLevel::Fail => {
                        return Err(format!(
                            "{owner} internal quality repair ended with verdict=fail"
                        ));
                    }
                };
                let reason = format!("{owner} {reason}");
                record_auto_refine_decision(
                    current_pass,
                    if verdict == earthmesh_quality::QualityLevel::Pass {
                        "complete"
                    } else {
                        "kept"
                    },
                    &reason,
                    None,
                    gridfile,
                    gridfile,
                    None,
                    verdict,
                    verdict,
                    &[],
                )?;
                if verdict != earthmesh_quality::QualityLevel::Pass {
                    eprintln!("earthmesh_cli: warning: {reason}; keeping the {owner} mesh");
                }
                break report;
            }
            if let Some(previous_quality) = last_acceptable_quality.take() {
                let regressions = quality.guarded_metric_regressions(&previous_quality);
                if earthmesh_cli::project_quality::select_auto_refine_candidate(
                    &previous_quality,
                    &quality,
                ) == earthmesh_cli::project_quality::AutoRefineCandidateSelection::Baseline
                {
                    let fallback = last_acceptable_report.take().ok_or_else(|| {
                        "auto_refine rollback report was not retained".to_string()
                    })?;
                    let selected_gridfile = final_gridfile(&fallback).ok_or_else(|| {
                        "auto_refine rollback gridfile was not retained".to_string()
                    })?;
                    record_auto_refine_decision(
                        current_pass,
                        "rejected",
                        "candidate did not strictly improve all guarded quality metrics",
                        Some(selected_gridfile),
                        gridfile,
                        selected_gridfile,
                        Some(previous_quality.verdict),
                        verdict,
                        previous_quality.verdict,
                        &regressions,
                    )?;
                    eprintln!(
                        "earthmesh_cli: warning: auto_refine rejected pass {current_pass} because the candidate did not strictly improve quality ({} -> {}); keeping the previous mesh",
                        previous_quality.verdict.as_str(),
                        verdict.as_str()
                    );
                    enforce_project_quality_policy(
                        spec.config.quality.on_violation,
                        previous_quality.verdict,
                    )?;
                    break fallback;
                }
                let baseline_gridfile = last_acceptable_report
                    .as_ref()
                    .and_then(final_gridfile)
                    .ok_or_else(|| "auto_refine baseline gridfile was not retained".to_string())?;
                record_auto_refine_decision(
                    current_pass,
                    "accepted",
                    "candidate strictly improved quality without guarded regressions",
                    Some(baseline_gridfile),
                    gridfile,
                    gridfile,
                    Some(previous_quality.verdict),
                    verdict,
                    verdict,
                    &regressions,
                )?;
                if let Some(path) = candidate_namelist {
                    namelist = path.to_string_lossy().into_owned();
                }
            }
            if quality.has_unrepairable_failure() {
                return Err(format!(
                    "auto_refine cannot repair final quality failure at level {current_pass}; report={}",
                    gridfile
                        .parent()
                        .unwrap_or_else(|| std::path::Path::new("."))
                        .join("quality_summary.json")
                        .display()
                ));
            }
            let event = if verdict == earthmesh_quality::QualityLevel::Pass {
                earthmesh_project::AutoRefineEvent::QualityPassed
            } else {
                earthmesh_project::AutoRefineEvent::QualityViolation
            };
            let Some(state) = auto_refine_state.as_mut() else {
                return Err("auto_refine orchestration state was not initialized".to_string());
            };
            match state.transition(event) {
                earthmesh_project::AutoRefineAction::Complete { .. } => {
                    if !was_quality_repair_candidate {
                        record_auto_refine_decision(
                            current_pass,
                            "complete",
                            "quality gates passed",
                            None,
                            gridfile,
                            gridfile,
                            None,
                            verdict,
                            verdict,
                            &[],
                        )?;
                    }
                    break report;
                }
                earthmesh_project::AutoRefineAction::Retry { next_pass } => {
                    if quality.repair_cells.is_empty() {
                        record_auto_refine_decision(
                            current_pass,
                            "kept",
                            "no locally repairable connected defect cells",
                            None,
                            gridfile,
                            gridfile,
                            None,
                            verdict,
                            verdict,
                            &[],
                        )?;
                        eprintln!(
                            "earthmesh_cli: warning: auto_refine found no locally repairable cells at pass {current_pass}; keeping the current mesh instead of applying an unscoped global refinement"
                        );
                        break report;
                    }
                    let parent_gridfile = refinement_parent_gridfile(&report).ok_or_else(|| {
                        "auto_refine local quality repair requires the unmasked Method-C parent gridfile"
                            .to_string()
                    })?;
                    let quality_dir = gridfile
                        .parent()
                        .unwrap_or_else(|| std::path::Path::new("."));
                    let repair_dir = quality_dir
                        .join("quality_auto_refine")
                        .join(format!("pass_{next_pass}"));
                    let adapter =
                        match earthmesh_cli::hydro_refinement_runs::run_quality_refinement_adapter(
                            PathBuf::from(&namelist),
                            parent_gridfile,
                            quality_dir.join("quality_repair_cells.geojson"),
                            quality_dir.join("quality_repair_plan.json"),
                            repair_dir.join("adapter.nml"),
                            &workdir,
                            max_tris,
                            source_gridnum_perdegree,
                        ) {
                            Ok(adapter) => adapter,
                            Err(error) if keep_mesh_after_repair_error(verdict) => {
                                let reason = format!("local quality repair unavailable: {error}");
                                record_auto_refine_decision(
                                    current_pass,
                                    "kept",
                                    &reason,
                                    None,
                                    gridfile,
                                    gridfile,
                                    None,
                                    verdict,
                                    verdict,
                                    &[],
                                )?;
                                eprintln!(
                                    "earthmesh_cli: warning: {reason}; keeping the current mesh"
                                );
                                break report;
                            }
                            Err(error) => {
                                return Err(format!(
                                "auto_refine local quality repair pass {next_pass} failed: {error}"
                            ));
                            }
                        };
                    eprintln!(
                        "earthmesh_cli: auto_refine applying {} local quality targets at pass {next_pass}",
                        quality.repair_cells.len()
                    );
                    last_acceptable_quality = Some(quality);
                    last_acceptable_report = Some(report);
                    pending_quality_repair = Some((
                        earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport::RefinePipeline(
                            adapter.pipeline,
                        ),
                        adapter.adapter_namelist,
                    ));
                }
                earthmesh_project::AutoRefineAction::CapReached { cap, .. } => {
                    if verdict == earthmesh_quality::QualityLevel::Fail {
                        return Err(format!(
                            "auto_refine reached the supported level cap {cap} with verdict=fail"
                        ));
                    }
                    eprintln!(
                        "earthmesh_cli: warning: auto_refine reached the supported level cap {cap}; keeping the last valid mesh"
                    );
                    if !was_quality_repair_candidate {
                        record_auto_refine_decision(
                            current_pass,
                            "cap_reached",
                            "supported AutoRefine level cap reached",
                            None,
                            gridfile,
                            gridfile,
                            None,
                            verdict,
                            verdict,
                            &[],
                        )?;
                    }
                    break report;
                }
                earthmesh_project::AutoRefineAction::AbortEngine { .. } => {
                    return Err(
                        "auto_refine quality transition produced an engine-failure action"
                            .to_string(),
                    );
                }
            }
        };
        let mut selected_project_gridfile =
            final_gridfile(&report).map(std::path::Path::to_path_buf);
        if let Some(spec) = project.as_ref() {
            if spec.config.hydro_execution_plan()?.is_some() {
                let gridfile = selected_project_gridfile.as_deref().ok_or_else(|| {
                    "project hydro closed loop requires a completed gridfile-producing run"
                        .to_string()
                })?;
                let refinement_parent = refinement_parent_gridfile(&report).unwrap_or(gridfile);
                let hydro_dir = earthmesh_project::project_hydro_output_dir(gridfile);
                let closed =
                    earthmesh_cli::project_hydro_closed_loop::run_project_hydro_closed_loop(
                        &spec.config,
                        &spec.path,
                        PathBuf::from(&namelist),
                        gridfile,
                        refinement_parent,
                        &hydro_dir,
                        &workdir,
                        max_tris,
                        source_gridnum_perdegree,
                    )
                    .map_err(|err| format!("project hydro closed loop: {err}"))?
                    .ok_or_else(|| {
                        "configured project hydro closed loop returned no report".to_string()
                    })?;
                eprintln!(
                    "earthmesh_cli: project hydro final gridfile={}",
                    closed.final_gridfile.display()
                );
                selected_project_gridfile = Some(closed.final_gridfile.clone());
                if spec.config.quality.on_violation == earthmesh_project::ViolationPolicy::Block
                    && closed.final_coupling_quality_verdict.as_deref() == Some("fail")
                {
                    return Err(format!(
                        "project coupling quality gate failed under block policy after hydro closed loop; report={}",
                        closed.manifest_path.display()
                    ));
                }
                if let Some(adapter) = closed.refinement {
                    namelist = adapter.adapter_namelist.to_string_lossy().into_owned();
                    report = earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport::RefinePipeline(adapter.pipeline);
                }
            }
            if let Some(gridfile) = selected_project_gridfile.as_deref() {
                // The selected mesh may differ from the engine report after hydro or
                // AutoRefine. Audit it, not a rejected candidate or global parent.
                let out_dir = gridfile
                    .parent()
                    .unwrap_or_else(|| std::path::Path::new("."))
                    .join("final_quality");
                let final_quality = earthmesh_cli::project_quality::admit_project_final_gridfile(
                    &spec.config,
                    gridfile,
                    &out_dir,
                    Some(std::path::Path::new(&namelist)),
                )?;
                println!(
                    "project_final_quality={}",
                    out_dir.join("quality_summary.json").display()
                );
                println!(
                    "project_final_quality_verdict={}",
                    final_quality.verdict.as_str()
                );
                let mut model_artifacts = std::collections::BTreeMap::new();
                let mut adapter_skip_reason = None;
                let icon_nests = icon_nest_run(&report);
                if let Some(nests) = icon_nests {
                    // A nested run published its ICON grid set with the
                    // global grid it was cut from; the lone-grid writer would
                    // only repeat the global grid without the nests' links.
                    for (role, path) in nests.model_artifacts() {
                        println!("{role}={}", path.display());
                        model_artifacts.insert(role, path);
                    }
                } else if spec.config.target.model_format != earthmesh_project::ModelFormat::CoLM {
                    let parent =
                        refinement_parent_gridfile(&report).filter(|parent| *parent != gridfile);
                    let nxp = usize::try_from(spec.config.try_lower()?.mkgrd.nxp)
                        .ok()
                        .filter(|&n| n > 0);
                    let mpas_netcdf_format =
                        spec.config.delivery.mpas_netcdf_format.unwrap_or_default();
                    let registry = earthmesh_delivery::ModelDeliveryRegistry::default_registry();
                    let outcome = registry
                        .deliver(earthmesh_delivery::ModelDeliveryRequest {
                            gridfile,
                            parent,
                            quality: &final_quality,
                            format: spec.config.target.model_format,
                            cell: spec.config.target.cell,
                            nxp,
                            mpas_netcdf_format,
                            admitted_points: None,
                            parent_topology_verified: false,
                            defer_model_exports: false,
                            policy: earthmesh_delivery::ModelDeliveryPolicy::StrictProject,
                        })
                        .map_err(|err| {
                            format!(
                                "project {} final delivery: {err}",
                                spec.config.target.model_format.spec().canonical_name
                            )
                        })?;
                    if let Some(reason) = outcome.skip_reason {
                        eprintln!("earthmesh_cli: {reason}; native gridfile retained");
                        if outcome.artifacts.is_empty()
                            && spec.config.target.model_format
                                == earthmesh_project::ModelFormat::Icon
                            && spec.config.target.cell == earthmesh_project::MeshCellKind::Tri
                        {
                            adapter_skip_reason = Some(reason);
                        }
                    }
                    for (key, val) in outcome.summary_kv {
                        match key {
                            "fvcom_boundary_status" => {
                                if val == "no_open_chains_classified" {
                                    eprintln!("earthmesh_cli: FVCOM has boundary edges but no classified open-boundary chains; boundary conditions and forcing are not certified by mesh export");
                                }
                                println!("{key}={val}");
                            }
                            "icon_stats" | "fvcom_stats" => println!("{val}"),
                            _ => println!("{key}={val}"),
                        }
                    }
                    model_artifacts.extend(outcome.artifacts);
                }
                if let Some(coupled) = coupled_outputs(&report) {
                    for (role, path) in [
                        ("coupled_land_gridfile", coupled.land_output.output.clone()),
                        (
                            "coupled_ocean_gridfile",
                            coupled.ocean_output.output.clone(),
                        ),
                        ("colm_coupling_csv", coupled.coupling_csv.clone()),
                        (
                            "colm_coupling_netcdf",
                            coupled.coupling_netcdf.output.clone(),
                        ),
                        ("colm_coupling_quality", coupled.coupling_quality.clone()),
                        ("colm_coupling_manifest", coupled.manifest.clone()),
                    ] {
                        println!("{role}={}", path.display());
                        model_artifacts.insert(role, path);
                    }
                }
                if let Some(report) = write_project_colm_mesh_delivery(&spec.config, gridfile)? {
                    let pixels_per_degree = spec
                        .config
                        .delivery
                        .colm_mesh
                        .as_ref()
                        .map(|delivery| delivery.pixels_per_degree)
                        .unwrap_or_default();
                    println!("colm_mesh_input={}", report.output.display());
                    model_artifacts.insert("colm_mesh_input", report.output);
                    println!(
                        "colm_mesh_pixels_per_degree={} colm_mesh_shape={}x{} cells={} assigned_pixels={}",
                        pixels_per_degree, report.nlon, report.nlat, report.cells, report.assigned_pixels
                    );
                }
                let (delivery_path, delivery_status) =
                    earthmesh_cli::project_delivery::write_project_delivery_report(
                        &spec.config,
                        gridfile,
                        &out_dir.join("quality_summary.json"),
                        final_quality.verdict,
                        &model_artifacts,
                        adapter_skip_reason.as_deref(),
                    )
                    .map_err(|err| format!("project delivery record: {err}"))?;
                println!("project_delivery_report={}", delivery_path.display());
                println!("project_model_delivery_status={delivery_status}");
                println!("project_final_gridfile={}", gridfile.display());
            } else {
                return Err("project final admission requires a selected gridfile".to_string());
            }
        }
        if !quiet {
            match &report {
                earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport::Dispatch(report) => {
                    print_top_level_dispatch_report(report);
                }
                earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport::RefinePipeline(
                    run,
                ) => {
                    print_refine_pipeline_report(run);
                }
            }
        }
        return Ok(());
    }

    let refine_modes = run_refine_passthrough as u8 + run_refine_landtype_source as u8;
    if refine_modes > 1 {
        return Err(usage("refine execution flags are mutually exclusive"));
    }
    let mask_restart_modes = run_mask_restart_ocean as u8
        + run_mask_restart_patch as u8
        + run_mask_restart_area_judge as u8
        + run_mask_restart_area_judge_refine as u8
        + run_mask_restart_area_judge_refine_landtype_source as u8;
    if run_mask_restart_ocean && refine_modes > 0 {
        return Err(usage(
            "--run-mask-restart-ocean cannot be combined with refine execution flags",
        ));
    }
    if run_mask_restart_patch && refine_modes > 0 {
        return Err(usage(
            "--run-mask-restart-patch cannot be combined with refine execution flags",
        ));
    }
    if run_mask_restart_area_judge && refine_modes > 0 {
        return Err(usage(
            "--run-mask-restart-area-judge cannot be combined with refine execution flags",
        ));
    }
    if run_mask_restart_area_judge_refine && refine_modes > 0 {
        return Err(usage(
            "--run-mask-restart-area-judge-refine cannot be combined with other refine execution flags",
        ));
    }
    if run_mask_restart_area_judge_refine_landtype_source && refine_modes > 0 {
        return Err(usage(
            "--run-mask-restart-area-judge-refine-landtype-source cannot be combined with other refine execution flags",
        ));
    }
    if mask_restart_modes > 1 {
        return Err(usage("mask-restart execution flags are mutually exclusive"));
    }
    if run_mask_restart_ocean {
        let contents = fs::read_to_string(&namelist)
            .map_err(|err| format!("failed to read namelist {namelist}: {err}"))?;
        let config = earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&contents)
            .map_err(|err| format!("failed to parse namelist {namelist}: {err}"))?;
        let num_vertex = match mask_postproc_num_vertex {
            Some(value) => value,
            None => earthmesh_cli::mkgrd_default_restart_handoff::infer_mask_restart_ocean_num_vertex_from_config(&config)
                .map_err(|err| err.to_string())?,
        };
        let report = earthmesh_cli::mkgrd_mask_restart::run_mkgrd_mask_restart_ocean_namelist(
            PathBuf::from(&namelist),
            &workdir,
            mask_restart_max_iter,
            earthmesh_cli::mask_postproc_types::MaskPostprocOceanRunOptions {
                mask_sea_ratio: config.mask_sea_ratio,
                num_vertex,
            },
        )
        .map_err(|err| err.to_string())?;

        print_mask_restart_ocean_report(&report);
        return Ok(());
    }
    if run_mask_restart_patch {
        let report = earthmesh_cli::mkgrd_mask_restart::run_mkgrd_mask_restart_patch_namelist(
            PathBuf::from(&namelist),
            &workdir,
            mask_restart_max_iter,
        )
        .map_err(|err| err.to_string())?;

        print_mask_restart_patch_report(&report);
        return Ok(());
    }
    if run_mask_restart_area_judge {
        let report = match (source_gridnum_perdegree, source_nlons, source_nlats) {
            (Some(gridnum_perdegree), Some(nlons_source), Some(nlats_source)) => {
                earthmesh_cli::mkgrd_mask_restart::run_mkgrd_mask_restart_area_judge_global_source_namelist(
                    PathBuf::from(&namelist),
                    &workdir,
                    mask_restart_max_iter,
                    gridnum_perdegree,
                    nlons_source,
                    nlats_source,
                    mask_postproc_num_vertex,
                )
            }
            (None, None, None) => {
                earthmesh_cli::mkgrd_mask_restart::run_mkgrd_mask_restart_area_judge_configured_global_source_namelist(
                    PathBuf::from(&namelist),
                    &workdir,
                    mask_restart_max_iter,
                    mask_postproc_num_vertex,
                )
            }
            _ => Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "--run-mask-restart-area-judge source-grid override requires all of --source-gridnum-perdegree, --source-nlons, and --source-nlats",
            )),
        }
        .map_err(|err| err.to_string())?;
        print_mask_restart_area_judge_report(&report);
        return Ok(());
    }
    if run_mask_restart_area_judge_refine {
        return Err(
            "--run-mask-restart-area-judge-refine source-state handoff was removed; use --run-mask-restart-area-judge-refine-landtype-source or Method-C-direct hfield refinement".to_string(),
        );
    }
    if run_mask_restart_area_judge_refine_landtype_source {
        let initial_gridfile = infer_restart_refine_initial_gridfile_arg(
            &namelist,
            restart_refine_initial_gridfile.as_deref(),
        )?;
        fs::metadata(&initial_gridfile).map_err(|err| {
            format!(
                "--restart-refine-initial-gridfile could not read {}: {err}",
                initial_gridfile.display()
            )
        })?;
        let refine_namelist =
            write_restart_refine_namelist(&namelist, &workdir, &initial_gridfile)?;
        let report = earthmesh_cli::run_refine_pipeline_with_delivery(
            &refine_namelist,
            &workdir,
            max_tris,
            source_gridnum_perdegree,
            true,
        )
        .map_err(|err| err.to_string())?;
        let _ = source_first_triangle_id;
        let _ = mask_postproc_num_vertex;
        println!("mask_restart_action=MethodCRefine");
        print_refine_pipeline_report(&report);
        return Ok(());
    }
    if run_refine_landtype_source {
        let namelist_path = PathBuf::from(&namelist);
        let report = earthmesh_cli::run_refine_pipeline_with_delivery(
            &namelist_path,
            &workdir,
            max_tris,
            source_gridnum_perdegree,
            true,
        )
        .map_err(|err| err.to_string())?;
        print_refine_pipeline_report(&report);
        return Ok(());
    }

    if run_refine_passthrough {
        let report = earthmesh_cli::run_refine_pipeline_with_delivery(
            PathBuf::from(namelist),
            &workdir,
            max_tris,
            source_gridnum_perdegree,
            true,
        )
        .map_err(|err| err.to_string())?;
        print_refine_pipeline_report(&report);
        return Ok(());
    }

    Err("internal error: explicit mkgrd execution mode was not dispatched".to_string())
}

/// The gridinit ceiling a namelist run needs, read from the resolution it asked
/// for.
///
/// `project_triangle_budget` already sizes this from NXP and treats 100,000 as
/// a floor. The namelist path used the same literal as a fixed ceiling and
/// never looked at NXP at all, so the same number played opposite roles in the
/// two paths: a global run at NXP 71 or above -- 20 * 71^2 is 100,820
/// triangles -- died in gridinit with "triangle count exceeds max_tris", while
/// the identical resolution through `--project` was given room for it. Nothing
/// about 100,000 corresponds to a real limit; `max_tris` is only ever compared
/// against, never allocated from.
///
/// The floor stays, so this can only raise the ceiling, never lower it: a run
/// that passed before still passes. A namelist that cannot be read or parsed
/// falls back to the floor rather than failing here -- the later stages parse
/// it again and report the real problem with the context to explain it.
fn checked_scale_by_pow4(base: usize, passes: u32) -> Option<usize> {
    let shift = passes.checked_mul(2)?;
    let factor = 1usize.checked_shl(shift)?;
    base.checked_mul(factor)
}

const DEFAULT_TRIANGLE_BUDGET_FLOOR: usize = 100_000;

fn refine_triangle_budget(
    base: usize,
    passes: u32,
    max_cells_cap: Option<usize>,
) -> Result<usize, String> {
    let mut budget = base.max(DEFAULT_TRIANGLE_BUDGET_FLOOR);
    if let Some(max_cells) = max_cells_cap {
        budget = budget.max(max_cells);
    }
    match checked_scale_by_pow4(base, passes) {
        Some(scaled) => Ok(budget.max(scaled)),
        None if max_cells_cap.is_some() => Ok(budget),
        None => Err("project refined triangle budget exceeds this platform".to_string()),
    }
}

fn namelist_triangle_budget(namelist_source: &str) -> usize {
    let Ok(contents) = fs::read_to_string(namelist_source) else {
        return DEFAULT_TRIANGLE_BUDGET_FLOOR;
    };
    let Ok(config) = earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&contents) else {
        return DEFAULT_TRIANGLE_BUDGET_FLOOR;
    };
    let Ok(nxp) = usize::try_from(config.nxp) else {
        return DEFAULT_TRIANGLE_BUDGET_FLOOR;
    };
    let Some(base) = 20usize
        .checked_mul(nxp)
        .and_then(|scaled| scaled.checked_mul(nxp))
    else {
        return DEFAULT_TRIANGLE_BUDGET_FLOOR;
    };
    if !config.refine {
        return base.max(DEFAULT_TRIANGLE_BUDGET_FLOOR);
    }

    let mut max_cells_cap: Option<usize> = None;
    if config
        .refine_backend
        .trim()
        .eq_ignore_ascii_case("certified")
        || earthmesh_inputs::namelist_reader::namelist_has_section(&contents, "certified")
    {
        if let Ok(certified) = earthmesh_cli::read_certified_options(&contents) {
            max_cells_cap = Some(max_cells_cap.map_or(certified.maximum_cells, |cur| {
                cur.max(certified.maximum_cells)
            }));
        }
    }
    if config.refine_backend.trim().eq_ignore_ascii_case("cvsm")
        || earthmesh_inputs::namelist_reader::namelist_has_section(&contents, "cvsm")
    {
        if let Ok(cvsm) = earthmesh_cli::read_cvsm_options(&contents) {
            max_cells_cap =
                Some(max_cells_cap.map_or(cvsm.maximum_cells, |cur| cur.max(cvsm.maximum_cells)));
        }
    }

    let passes = earthmesh_core::RefineConfig::from_mkrefine_namelist(
        &contents,
        config.mesh_type.trim(),
        config.mode_grid.trim(),
    )
    .map(|refine| {
        let spc_passes = if refine.refine_spc {
            usize::try_from(refine.max_iter_spc.max(0)).unwrap_or(0)
        } else {
            0
        };
        let cal_passes = if refine.refine_cal {
            usize::try_from(refine.max_iter_cal.max(0)).unwrap_or(0)
        } else {
            0
        };
        spc_passes.max(cal_passes).min(8) as u32
    })
    .unwrap_or(0);

    refine_triangle_budget(base, passes, max_cells_cap).unwrap_or_else(|_| {
        max_cells_cap
            .unwrap_or(base)
            .max(DEFAULT_TRIANGLE_BUDGET_FLOOR)
    })
}

fn project_triangle_budget(config: &earthmesh_project::ProjectConfig) -> Result<usize, String> {
    let target_nxp = config.try_lower()?.mkgrd.requested_nxp();
    let nxp =
        usize::try_from(target_nxp).map_err(|_| "project NXP must be positive".to_string())?;
    let base = 20usize
        .checked_mul(nxp)
        .and_then(|value| value.checked_mul(nxp))
        .ok_or_else(|| "project base triangle count exceeds this platform".to_string())?;
    let passes = if config.quality.on_violation == earthmesh_project::ViolationPolicy::AutoRefine
        && !config.refinement.backend.owns_quality_repair()
    {
        earthmesh_project::auto_refine_level_cap(target_nxp)
    } else if config.refinement.enabled {
        config.refinement.max_passes
    } else {
        0
    };
    let max_cells_cap = if config.refinement.enabled {
        match config.refinement.backend {
            earthmesh_project::RefinementBackend::Cvsm => {
                Some(config.refinement.cvsm.maximum_cells)
            }
            earthmesh_project::RefinementBackend::Certified => {
                Some(config.refinement.certified.maximum_cells)
            }
            _ => None,
        }
    } else {
        None
    };
    refine_triangle_budget(base, u32::from(passes), max_cells_cap)
}

fn final_gridfile(
    report: &earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport,
) -> Option<&std::path::Path> {
    use earthmesh_cli::mkgrd_run_types::{
        MkgrdTopLevelDefaultRestartRefineRunReport as DefaultReport,
        MkgrdTopLevelDispatchRunReport as DispatchReport,
    };
    match report {
        DefaultReport::RefinePipeline(run) => Some(run.output.output.as_path()),
        DefaultReport::Dispatch(DispatchReport::Gridinit(run)) => {
            Some(run.gridfile.output.as_path())
        }
        DefaultReport::Dispatch(DispatchReport::RefinePipeline(run)) => {
            Some(run.output.output.as_path())
        }
        _ => None,
    }
}

fn icon_nest_run(
    report: &earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport,
) -> Option<&earthmesh_cli::mkgrd_run_types::IconNestRunRecord> {
    use earthmesh_cli::mkgrd_run_types::{
        MkgrdTopLevelDefaultRestartRefineRunReport as DefaultReport,
        MkgrdTopLevelDispatchRunReport as DispatchReport,
    };
    match report {
        DefaultReport::RefinePipeline(run)
        | DefaultReport::Dispatch(DispatchReport::RefinePipeline(run)) => {
            run.icon_nest_run.as_ref()
        }
        _ => None,
    }
}

fn coupled_outputs(
    report: &earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport,
) -> Option<&earthmesh_cli::mkgrd_run_types::RefineCoupledOutputReport> {
    use earthmesh_cli::mkgrd_run_types::{
        MkgrdTopLevelDefaultRestartRefineRunReport as DefaultReport,
        MkgrdTopLevelDispatchRunReport as DispatchReport,
    };
    match report {
        DefaultReport::RefinePipeline(run)
        | DefaultReport::Dispatch(DispatchReport::RefinePipeline(run)) => {
            run.coupled_outputs.as_ref()
        }
        _ => None,
    }
}

fn refinement_parent_gridfile(
    report: &earthmesh_cli::mkgrd_run_types::MkgrdTopLevelDefaultRestartRefineRunReport,
) -> Option<&std::path::Path> {
    use earthmesh_cli::mkgrd_run_types::{
        MkgrdTopLevelDefaultRestartRefineRunReport as DefaultReport,
        MkgrdTopLevelDispatchRunReport as DispatchReport,
    };
    match report {
        DefaultReport::RefinePipeline(run)
        | DefaultReport::Dispatch(DispatchReport::RefinePipeline(run)) => {
            Some(run.refinement_parent_gridfile())
        }
        DefaultReport::Dispatch(DispatchReport::Gridinit(run)) => Some(
            run.raw_output
                .as_ref()
                .unwrap_or(&run.gridfile)
                .output
                .as_path(),
        ),
        _ => None,
    }
}

fn project_quality_report_with_namelist(
    spec: &ProjectRunSpec,
    gridfile: &std::path::Path,
    quality_namelist: &std::path::Path,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    let out_dir = gridfile
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    earthmesh_cli::project_quality::write_project_quality_report_with_namelist(
        &spec.config,
        gridfile,
        out_dir,
        Some(quality_namelist),
    )
}

fn keep_mesh_after_repair_error(verdict: earthmesh_quality::QualityLevel) -> bool {
    verdict == earthmesh_quality::QualityLevel::Warn
}

#[allow(clippy::too_many_arguments)]
fn record_auto_refine_decision(
    pass: u8,
    decision: &str,
    reason: &str,
    baseline_gridfile: Option<&std::path::Path>,
    candidate_gridfile: &std::path::Path,
    selected_gridfile: &std::path::Path,
    baseline_verdict: Option<earthmesh_quality::QualityLevel>,
    candidate_verdict: earthmesh_quality::QualityLevel,
    selected_verdict: earthmesh_quality::QualityLevel,
    regressions: &[earthmesh_quality::QualityMetricRegression],
) -> Result<(), String> {
    let out_dir = candidate_gridfile
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    let quality_report_for = |gridfile: &std::path::Path| {
        gridfile
            .parent()
            .unwrap_or_else(|| std::path::Path::new("."))
            .join("quality_summary.json")
    };
    let baseline_quality_report = baseline_gridfile.map(quality_report_for);
    let candidate_quality_report = quality_report_for(candidate_gridfile);
    let selected_quality_report = quality_report_for(selected_gridfile);
    earthmesh_cli::project_quality::write_auto_refine_decision(
        out_dir,
        &earthmesh_cli::project_quality::AutoRefineDecision {
            pass,
            decision,
            reason,
            regressions,
            baseline_gridfile,
            candidate_gridfile,
            selected_gridfile,
            baseline_quality_report: baseline_quality_report.as_deref(),
            candidate_quality_report: &candidate_quality_report,
            selected_quality_report: &selected_quality_report,
            baseline_verdict,
            candidate_verdict,
            selected_verdict,
        },
    )?;
    Ok(())
}

fn project_colm_mesh_kind(
    config: &earthmesh_project::ProjectConfig,
) -> Result<Option<earthmesh_cli::unstructured_mesh_support::GridfileCellKind>, String> {
    let Some(_colm_mesh) = &config.delivery.colm_mesh else {
        return Ok(None);
    };
    if config.target.model_format != earthmesh_project::ModelFormat::CoLM {
        return Err("delivery colm_mesh requires target.model_format=CoLM".to_string());
    }
    Ok(Some(match config.target.cell {
        earthmesh_project::MeshCellKind::Tri => {
            earthmesh_cli::unstructured_mesh_support::GridfileCellKind::Tri
        }
        earthmesh_project::MeshCellKind::Hex => {
            earthmesh_cli::unstructured_mesh_support::GridfileCellKind::Hex
        }
    }))
}

fn project_colm_mesh_output_path(gridfile: &std::path::Path) -> std::path::PathBuf {
    let directory = gridfile
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    let stem = gridfile
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("gridfile");
    directory
        .join("standard")
        .join(format!("CoLM_{stem}_mesh.nc"))
}

fn write_project_colm_mesh_delivery(
    config: &earthmesh_project::ProjectConfig,
    gridfile: &std::path::Path,
) -> Result<Option<earthmesh_cli::colm_mesh_input::ColmMeshInputReport>, String> {
    let Some(kind) = project_colm_mesh_kind(config)? else {
        return Ok(None);
    };
    let colm_mesh = config
        .delivery
        .colm_mesh
        .as_ref()
        .expect("kind is present only when colm delivery is configured");
    if colm_mesh.pixels_per_degree == 0 {
        return Err("delivery colm_mesh pixels_per_degree must be positive".to_string());
    }
    let output = project_colm_mesh_output_path(gridfile);
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent).map_err(|err| {
            format!(
                "create CoLM mesh delivery directory {}: {err}",
                parent.display()
            )
        })?;
    }
    earthmesh_cli::colm_mesh_input::write_colm_mesh_from_gridfile_with_kind(
        gridfile,
        &output,
        colm_mesh.pixels_per_degree,
        kind,
    )
    .map(Some)
    .map_err(|err| {
        format!(
            "write CoLM mesh input from selected project gridfile {} at {} px/degree: {err}",
            gridfile.display(),
            colm_mesh.pixels_per_degree
        )
    })
}

pub(crate) use earthmesh_cli::project_quality::enforce_project_quality_policy;

#[cfg(test)]
mod tests {
    use super::*;
    use earthmesh_project::{
        ColmMeshDeliveryConfig, DomainConfig, MeshCellKind, MeshIntentPreset, ModelFormat,
        ProjectConfig, RefinementBackend, ResolutionSpec, ViolationPolicy,
    };
    use earthmesh_quality::QualityLevel;
    use std::path::Path;
    use std::sync::Mutex;

    static NETCDF_TEST_LOCK: Mutex<()> = Mutex::new(());

    fn write_tiny_hex_gridfile(path: &Path) {
        let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
        for (name, length) in [
            ("sjx_points", 4),
            ("lbx_points", 1),
            ("dimb", 3),
            ("dimc", 4),
        ] {
            file.add_dimension(name, length).unwrap();
        }
        file.add_variable::<f64>("GLONM", &["sjx_points"])
            .unwrap()
            .put_values(&[100.0, 104.0, 104.0, 100.0], ..)
            .unwrap();
        file.add_variable::<f64>("GLATM", &["sjx_points"])
            .unwrap()
            .put_values(&[20.0, 20.0, 22.0, 22.0], ..)
            .unwrap();
        file.add_variable::<f64>("GLONW", &["lbx_points"])
            .unwrap()
            .put_values(&[102.0], ..)
            .unwrap();
        file.add_variable::<f64>("GLATW", &["lbx_points"])
            .unwrap()
            .put_values(&[21.0], ..)
            .unwrap();
        file.add_variable::<i32>("itab_m%iw", &["sjx_points", "dimb"])
            .unwrap()
            .put_values(&[1; 12], ..)
            .unwrap();
        file.add_variable::<i32>("itab_w%im", &["lbx_points", "dimc"])
            .unwrap()
            .put_values(&[1, 2, 3, 4], ..)
            .unwrap();
        file.add_variable::<i32>("n_ngrwm", &["lbx_points"])
            .unwrap()
            .put_values(&[4], ..)
            .unwrap();
        file.close().unwrap();
    }

    #[test]
    fn project_block_policy_rejects_failed_quality() {
        let err =
            enforce_project_quality_policy(ViolationPolicy::Block, QualityLevel::Fail).unwrap_err();
        assert!(err.contains("quality gate failed"));
    }

    #[test]
    fn auto_refine_keeps_warn_but_not_fail_when_repair_is_unavailable() {
        assert!(keep_mesh_after_repair_error(QualityLevel::Warn));
        assert!(!keep_mesh_after_repair_error(QualityLevel::Fail));
    }

    #[test]
    fn certified_backend_is_not_a_method_c_quality_repair_candidate() {
        assert!(RefinementBackend::Certified.owns_quality_repair());
        assert!(!RefinementBackend::MethodC.owns_quality_repair());
        assert!(!RefinementBackend::RedGreen.owns_quality_repair());
    }

    #[test]
    fn project_warn_policy_keeps_failed_mesh() {
        enforce_project_quality_policy(ViolationPolicy::Warn, QualityLevel::Fail)
            .expect("warn policy must not block");
    }

    #[test]
    fn project_auto_refine_policy_rejects_failed_selected_mesh() {
        let err = enforce_project_quality_policy(ViolationPolicy::AutoRefine, QualityLevel::Fail)
            .unwrap_err();
        assert!(err.contains("on_violation=auto_refine"), "{err}");
    }

    #[test]
    fn project_colm_mesh_delivery_is_opt_in_and_uses_target_cell_kind() {
        let mut project = ProjectConfig::scaffold(
            "colm_kind",
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        assert_eq!(project_colm_mesh_kind(&project).unwrap(), None);

        project.delivery.colm_mesh = Some(ColmMeshDeliveryConfig {
            pixels_per_degree: 240,
        });
        project.quality.on_violation = ViolationPolicy::Warn;
        project.target.cell = MeshCellKind::Hex;
        assert_eq!(
            project_colm_mesh_kind(&project).unwrap(),
            Some(earthmesh_cli::unstructured_mesh_support::GridfileCellKind::Hex)
        );

        project.target.cell = MeshCellKind::Tri;
        assert_eq!(
            project_colm_mesh_kind(&project).unwrap(),
            Some(earthmesh_cli::unstructured_mesh_support::GridfileCellKind::Tri)
        );
    }

    #[test]
    fn project_colm_mesh_delivery_rejects_non_colm_and_names_standard_output() {
        let mut project = ProjectConfig::scaffold(
            "colm_kind",
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        project.delivery.colm_mesh = Some(ColmMeshDeliveryConfig {
            pixels_per_degree: 240,
        });
        project.target.model_format = ModelFormat::Fvcom;
        assert!(project_colm_mesh_kind(&project)
            .unwrap_err()
            .contains("target.model_format=CoLM"));

        let path = project_colm_mesh_output_path(std::path::Path::new(
            "/tmp/run/gridfile_NXP0040_hex_landmesh.nc4",
        ));
        assert_eq!(
            path,
            std::path::Path::new("/tmp/run/standard/CoLM_gridfile_NXP0040_hex_landmesh_mesh.nc")
        );
    }

    #[test]
    fn project_colm_mesh_delivery_writes_tiny_final_gridfile_next_to_selected_path() {
        let _guard = NETCDF_TEST_LOCK.lock().expect("netcdf lock");
        let root = std::env::temp_dir().join(format!(
            "earthmesh_cli_colm_delivery_write_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let gridfile = root.join("final_selected.nc4");
        write_tiny_hex_gridfile(&gridfile);
        let mut project = ProjectConfig::scaffold(
            "colm_write",
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        project.delivery.colm_mesh = Some(ColmMeshDeliveryConfig {
            pixels_per_degree: 1,
        });
        project.quality.on_violation = ViolationPolicy::Warn;
        let report = write_project_colm_mesh_delivery(&project, &gridfile)
            .expect("delivery write")
            .expect("delivery enabled");
        let expected = root.join("standard/CoLM_final_selected_mesh.nc");
        assert_eq!(report.output, expected);
        assert!(expected.is_file());
        assert_eq!(report.cells, 1);
        assert!(report.assigned_pixels > 0);
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn project_colm_mesh_delivery_rejects_explicit_low_level_modes() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_cli_colm_delivery_low_level_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let mut project = ProjectConfig::scaffold(
            "colm_low_level",
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        project.delivery.colm_mesh = Some(ColmMeshDeliveryConfig {
            pixels_per_degree: 240,
        });
        project.quality.on_violation = ViolationPolicy::Warn;
        let path = root.join("project.yaml");
        fs::write(&path, project.to_yaml().unwrap()).unwrap();

        let err = run_mkgrd_or_project(
            "--project".into(),
            vec![
                path.to_string_lossy().into_owned(),
                "--run-refine-passthrough".into(),
            ]
            .into_iter(),
        )
        .unwrap_err();
        assert!(
            err.contains("project execution requires the default --project path"),
            "{err}"
        );
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn project_triangle_budget_covers_requested_resolution_and_refinement() {
        let mut project = ProjectConfig::scaffold(
            "budget",
            MeshIntentPreset::AtmosphereMpas,
            DomainConfig::Global,
            ResolutionSpec::Nxp(801),
        );
        project.refinement.enabled = false;
        project.quality.on_violation = ViolationPolicy::Warn;
        assert_eq!(project_triangle_budget(&project).unwrap(), 20 * 801 * 801);
        project.refinement.enabled = true;
        project.refinement.max_passes = 3;
        project.refinement.specified_circle =
            Some(earthmesh_project::SpecifiedCircleRefinements::One(
                earthmesh_project::SpecifiedCircleRefinement {
                    lon: 0.0,
                    lat: 0.0,
                    radius_km: 100.0,
                },
            ));

        assert_eq!(project_triangle_budget(&project).unwrap(), 821_249_280);

        project.quality.on_violation = ViolationPolicy::AutoRefine;
        assert_eq!(
            project_triangle_budget(&project).unwrap(),
            20 * 801 * 801 * 4usize.pow(5)
        );
    }

    #[test]
    fn namelist_triangle_budget_covers_cmrc_example_and_refinement_passes() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_cli_namelist_budget_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        let example_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let a3 = example_dir.join("cmrc_atmosphere_a3.nml");
        assert!(namelist_triangle_budget(a3.to_str().unwrap()) >= 20_000_000);

        let quickstart = example_dir.join("00_quickstart_n16.nml");
        assert_eq!(
            namelist_triangle_budget(quickstart.to_str().unwrap()),
            100_000
        );

        let refined_nml = root.join("refined.nml");
        fs::write(
            &refined_nml,
            "&mkgrd\n  NL%EXPNME = 'refined'\n  NL%base_dir = './cases/'\n  NL%mesh_type = 'atmosmesh'\n  NL%mode_grid = 'hex'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = 32\n  NL%refine = .TRUE.\n  NL%gridnum_perdegree = 120\n  NL%niter = 1\n  NL%beta = 1.0\n  NL%relax = 0.035\n  NL%openmp = 1\n  NL%landtype_file = 'none'\n  NL%mask_domain_global = .TRUE.\n  NL%mask_domain_type = 'circle'\n  NL%mask_domain_fprefix = 'none'\n  NL%mask_restart = .FALSE.\n  NL%mask_sea_ratio = 0.5\n  NL%mask_patch_on = .FALSE.\n  NL%mask_patch_type = 'close'\n  NL%mask_patch_fprefix = 'none'\n  NL%output_format = 'MPAS'\n/\n&mkrefine\n  RL%weak_concav_eliminate = .TRUE.\n  RL%Istransition = .TRUE.\n  RL%HALO = 4, 4, 3\n  RL%max_transition_row = 4, 4, 3\n  RL%SpringGlobal_type = 1\n  RL%SpringRegional_type = 0\n  RL%num_rc = 1\n  RL%set_dis_type = 'linear'\n  RL%vertex_pretect_layers = 15\n  RL%niter_refine = 1\n  RL%refine_spc = .TRUE.\n  RL%refine_cal = .FALSE.\n  RL%max_iter_spc = 2\n  RL%mask_refine_spc_type = 'circle'\n  RL%mask_refine_spc_fprefix = './input/refine_spc_circle'\n/\n",
        )
        .unwrap();
        assert_eq!(
            namelist_triangle_budget(refined_nml.to_str().unwrap()),
            20 * 32 * 32 * 16
        );
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn failed_project_command_removes_staging_directory() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_cli_project_command_cleanup_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let project = ProjectConfig::scaffold(
            "cleanup",
            MeshIntentPreset::AtmosphereMpas,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        let path = root.join("project.yaml");
        fs::write(&path, project.to_yaml().unwrap()).unwrap();

        let error = run_mkgrd_or_project(
            "--project".into(),
            vec![path.to_string_lossy().into_owned(), "--unknown".into()].into_iter(),
        )
        .unwrap_err();

        assert!(error.contains("unknown argument"));
        assert!(fs::read_dir(&root).unwrap().all(|entry| {
            !entry
                .unwrap()
                .file_name()
                .to_string_lossy()
                .contains("earthmesh-run")
        }));
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn checked_scale_by_pow4_returns_none_on_overflow() {
        assert_eq!(checked_scale_by_pow4(10, 0), Some(10));
        assert_eq!(checked_scale_by_pow4(10, 2), Some(160));
        assert_eq!(checked_scale_by_pow4(1, 32), None);
        assert_eq!(checked_scale_by_pow4(usize::MAX / 2, 1), None);
    }

    #[test]
    fn rewrite_mkgrd_mpas_netcdf_format_handles_comments_end_and_commas() {
        let raw = "&mkgrd\n  NL%EXPNME = 'test', NL%mesh_type = 'atmosmesh', NL%mode_grid = 'hex', NL%output_format = 'MPAS'\n  / ! trailing comment\n&other\n/\n";
        let updated =
            rewrite_mkgrd_mpas_netcdf_format(raw, earthmesh_project::MpasNetcdfFormat::Cdf5)
                .expect("rewrite should succeed");
        assert!(
            updated.contains("NL%mpas_netcdf_format = 'cdf5'"),
            "{updated}"
        );
        assert!(updated.contains("/ ! trailing comment"), "{updated}");
        let end_raw =
            "&mkgrd\n  NL%mesh_type = 'atmosmesh', NL%mode_grid = 'hex', NL%output_format = 'MPAS', NL%mpas_netcdf_format = 'classic'\n&end\n";
        let end_updated =
            rewrite_mkgrd_mpas_netcdf_format(end_raw, earthmesh_project::MpasNetcdfFormat::Cdf5)
                .expect("rewrite with &end should succeed");
        assert!(
            end_updated.contains("NL%mpas_netcdf_format = 'cdf5'"),
            "{end_updated}"
        );
        assert!(
            !end_updated.contains("'classic'"),
            "old format value should be replaced: {end_updated}"
        );
    }

    #[test]
    fn mpas_format_override_keeps_following_groups_readable() {
        for end in [
            "/",
            " /",
            "\n/",
            "\n&end",
            "\n$END",
            " &eNd",
            ", $end",
            "/ ! comment",
        ] {
            for header in ["&mkgrd ", "&mkgrd\n"] {
                let raw = format!(
                    "{header}NL%base_dir='a/!b/', NL%mesh_type='atmosmesh', NL%mode_grid='hex', NL%output_format='MPAS'{end}\r\n\
                     &cvsm\n NL%uniform_only=.true., NL%maximum_cells=571\n/\n\
                     &mkrefine\n RL%niter_refine=17\n/\n"
                );
                let updated = rewrite_mkgrd_mpas_netcdf_format(
                    &raw,
                    earthmesh_project::MpasNetcdfFormat::Cdf5,
                )
                .unwrap();
                let grid = earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&updated).unwrap();
                assert_eq!(grid.mpas_netcdf_format, "cdf5", "{updated}");
                assert_eq!(grid.base_dir, "a/!b/", "{updated}");
                let cvsm = earthmesh_cli::read_cvsm_options(&updated).unwrap();
                assert!(cvsm.uniform_only, "{updated}");
                assert_eq!(cvsm.maximum_cells, 571, "{updated}");
                let refine = earthmesh_core::namelist_assignments(&updated, "mkrefine").unwrap();
                assert_eq!(refine.len(), 1, "{updated}");
                assert_eq!(refine[0].value, "17", "{updated}");
            }
        }
    }

    #[test]
    fn cvsm_project_and_namelist_triangle_budgets_match_maximum_cells() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_cli_cvsm_budget_parity_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        let mut project = ProjectConfig::scaffold(
            "cvsm_budget",
            MeshIntentPreset::AtmosphereMpas,
            DomainConfig::Global,
            ResolutionSpec::Nxp(40),
        );
        project.refinement.enabled = true;
        project.refinement.backend = earthmesh_project::RefinementBackend::Cvsm;
        project.refinement.max_passes = 1;
        project.refinement.specified_circle =
            Some(earthmesh_project::SpecifiedCircleRefinements::One(
                earthmesh_project::SpecifiedCircleRefinement {
                    lon: 0.0,
                    lat: 0.0,
                    radius_km: 100.0,
                },
            ));
        project.refinement.cvsm.maximum_cells = 10_000_000;
        project.quality.on_violation = ViolationPolicy::Warn;

        let nml_path = root.join("cvsm.nml");
        fs::write(
            &nml_path,
            "&mkgrd\n  NL%EXPNME='cvsm_budget'\n  NL%base_dir='./'\n  NL%NXP=40\n  NL%mesh_type='atmosmesh'\n  NL%mode_grid='hex'\n  NL%mode_file='none'\n  NL%mode_file_description='none'\n  NL%landtype_file='none'\n  NL%mask_domain_global=.true.\n  NL%mask_patch_on=.false.\n  NL%output_format='MPAS'\n  NL%refine=.true.\n  NL%refine_backend='cvsm'\n/\n&mkrefine\n  RL%refine_spc=.true.\n  RL%max_iter_spc=1\n/\n&cvsm\n  NL%maximum_cells=10000000\n/\n",
        )
        .unwrap();

        assert_eq!(project_triangle_budget(&project).unwrap(), 10_000_000);
        assert_eq!(
            namelist_triangle_budget(nml_path.to_str().unwrap()),
            10_000_000
        );

        // On pow4 overflow, maximum_cells is already measured in triangles (no * 2).
        assert_eq!(
            refine_triangle_budget(20 * 40 * 40, 32, Some(250_000)).unwrap(),
            250_000
        );

        let _ = fs::remove_dir_all(root);
    }
}
