use std::fs;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

use earthmesh_project::{
    criterion_catalog, km_to_nxp, nxp_to_km, CertifiedMode, CloseBoundaryMode, CloseMaskFormat,
    ColmMeshDeliveryConfig, CoupledMeshConfig, DomainConfig, ExpertOverrides,
    HfieldRefinementRecipe, HydroCoastConfig, MeshCellKind, MeshDomainKind, MeshIntentPreset,
    MeshTargetConfig, ModelFormat, MpasNetcdfFormat, ProjectConfig, ProjectDataLayer,
    ProjectDeliveryConfig, ProjectLayerRole, ProjectMetadata, QualityConfig, RefinementBackend,
    RefinementRecipe, RegionShape, ResolutionSpec, SpecifiedBboxRefinement,
    SpecifiedCircleRefinement, SpecifiedCircleRefinements, SpecifiedCloseRefinement,
    ThresholdCriterionConfig, ThresholdField, ViolationPolicy, DEFAULT_LANDCOVER_CLASS_THRESHOLD,
    DEFAULT_MIN_ANGLE_DEG, DEFAULT_SEA_RATIO_THRESHOLD, LANDCOVER_CRITERION_ID,
    PROJECT_SCHEMA_VERSION, SEA_RATIO_CRITERION_ID,
};

use super::actions::{load_project_from_path, pick_project_path};
use super::prompt::{prompt_steps, ChoiceOption, PromptError, TerminalIo, WizardStep};
use super::WizardAction;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum StartMode {
    Scratch,
    Preset,
    ExistingFile,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DomainMode {
    Global,
    Regional,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RegionalShapeKind {
    Bbox,
    Circle,
    Shapefile,
    Close,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ResolutionMode {
    ApproxKm,
    Nxp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RefinementStrategy {
    None,
    Cvsm,
    Cmrc,
    Stretch,
    MethodC,
    RedGreen,
    IconNest,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CvsmQuadrant {
    UniformSphere,
    ConformalStretch,
    ZeroDefect,
    AdaptiveScvt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FocusShapeKind {
    None,
    Circle,
    Bbox,
    Close,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CircleEditMode {
    Keep,
    Add,
    Replace,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AxisMode {
    Both,
    MeanOnly,
    StdOnly,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ThresholdMenuChoice {
    AddContinuous,
    ConfigureLandtype,
    ConfigureHydro,
    ClearAll,
    Done,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PostSaveChoice {
    Exit,
    DryRun,
    RunNow,
}

#[derive(Clone, Debug)]
struct ThresholdLayerDraft {
    field: ThresholdField,
    path: String,
    mean_enabled: bool,
    mean_value: Option<f64>,
    std_enabled: bool,
    std_value: Option<f64>,
}

#[derive(Clone, Debug)]
struct ProjectDraft {
    start_mode: StartMode,
    name: String,
    description: String,
    authors: Vec<String>,
    output_path: String,
    intent: Option<MeshIntentPreset>,
    model_format: ModelFormat,
    domain_mode: DomainMode,
    regional_shape_kind: RegionalShapeKind,
    bbox_w: f64,
    bbox_e: f64,
    bbox_s: f64,
    bbox_n: f64,
    circle_lon: f64,
    circle_lat: f64,
    circle_radius_km: f64,
    region_path: String,
    close_format: CloseMaskFormat,
    close_boundary: CloseBoundaryMode,
    sea_ratio_enabled: bool,
    sea_ratio: f64,
    domain_kind: MeshDomainKind,
    cell_kind: MeshCellKind,
    landtype_path: String,
    resolution_mode: ResolutionMode,
    approx_km: f64,
    nxp: usize,
    refinement_strategy: RefinementStrategy,
    cvsm_quadrant: CvsmQuadrant,
    focus_kind: FocusShapeKind,
    focus_circles: Vec<SpecifiedCircleRefinement>,
    focus_bbox: Option<SpecifiedBboxRefinement>,
    focus_close: Option<SpecifiedCloseRefinement>,
    threshold_enabled: bool,
    threshold_layers: Vec<ThresholdLayerDraft>,
    landcover_enabled: bool,
    landcover_value: f64,
    sea_ratio_crit_enabled: bool,
    sea_ratio_crit_value: f64,
    hydro_coast: Option<HydroCoastConfig>,
    max_passes: usize,
    mpas_netcdf_format: Option<MpasNetcdfFormat>,
    colm_pixels_per_degree: Option<usize>,
    cvsm_allow_heptagons_auto: bool,
    cvsm_cloned_quadrant: Option<CvsmQuadrant>,
    preserved_expert: ExpertOverrides,
    preserved_quality: Option<QualityConfig>,
    preserved_coupling: Option<CoupledMeshConfig>,
    preserved_refinement: Option<RefinementRecipe>,
    preserved_threshold_layers: Vec<ProjectDataLayer>,
    validation_error: Option<String>,
}

impl Default for ProjectDraft {
    fn default() -> Self {
        Self {
            start_mode: StartMode::Scratch,
            name: "earthmesh_project".to_string(),
            description: String::new(),
            authors: Vec::new(),
            output_path: "earthmesh_project.yaml".to_string(),
            intent: None,
            model_format: ModelFormat::Mpas,
            domain_mode: DomainMode::Global,
            regional_shape_kind: RegionalShapeKind::Bbox,
            bbox_w: 100.0,
            bbox_e: 125.0,
            bbox_s: 15.0,
            bbox_n: 35.0,
            circle_lon: 113.5,
            circle_lat: 22.5,
            circle_radius_km: 800.0,
            region_path: String::new(),
            close_format: CloseMaskFormat::Nml,
            close_boundary: CloseBoundaryMode::default(),
            sea_ratio_enabled: false,
            sea_ratio: 0.05,
            domain_kind: MeshDomainKind::Atmosphere,
            cell_kind: MeshCellKind::Hex,
            landtype_path: "input/landtype_usgs_update.nc".to_string(),
            resolution_mode: ResolutionMode::ApproxKm,
            approx_km: 240.0,
            nxp: km_to_nxp(240.0).max(1) as usize,
            refinement_strategy: RefinementStrategy::Cvsm,
            cvsm_quadrant: CvsmQuadrant::UniformSphere,
            focus_kind: FocusShapeKind::Circle,
            focus_circles: Vec::new(),
            focus_bbox: None,
            focus_close: None,
            threshold_enabled: false,
            threshold_layers: Vec::new(),
            landcover_enabled: false,
            landcover_value: DEFAULT_LANDCOVER_CLASS_THRESHOLD,
            sea_ratio_crit_enabled: false,
            sea_ratio_crit_value: DEFAULT_SEA_RATIO_THRESHOLD,
            hydro_coast: None,
            max_passes: 2,
            mpas_netcdf_format: Some(MpasNetcdfFormat::Cdf5),
            colm_pixels_per_degree: Some(24),
            cvsm_allow_heptagons_auto: false,
            cvsm_cloned_quadrant: None,
            preserved_expert: ExpertOverrides::default(),
            preserved_quality: None,
            preserved_coupling: None,
            preserved_refinement: None,
            preserved_threshold_layers: Vec::new(),
            validation_error: None,
        }
    }
}

impl ProjectDraft {
    fn from_project(project: &ProjectConfig, cloned_from_file: bool) -> Self {
        let mut draft = Self {
            start_mode: if cloned_from_file {
                StartMode::ExistingFile
            } else {
                StartMode::Preset
            },
            ..Self::default()
        };
        if cloned_from_file {
            let copy_name = format!("{}_copy", project.metadata.name);
            draft.output_path = format!("{copy_name}.yaml");
            draft.name = copy_name;
        } else {
            draft.name = project.metadata.name.clone();
            draft.output_path = format!("{}.yaml", project.metadata.name);
        }
        draft.description = project.metadata.description.clone();
        draft.authors = project.metadata.authors.clone();
        draft.intent = Some(project.target.intent);
        draft.model_format = project.target.model_format;
        draft.domain_kind = project.target.kind;
        draft.cell_kind = project.target.cell;

        match &project.domain {
            DomainConfig::Global => {
                draft.domain_mode = DomainMode::Global;
            }
            DomainConfig::Regional { shape, sea_ratio } => {
                draft.domain_mode = DomainMode::Regional;
                if let Some(ratio) = sea_ratio {
                    draft.sea_ratio_enabled = true;
                    draft.sea_ratio = *ratio;
                }
                match shape {
                    RegionShape::Bbox { w, e, s, n } => {
                        draft.regional_shape_kind = RegionalShapeKind::Bbox;
                        draft.bbox_w = *w;
                        draft.bbox_e = *e;
                        draft.bbox_s = *s;
                        draft.bbox_n = *n;
                    }
                    RegionShape::Circle {
                        lon,
                        lat,
                        radius_km,
                    } => {
                        draft.regional_shape_kind = RegionalShapeKind::Circle;
                        draft.circle_lon = *lon;
                        draft.circle_lat = *lat;
                        draft.circle_radius_km = *radius_km;
                    }
                    RegionShape::Shapefile { path } => {
                        draft.regional_shape_kind = RegionalShapeKind::Shapefile;
                        draft.region_path = path.clone();
                    }
                    RegionShape::Close {
                        path,
                        format,
                        boundary,
                    } => {
                        draft.regional_shape_kind = RegionalShapeKind::Close;
                        draft.region_path = path.clone();
                        draft.close_format = *format;
                        draft.close_boundary = boundary.clone();
                    }
                }
            }
        }

        match project.target.resolution {
            ResolutionSpec::ApproxKm(km) => {
                draft.resolution_mode = ResolutionMode::ApproxKm;
                draft.approx_km = km;
                draft.nxp = km_to_nxp(km).max(1) as usize;
            }
            ResolutionSpec::ApproxDegree(deg) => {
                let km = deg * earthmesh_project::KM_PER_DEGREE_EQUATOR;
                draft.resolution_mode = ResolutionMode::ApproxKm;
                draft.approx_km = km;
                draft.nxp = km_to_nxp(km).max(1) as usize;
            }
            ResolutionSpec::Nxp(nxp) => {
                draft.resolution_mode = ResolutionMode::Nxp;
                draft.nxp = nxp.max(1) as usize;
                draft.approx_km = nxp_to_km(nxp);
            }
        }

        draft.refinement_strategy = if !project.refinement.enabled {
            RefinementStrategy::None
        } else {
            match project.refinement.backend {
                RefinementBackend::Cvsm => RefinementStrategy::Cvsm,
                RefinementBackend::Certified => RefinementStrategy::Cmrc,
                RefinementBackend::Stretch => RefinementStrategy::Stretch,
                RefinementBackend::MethodC => RefinementStrategy::MethodC,
                RefinementBackend::RedGreen => RefinementStrategy::RedGreen,
                RefinementBackend::IconNest => RefinementStrategy::IconNest,
            }
        };

        let cvsm = &project.refinement.cvsm;
        draft.cvsm_allow_heptagons_auto = cvsm.allow_heptagons.is_none();
        let allow_heptagons =
            !draft.forbids_5_7_on_current_domain() && cvsm.allow_heptagons.unwrap_or(true);
        draft.cvsm_quadrant = if cvsm.uniform_only {
            CvsmQuadrant::UniformSphere
        } else if allow_heptagons {
            CvsmQuadrant::AdaptiveScvt
        } else if cvsm.allow_far_side_coarsening {
            CvsmQuadrant::ConformalStretch
        } else {
            CvsmQuadrant::ZeroDefect
        };
        draft.cvsm_cloned_quadrant = Some(draft.cvsm_quadrant);

        if let Some(circles) = &project.refinement.specified_circle {
            draft.focus_kind = FocusShapeKind::Circle;
            draft.focus_circles = circles.as_slice().to_vec();
        } else if let Some(bbox) = &project.refinement.specified_bbox {
            draft.focus_kind = FocusShapeKind::Bbox;
            draft.focus_bbox = Some(bbox.clone());
        } else if let Some(close) = &project.refinement.specified_close {
            draft.focus_kind = FocusShapeKind::Close;
            draft.focus_close = Some(close.clone());
        } else {
            draft.focus_kind = FocusShapeKind::None;
        }

        draft.threshold_enabled = project.refinement.threshold_enabled;
        draft.landtype_path = project
            .data_layers
            .iter()
            .find(|l| {
                l.role == ProjectLayerRole::LandType && l.enabled && !l.path.trim().is_empty()
            })
            .map(|l| l.path.clone())
            .unwrap_or_else(|| "input/landtype_usgs_update.nc".to_string());

        for layer in &project.data_layers {
            if matches!(layer.role, ProjectLayerRole::Threshold(_)) {
                draft.preserved_threshold_layers.push(layer.clone());
            }
            if !layer.enabled || layer.path.trim().is_empty() {
                continue;
            }
            if let ProjectLayerRole::Threshold(field) = layer.role {
                let stem = field.stem();
                let mean_id = format!("{stem}_mean");
                let std_id = format!("{stem}_std");
                let mean_crit = project
                    .refinement
                    .threshold_criteria
                    .iter()
                    .find(|c| c.id == mean_id);
                let std_crit = project
                    .refinement
                    .threshold_criteria
                    .iter()
                    .find(|c| c.id == std_id);
                let mean_enabled = mean_crit.is_none_or(|c| c.enabled);
                let std_enabled = std_crit.is_none_or(|c| c.enabled);
                // An explicit blank uses the catalog default. Only an absent axis inherits.
                let mean_value = mean_crit.map_or(layer.threshold_value, |c| c.value);
                let std_value = std_crit.map_or(layer.threshold_value, |c| c.value);
                draft.threshold_layers.push(ThresholdLayerDraft {
                    field,
                    path: layer.path.clone(),
                    mean_enabled,
                    mean_value,
                    std_enabled,
                    std_value,
                });
            }
        }

        if let Some(lc) = project
            .refinement
            .threshold_criteria
            .iter()
            .find(|c| c.id == LANDCOVER_CRITERION_ID)
        {
            draft.landcover_enabled = lc.enabled;
            if let Some(val) = lc.value {
                draft.landcover_value = val;
            }
        }
        if let Some(sr) = project
            .refinement
            .threshold_criteria
            .iter()
            .find(|c| c.id == SEA_RATIO_CRITERION_ID)
        {
            draft.sea_ratio_crit_enabled = sr.enabled;
            if let Some(val) = sr.value {
                draft.sea_ratio_crit_value = val;
            }
        }
        draft.hydro_coast = project.hydro_coast.clone();

        draft.max_passes = usize::from(project.refinement.max_passes.max(1));
        draft.mpas_netcdf_format = if cloned_from_file {
            project.delivery.mpas_netcdf_format
        } else {
            project
                .delivery
                .mpas_netcdf_format
                .or(Some(MpasNetcdfFormat::Cdf5))
        };
        if cloned_from_file || project.delivery.colm_mesh.is_some() {
            draft.colm_pixels_per_degree = project
                .delivery
                .colm_mesh
                .as_ref()
                .map(|c| c.pixels_per_degree);
        }
        draft.preserved_expert = project.expert.clone();
        draft.preserved_quality = Some(project.quality.clone());
        draft.preserved_coupling = project.coupling.clone();
        draft.preserved_refinement = Some(project.refinement.clone());
        draft
    }

    fn from_template(path: &Path) -> Result<Self, PromptError> {
        let mut project = load_project_from_path(path)
            .map_err(|err| PromptError::Io(format!("load template {}: {err}", path.display())))?;
        // Draft paths share the working directory used by prompts and file checks.
        let cwd = Path::new(".");
        rebase_project_relative_paths(&mut project, path.parent().unwrap_or(cwd), cwd);
        Ok(Self::from_project(&project, true))
    }

    fn needs_landtype(&self) -> bool {
        matches!(
            self.domain_kind,
            MeshDomainKind::Land | MeshDomainKind::Ocean | MeshDomainKind::Coupled
        )
    }

    fn needs_landtype_layer(&self) -> bool {
        self.needs_landtype()
            || (self.threshold_enabled && (self.landcover_enabled || self.sea_ratio_crit_enabled))
    }

    fn has_any_threshold_source(&self) -> bool {
        !self.threshold_layers.is_empty()
            || self.landcover_enabled
            || self.sea_ratio_crit_enabled
            || (self.domain_mode == DomainMode::Regional && self.hydro_coast.is_some())
    }

    fn has_statistical_threshold_criteria(&self) -> bool {
        self.threshold_enabled
            && (!self.threshold_layers.is_empty()
                || self.landcover_enabled
                || self.sea_ratio_crit_enabled)
    }

    fn effective_cell_kind(&self) -> MeshCellKind {
        self.model_format
            .spec()
            .required_cell
            .unwrap_or(self.cell_kind)
    }

    fn is_closed_global_icon(&self) -> bool {
        self.model_format == ModelFormat::Icon
            && self.domain_mode == DomainMode::Global
            && matches!(
                self.domain_kind,
                MeshDomainKind::Atmosphere | MeshDomainKind::Earth
            )
    }

    fn forbids_5_7_on_current_domain(&self) -> bool {
        self.model_format.spec().forbids_5_7_pairs
            && self.domain_mode == DomainMode::Global
            && matches!(
                self.domain_kind,
                MeshDomainKind::Atmosphere | MeshDomainKind::Earth
            )
    }

    fn default_domain_kind_for(fmt: ModelFormat) -> MeshDomainKind {
        match fmt {
            ModelFormat::CoLM => MeshDomainKind::Land,
            ModelFormat::MpasOcean | ModelFormat::Fvcom => MeshDomainKind::Ocean,
            ModelFormat::Icon | ModelFormat::Mpas | ModelFormat::MpasSimple => {
                MeshDomainKind::Atmosphere
            }
        }
    }

    fn default_intent_for(&self) -> MeshIntentPreset {
        self.intent.unwrap_or(match self.model_format {
            ModelFormat::CoLM => MeshIntentPreset::HydrologyLand,
            ModelFormat::Mpas | ModelFormat::MpasSimple => MeshIntentPreset::AtmosphereMpas,
            ModelFormat::MpasOcean | ModelFormat::Fvcom => MeshIntentPreset::CoastalOcean,
            ModelFormat::Icon => MeshIntentPreset::Custom,
        })
    }

    fn default_cvsm_quadrant_for(&self) -> CvsmQuadrant {
        if self.forbids_5_7_on_current_domain() {
            CvsmQuadrant::ConformalStretch
        } else {
            CvsmQuadrant::UniformSphere
        }
    }

    fn focus_summary(&self) -> String {
        match self.focus_kind {
            FocusShapeKind::None => "none (threshold/hydro data only)".to_string(),
            FocusShapeKind::Circle => {
                if self.focus_circles.is_empty() {
                    "0 circle(s)".to_string()
                } else {
                    format!("{} circle(s)", self.focus_circles.len())
                }
            }
            FocusShapeKind::Bbox => match &self.focus_bbox {
                Some(b) => format!("bbox [{}, {}, {}, {}]", b.w, b.e, b.s, b.n),
                None => "bbox (unset)".to_string(),
            },
            FocusShapeKind::Close => match &self.focus_close {
                Some(c) => format!("close ({})", c.path),
                None => "close (unset)".to_string(),
            },
        }
    }

    fn threshold_summary(&self) -> String {
        if !self.threshold_enabled || !self.has_any_threshold_source() {
            return "disabled".to_string();
        }
        let mut parts = Vec::new();
        for layer in &self.threshold_layers {
            let axes = match (layer.mean_enabled, layer.std_enabled) {
                (true, true) => "mean+std",
                (true, false) => "mean",
                (false, true) => "std",
                (false, false) => "off",
            };
            parts.push(format!("{}({axes})", layer.field.stem()));
        }
        if self.landcover_enabled {
            parts.push(format!("landcover={}", self.landcover_value));
        }
        if self.sea_ratio_crit_enabled {
            parts.push(format!("sea_ratio={}", self.sea_ratio_crit_value));
        }
        if self.domain_mode == DomainMode::Regional {
            if let Some(h) = &self.hydro_coast {
                parts.push(format!(
                    "MERIT-Hydro(w={}, coast={}km)",
                    h.effective_river_width_threshold_m(),
                    h.coast_buffer_km
                ));
            }
        }
        parts.join(", ")
    }

    fn build_project(&self) -> ProjectConfig {
        let domain = match self.domain_mode {
            DomainMode::Global => DomainConfig::Global,
            DomainMode::Regional => {
                let shape = match self.regional_shape_kind {
                    RegionalShapeKind::Bbox => RegionShape::Bbox {
                        w: self.bbox_w,
                        e: self.bbox_e,
                        s: self.bbox_s,
                        n: self.bbox_n,
                    },
                    RegionalShapeKind::Circle => RegionShape::Circle {
                        lon: self.circle_lon,
                        lat: self.circle_lat,
                        radius_km: self.circle_radius_km,
                    },
                    RegionalShapeKind::Shapefile => RegionShape::Shapefile {
                        path: self.region_path.clone(),
                    },
                    RegionalShapeKind::Close => RegionShape::Close {
                        path: self.region_path.clone(),
                        format: self.close_format,
                        boundary: self.close_boundary.clone(),
                    },
                };
                DomainConfig::Regional {
                    shape,
                    sea_ratio: self.sea_ratio_enabled.then_some(self.sea_ratio),
                }
            }
        };

        let resolution = match self.resolution_mode {
            ResolutionMode::ApproxKm => ResolutionSpec::ApproxKm(self.approx_km),
            ResolutionMode::Nxp => ResolutionSpec::Nxp(self.nxp as i32),
        };

        let mut data_layers = Vec::new();
        if self.needs_landtype_layer() && !self.landtype_path.trim().is_empty() {
            data_layers.push(ProjectDataLayer {
                id: "landtype".to_string(),
                role: ProjectLayerRole::LandType,
                path: self.landtype_path.trim().to_string(),
                enabled: true,
                threshold_value: None,
            });
        }

        let hydro_coast = if self.domain_mode == DomainMode::Regional
            && ((is_refining_non_uniform(self) && self.threshold_enabled)
                || self.start_mode == StartMode::ExistingFile)
        {
            self.hydro_coast.clone()
        } else {
            None
        };
        if let Some(hydro) = &hydro_coast {
            data_layers.push(ProjectDataLayer {
                id: "merit_hydro".to_string(),
                role: ProjectLayerRole::MeritHydro,
                path: hydro.merit_root.clone(),
                enabled: true,
                threshold_value: None,
            });
            if let Some(cama_root) = &hydro.cama_root {
                if !cama_root.trim().is_empty() {
                    data_layers.push(ProjectDataLayer {
                        id: "cama".to_string(),
                        role: ProjectLayerRole::Cama,
                        path: cama_root.clone(),
                        enabled: true,
                        threshold_value: None,
                    });
                }
            }
        }

        // With refinement still off the wizard never asked about these layers.
        if self.refinement_strategy == RefinementStrategy::None
            && self.dormant_refinement().is_some()
        {
            data_layers.extend_from_slice(&self.preserved_threshold_layers);
        } else if is_refining_non_uniform(self) && self.threshold_enabled {
            for layer in &self.threshold_layers {
                data_layers.push(ProjectDataLayer {
                    id: layer.field.stem().to_string(),
                    role: ProjectLayerRole::Threshold(layer.field),
                    path: layer.path.trim().to_string(),
                    enabled: true,
                    threshold_value: self
                        .preserved_threshold_layers
                        .iter()
                        .find(|old| {
                            old.enabled && old.role == ProjectLayerRole::Threshold(layer.field)
                        })
                        .and_then(|old| old.threshold_value),
                });
            }
        }

        let delivery = ProjectDeliveryConfig {
            colm_mesh: self
                .colm_pixels_per_degree
                .filter(|_| self.model_format == ModelFormat::CoLM)
                .map(|pixels_per_degree| ColmMeshDeliveryConfig { pixels_per_degree }),
            mpas_netcdf_format: self
                .model_format
                .spec()
                .supports_mpas_netcdf_format
                .then_some(self.mpas_netcdf_format)
                .flatten(),
        };

        let refinement = self.build_refinement();
        let description = if self.description.trim().is_empty() {
            format!(
                "Generated by earthmesh_cli init wizard for {}",
                self.model_format.spec().canonical_name
            )
        } else {
            self.description.clone()
        };
        let quality = if let Some(mut q) = self.preserved_quality.clone() {
            if self.refinement_strategy != RefinementStrategy::MethodC
                || self.domain_mode != DomainMode::Global
            {
                q.lepp_post_quality = None;
            }
            q
        } else {
            QualityConfig {
                min_angle_deg: DEFAULT_MIN_ANGLE_DEG,
                on_violation: if matches!(
                    self.refinement_strategy,
                    RefinementStrategy::Cvsm | RefinementStrategy::Cmrc
                ) {
                    ViolationPolicy::Warn
                } else {
                    ViolationPolicy::AutoRefine
                },
                ..QualityConfig::default()
            }
        };
        let coupling = if self.domain_kind == MeshDomainKind::Coupled {
            self.preserved_coupling.clone()
        } else {
            None
        };

        ProjectConfig {
            schema_version: PROJECT_SCHEMA_VERSION.to_string(),
            metadata: ProjectMetadata {
                name: self.name.trim().to_string(),
                authors: self.authors.clone(),
                description,
            },
            domain,
            target: MeshTargetConfig {
                kind: self.domain_kind,
                cell: self.effective_cell_kind(),
                intent: self.default_intent_for(),
                resolution,
                model_format: self.model_format,
            },
            delivery,
            data_layers,
            refinement,
            quality,
            expert: self.preserved_expert.clone(),
            hydro_coast,
            coupling,
        }
    }

    fn build_focus_sources(
        &self,
    ) -> (
        Option<SpecifiedCircleRefinements>,
        Option<SpecifiedBboxRefinement>,
        Option<SpecifiedCloseRefinement>,
    ) {
        match self.focus_kind {
            FocusShapeKind::None => (None, None, None),
            FocusShapeKind::Circle => {
                let circles = match self.focus_circles.as_slice() {
                    [] => None,
                    [one] => Some(SpecifiedCircleRefinements::One(one.clone())),
                    many => Some(SpecifiedCircleRefinements::Many(many.to_vec())),
                };
                (circles, None, None)
            }
            FocusShapeKind::Bbox => (None, self.focus_bbox.clone(), None),
            FocusShapeKind::Close => (None, None, self.focus_close.clone()),
        }
    }

    fn build_threshold_criteria(&self) -> Vec<ThresholdCriterionConfig> {
        if !self.threshold_enabled {
            return Vec::new();
        }
        let mut out = Vec::new();
        for layer in &self.threshold_layers {
            let stem = layer.field.stem();
            out.push(ThresholdCriterionConfig {
                id: format!("{stem}_mean"),
                enabled: layer.mean_enabled,
                value: layer.mean_value,
            });
            out.push(ThresholdCriterionConfig {
                id: format!("{stem}_std"),
                enabled: layer.std_enabled,
                value: layer.std_value,
            });
        }
        if self.landcover_enabled {
            out.push(ThresholdCriterionConfig {
                id: LANDCOVER_CRITERION_ID.to_string(),
                enabled: true,
                value: Some(self.landcover_value),
            });
        }
        if self.sea_ratio_crit_enabled {
            out.push(ThresholdCriterionConfig {
                id: SEA_RATIO_CRITERION_ID.to_string(),
                enabled: true,
                value: Some(self.sea_ratio_crit_value),
            });
        }
        out
    }

    fn dormant_refinement(&self) -> Option<&RefinementRecipe> {
        self.preserved_refinement
            .as_ref()
            .filter(|r| self.start_mode == StartMode::ExistingFile && !r.enabled)
    }

    fn build_refinement(&self) -> RefinementRecipe {
        let (specified_circle, specified_bbox, specified_close) = self.build_focus_sources();
        let threshold_criteria = self.build_threshold_criteria();
        let threshold_enabled = self.threshold_enabled && self.has_any_threshold_source();
        let backend = match self.refinement_strategy {
            RefinementStrategy::None => {
                return self.dormant_refinement().cloned().unwrap_or_default()
            }
            RefinementStrategy::Cvsm => RefinementBackend::Cvsm,
            RefinementStrategy::Cmrc => RefinementBackend::Certified,
            RefinementStrategy::Stretch => RefinementBackend::Stretch,
            RefinementStrategy::MethodC => RefinementBackend::MethodC,
            RefinementStrategy::RedGreen => RefinementBackend::RedGreen,
            RefinementStrategy::IconNest => RefinementBackend::IconNest,
        };
        // The wizard does not prompt for expert route settings. Keep even an
        // implicit adaptive route on a clone, but never copy it across backends.
        let source = self
            .preserved_refinement
            .as_ref()
            .filter(|r| r.backend == backend);
        let mut recipe = RefinementRecipe {
            enabled: true,
            backend,
            max_passes: self.max_passes.max(1) as u8,
            threshold_enabled,
            threshold_criteria,
            specified_circle,
            specified_bbox,
            specified_close,
            threshold_region: self
                .preserved_refinement
                .as_ref()
                .and_then(|r| r.threshold_region.clone()),
            ..source.cloned().unwrap_or_default()
        };
        match backend {
            RefinementBackend::Cvsm => {
                let keep_auto_heptagons = self.cvsm_allow_heptagons_auto
                    && self.cvsm_cloned_quadrant == Some(self.cvsm_quadrant);
                let (uniform_only, allow_heptagons, allow_far_side_coarsening, passes) =
                    match self.cvsm_quadrant {
                        CvsmQuadrant::UniformSphere => (true, None, false, 0),
                        CvsmQuadrant::ConformalStretch => (
                            false,
                            if keep_auto_heptagons {
                                None
                            } else {
                                Some(false)
                            },
                            true,
                            self.max_passes.max(1) as u8,
                        ),
                        CvsmQuadrant::ZeroDefect => (
                            false,
                            if keep_auto_heptagons {
                                None
                            } else {
                                Some(false)
                            },
                            false,
                            self.max_passes.max(1) as u8,
                        ),
                        CvsmQuadrant::AdaptiveScvt => (
                            false,
                            if keep_auto_heptagons {
                                None
                            } else {
                                Some(true)
                            },
                            false,
                            self.max_passes.max(1) as u8,
                        ),
                    };
                if uniform_only {
                    recipe.specified_circle = None;
                    recipe.specified_bbox = None;
                    recipe.specified_close = None;
                    recipe.threshold_enabled = false;
                    recipe.threshold_criteria.clear();
                }
                recipe.max_passes = passes;
                recipe.cvsm.uniform_only = uniform_only;
                recipe.cvsm.allow_heptagons = allow_heptagons;
                recipe.cvsm.allow_far_side_coarsening = allow_far_side_coarsening;
                recipe.cvsm.maximum_level = recipe.cvsm.maximum_level.max(passes).min(20);
            }
            RefinementBackend::Certified => {
                let certified_cfg = &mut recipe.certified;
                if self.is_closed_global_icon()
                    && matches!(
                        certified_cfg.mode,
                        CertifiedMode::ReverseCoarsening | CertifiedMode::DensityScvt
                    )
                {
                    certified_cfg.mode = CertifiedMode::StretchedMother;
                } else if self.domain_mode == DomainMode::Regional
                    && !matches!(
                        certified_cfg.mode,
                        CertifiedMode::SafeMotherOnly | CertifiedMode::ReverseCoarsening
                    )
                {
                    certified_cfg.mode = CertifiedMode::ReverseCoarsening;
                }
            }
            RefinementBackend::Stretch
            | RefinementBackend::MethodC
            | RefinementBackend::RedGreen
            | RefinementBackend::IconNest => {
                if source.is_none() && self.has_statistical_threshold_criteria() {
                    recipe.hfield = Some(HfieldRefinementRecipe::default());
                }
            }
        }
        recipe
    }
}

fn is_refining_non_uniform(d: &ProjectDraft) -> bool {
    d.refinement_strategy != RefinementStrategy::None
        && !(d.refinement_strategy == RefinementStrategy::Cvsm
            && d.cvsm_quadrant == CvsmQuadrant::UniformSphere)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    use std::path::Component;
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp);
                }
            }
            other => out.push(other),
        }
    }
    out
}

fn relative_path_between(from_dir: &Path, to_path: &Path) -> PathBuf {
    use std::path::Component;
    let from_comps: Vec<Component<'_>> = from_dir.components().collect();
    let to_comps: Vec<Component<'_>> = to_path.components().collect();
    let mut common = 0usize;
    while common < from_comps.len()
        && common < to_comps.len()
        && from_comps[common] == to_comps[common]
    {
        common += 1;
    }
    let mut rel = PathBuf::new();
    for _ in common..from_comps.len() {
        rel.push("..");
    }
    for comp in &to_comps[common..] {
        rel.push(comp.as_os_str());
    }
    if rel.as_os_str().is_empty() {
        PathBuf::from(".")
    } else {
        rel
    }
}

fn rebase_relative_path(raw: &str, from_dir: &Path, to_dir: &Path) -> String {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return raw.to_string();
    }
    let path = Path::new(trimmed);
    if path.is_absolute() {
        return raw.to_string();
    }
    let cwd = std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."));
    let abs_from = if from_dir.is_absolute() {
        normalize_lexical(from_dir)
    } else {
        normalize_lexical(&cwd.join(from_dir))
    };
    let abs_to = if to_dir.is_absolute() {
        normalize_lexical(to_dir)
    } else {
        normalize_lexical(&cwd.join(to_dir))
    };
    let target = normalize_lexical(&abs_from.join(path));
    relative_path_between(&abs_to, &target)
        .to_string_lossy()
        .into_owned()
}

fn rebase_project_relative_paths(project: &mut ProjectConfig, from_dir: &Path, to_dir: &Path) {
    if from_dir == to_dir {
        return;
    }
    for layer in &mut project.data_layers {
        layer.path = rebase_relative_path(&layer.path, from_dir, to_dir);
    }
    if let DomainConfig::Regional {
        shape: RegionShape::Shapefile { path } | RegionShape::Close { path, .. },
        ..
    } = &mut project.domain
    {
        *path = rebase_relative_path(path, from_dir, to_dir);
    }
    if let Some(close) = &mut project.refinement.specified_close {
        close.path = rebase_relative_path(&close.path, from_dir, to_dir);
    }
    if let Some(RegionShape::Shapefile { path } | RegionShape::Close { path, .. }) =
        &mut project.refinement.threshold_region
    {
        *path = rebase_relative_path(path, from_dir, to_dir);
    }
    if let Some(merge) = &mut project.refinement.certified.merge {
        for crit in &mut merge.criteria {
            crit.path = rebase_relative_path(&crit.path, from_dir, to_dir);
        }
    }
    if let Some(hydro) = &mut project.hydro_coast {
        hydro.merit_root = rebase_relative_path(&hydro.merit_root, from_dir, to_dir);
        if let Some(cama) = &mut hydro.cama_root {
            *cama = rebase_relative_path(cama, from_dir, to_dir);
        }
    }
    if let Some(cama) = project.coupling.as_mut().and_then(|c| c.cama_root.as_mut()) {
        *cama = rebase_relative_path(cama, from_dir, to_dir);
    }
}

pub(super) fn run_init_wizard<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    initial_template: Option<PathBuf>,
) -> Result<Option<WizardAction>, PromptError> {
    io.banner(
        "EarthMesh Init Wizard",
        "Create a validated v3 Project YAML step by step (Enter keeps default, b/back goes back).",
    )?;

    let mut draft = ProjectDraft::default();
    let skip_start_step = initial_template.is_some();
    if let Some(template_path) = initial_template {
        draft = ProjectDraft::from_template(&template_path)?;
        io.ok(&format!(
            "Loaded template {} (cloning as '{}' → {})",
            template_path.display(),
            draft.name,
            draft.output_path
        ))?;
    }

    let mut steps: Vec<WizardStep<ProjectDraft, R, W>> = Vec::new();
    if !skip_start_step {
        steps.push(WizardStep {
            when: |_| true,
            run: step_start_mode,
        });
    }
    steps.extend([
        WizardStep {
            when: |_| true,
            run: step_metadata,
        },
        WizardStep {
            when: |_| true,
            run: step_model_format,
        },
        WizardStep {
            when: |_| true,
            run: step_domain_mode,
        },
        WizardStep {
            when: |d| d.domain_mode == DomainMode::Regional,
            run: step_regional_shape,
        },
        WizardStep {
            when: |_| true,
            run: step_target_kind_and_cell,
        },
        WizardStep {
            when: |d| d.needs_landtype(),
            run: step_landtype_path,
        },
        WizardStep {
            when: |_| true,
            run: step_resolution,
        },
        WizardStep {
            when: |_| true,
            run: step_refinement_strategy,
        },
        WizardStep {
            when: |d| d.refinement_strategy == RefinementStrategy::Cvsm,
            run: step_cvsm_quadrant,
        },
        WizardStep {
            when: is_refining_non_uniform,
            run: step_focus_regions,
        },
        WizardStep {
            when: is_refining_non_uniform,
            run: step_threshold_and_hydro,
        },
        WizardStep {
            when: is_refining_non_uniform,
            run: step_max_passes,
        },
        WizardStep {
            when: |d| {
                d.model_format.spec().supports_mpas_netcdf_format
                    || d.model_format == ModelFormat::CoLM
            },
            run: step_delivery_options,
        },
        WizardStep {
            when: |_| true,
            run: step_review_and_validate,
        },
    ]);

    match prompt_steps(io, &mut draft, &steps) {
        Ok(()) => {}
        Err(PromptError::Back | PromptError::Cancelled) => {
            io.info("Init cancelled; no project file was written.")?;
            return Ok(None);
        }
        Err(err) => return Err(err),
    }

    let mut project = draft.build_project();
    let out_path = PathBuf::from(draft.output_path.trim());
    if draft.start_mode == StartMode::ExistingFile {
        let out_dir = out_path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        rebase_project_relative_paths(&mut project, Path::new("."), out_dir);
    }
    let yaml = project
        .to_yaml()
        .map_err(|err| PromptError::Io(format!("serialize project YAML: {err}")))?;

    if out_path.exists() {
        let overwrite = io.prompt_confirm(
            &format!("{} already exists. Overwrite?", out_path.display()),
            false,
            false,
        )?;
        if !overwrite {
            io.info("Save skipped; existing file left unchanged.")?;
            return Ok(None);
        }
    }

    if let Some(parent) = out_path.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent)
            .map_err(|err| PromptError::Io(format!("create {}: {err}", parent.display())))?;
    }
    fs::write(&out_path, yaml)
        .map_err(|err| PromptError::Io(format!("write {}: {err}", out_path.display())))?;

    io.ok(&format!("Saved project YAML to {}", out_path.display()))?;
    io.hint(&format!(
        "Direct command: earthmesh_cli --project {}",
        out_path.display()
    ))?;

    let post_options = [
        ChoiceOption::new(
            PostSaveChoice::Exit,
            "Exit (save only)",
            "Keep YAML without running",
        ),
        ChoiceOption::with_command(
            PostSaveChoice::DryRun,
            "Dry-run (print namelist)",
            "Preview lowered namelist without writing mesh files",
            "earthmesh_cli check",
        ),
        ChoiceOption::with_command(
            PostSaveChoice::RunNow,
            "Run mesh generation now",
            "Execute this project immediately",
            "earthmesh_cli --project <file>",
        ),
    ];
    let choice = io.prompt_choice("Next step", &post_options, 0, false)?;
    match choice {
        PostSaveChoice::Exit => Ok(None),
        PostSaveChoice::DryRun => {
            let lowered = project.try_lower().map_err(PromptError::Io)?;
            io.section("Lowered Namelist Preview (dry-run)")?;
            for line in lowered.to_namelist().lines() {
                io.writeln(&format!("  {line}"))?;
            }
            Ok(None)
        }
        PostSaveChoice::RunNow => Ok(Some(WizardAction::RunProject {
            path: out_path,
            quiet: false,
            mpas_format: draft
                .model_format
                .spec()
                .supports_mpas_netcdf_format
                .then_some(draft.mpas_netcdf_format)
                .flatten(),
            max_tris: None,
        })),
    }
}

fn step_start_mode<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 0 — Starting Point")?;
    io.navigation_hint(allow_back, false)?;
    let options = [
        ChoiceOption::new(StartMode::Scratch, "Start from scratch", "Blank v3 project"),
        ChoiceOption::new(
            StartMode::Preset,
            "Clone built-in intent preset",
            "Scaffold from MeshIntentPreset catalog",
        ),
        ChoiceOption::new(
            StartMode::ExistingFile,
            "Clone existing project YAML/JSON",
            "Keep circles, thresholds, and expert overrides",
        ),
    ];
    let default_idx = match draft.start_mode {
        StartMode::Scratch => 0,
        StartMode::Preset => 1,
        StartMode::ExistingFile => 2,
    };
    let mode = io.prompt_choice("Starting point", &options, default_idx, allow_back)?;
    match mode {
        StartMode::Scratch => {
            draft.start_mode = StartMode::Scratch;
        }
        StartMode::Preset => {
            let presets = MeshIntentPreset::all();
            let preset_opts: Vec<ChoiceOption<'_, MeshIntentPreset>> = presets
                .iter()
                .map(|p| ChoiceOption::new(*p, p.label(), p.id()))
                .collect();
            let chosen = io.prompt_choice("Choose intent preset", &preset_opts, 0, true)?;
            let scaffold = ProjectConfig::scaffold(
                "earthmesh_project",
                chosen,
                DomainConfig::Global,
                ResolutionSpec::ApproxKm(240.0),
            );
            *draft = ProjectDraft::from_project(&scaffold, false);
            io.ok(&format!("Scaffolded preset '{}'.", chosen.label()))?;
        }
        StartMode::ExistingFile => {
            let Some(path) = pick_project_path(io, None, true)? else {
                return Err(PromptError::Back);
            };
            *draft = ProjectDraft::from_template(&path)?;
            io.ok(&format!(
                "Cloned {} as '{}' → {}",
                path.display(),
                draft.name,
                draft.output_path
            ))?;
        }
    }
    Ok(())
}

fn step_metadata<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 1 — Project Name & Output Path")?;
    io.navigation_hint(allow_back, true)?;
    let (name, out) = loop {
        let name = io.prompt_line("Project name", Some(&draft.name), allow_back, false, |v| {
            if v.trim().is_empty() || matches!(v.trim(), "." | "..") {
                return Err(
                    "Project name must be a non-empty identifier (not '.' or '..').".into(),
                );
            }
            if v.chars()
                .any(|c| matches!(c, '/' | '\\' | '\'' | '\n' | '\r' | '\0'))
            {
                return Err("Project name must not contain path separators or quotes.".into());
            }
            Ok(())
        })?;
        let default_out = if draft.output_path == "earthmesh_project.yaml"
            || draft.output_path == format!("{}.yaml", draft.name)
        {
            format!("{name}.yaml")
        } else {
            draft.output_path.clone()
        };
        match io.prompt_line("Output YAML path", Some(&default_out), true, false, |v| {
            let lower = v.to_ascii_lowercase();
            if !lower.ends_with(".yaml") && !lower.ends_with(".yml") {
                return Err("Output path should end with .yaml or .yml.".into());
            }
            Ok(())
        }) {
            Ok(out) => break (name, out),
            Err(PromptError::Back) => {
                draft.name = name;
                continue;
            }
            Err(err) => return Err(err),
        }
    };
    draft.name = name;
    draft.output_path = out;
    Ok(())
}

fn step_model_format<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 2 — Target Model Format")?;
    io.navigation_hint(allow_back, false)?;
    let details: Vec<String> = ModelFormat::ALL
        .iter()
        .map(|fmt| {
            let spec = fmt.spec();
            let cell = match spec.required_cell {
                Some(MeshCellKind::Tri) => "Tri",
                Some(MeshCellKind::Hex) => "Hex",
                None => "Tri|Hex",
            };
            let ext = spec.file_extension.unwrap_or("nc4/nc");
            format!(
                "cell={cell}, opt={:?}, orient={:?}, ext={ext}",
                spec.uniform_objective, spec.icosahedron_orientation
            )
        })
        .collect();
    let options: Vec<ChoiceOption<'_, ModelFormat>> = ModelFormat::ALL
        .iter()
        .zip(details.iter())
        .map(|(fmt, detail)| ChoiceOption::new(*fmt, fmt.spec().canonical_name, detail))
        .collect();
    let default_idx = ModelFormat::ALL
        .iter()
        .position(|f| *f == draft.model_format)
        .unwrap_or(0);
    let chosen = io.prompt_choice("Target model format", &options, default_idx, allow_back)?;
    if chosen != draft.model_format {
        draft.model_format = chosen;
        draft.domain_kind = ProjectDraft::default_domain_kind_for(chosen);
        if let Some(req) = chosen.spec().required_cell {
            draft.cell_kind = req;
        }
        if draft.refinement_strategy == RefinementStrategy::Cvsm {
            draft.cvsm_quadrant = draft.default_cvsm_quadrant_for();
        }
        if draft.refinement_strategy == RefinementStrategy::IconNest && chosen != ModelFormat::Icon
        {
            draft.refinement_strategy = RefinementStrategy::Cvsm;
        }
    }
    Ok(())
}

fn step_domain_mode<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 3 — Domain Scope")?;
    io.navigation_hint(allow_back, false)?;
    let options = [
        ChoiceOption::new(DomainMode::Global, "Global", "Full closed sphere"),
        ChoiceOption::new(
            DomainMode::Regional,
            "Regional",
            "Limited-area cutout (bbox, circle, shapefile, or close mask)",
        ),
    ];
    let default_idx = if draft.domain_mode == DomainMode::Global {
        0
    } else {
        1
    };
    draft.domain_mode = io.prompt_choice("Domain scope", &options, default_idx, allow_back)?;
    Ok(())
}

fn step_regional_shape<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 3b — Regional Domain Shape")?;
    io.navigation_hint(allow_back, false)?;
    let options = [
        ChoiceOption::new(
            RegionalShapeKind::Bbox,
            "Bbox",
            "West/East/South/North degrees",
        ),
        ChoiceOption::new(
            RegionalShapeKind::Circle,
            "Circle",
            "Center lon/lat + radius_km",
        ),
        ChoiceOption::new(
            RegionalShapeKind::Shapefile,
            "Shapefile",
            "Polygon .shp path",
        ),
        ChoiceOption::new(
            RegionalShapeKind::Close,
            "Close",
            ".nml / .nc / .shp / .txt boundary",
        ),
    ];
    let default_idx = match draft.regional_shape_kind {
        RegionalShapeKind::Bbox => 0,
        RegionalShapeKind::Circle => 1,
        RegionalShapeKind::Shapefile => 2,
        RegionalShapeKind::Close => 3,
    };
    let kind = io.prompt_choice("Regional shape", &options, default_idx, allow_back)?;
    match kind {
        RegionalShapeKind::Bbox => {
            let w = io.prompt_f64("West lon [-180..180]", Some(draft.bbox_w), true, check_lon)?;
            let e = io.prompt_f64("East lon [-180..180]", Some(draft.bbox_e), true, |v| {
                check_lon(v)?;
                if v == w {
                    return Err("East lon must differ from west lon.".into());
                }
                Ok(())
            })?;
            let s = io.prompt_f64("South lat [-90..90]", Some(draft.bbox_s), true, check_lat)?;
            let n = io.prompt_f64("North lat [-90..90]", Some(draft.bbox_n), true, |v| {
                check_lat(v)?;
                if v <= s {
                    return Err("North lat must be > south lat.".into());
                }
                Ok(())
            })?;
            draft.regional_shape_kind = kind;
            draft.bbox_w = w;
            draft.bbox_e = e;
            draft.bbox_s = s;
            draft.bbox_n = n;
        }
        RegionalShapeKind::Circle => {
            let lon = io.prompt_f64(
                "Center lon [-180..180]",
                Some(draft.circle_lon),
                true,
                check_lon,
            )?;
            let lat = io.prompt_f64(
                "Center lat [-90..90]",
                Some(draft.circle_lat),
                true,
                check_lat,
            )?;
            let radius = io.prompt_f64(
                "Radius (km)",
                Some(draft.circle_radius_km),
                true,
                check_positive,
            )?;
            draft.regional_shape_kind = kind;
            draft.circle_lon = lon;
            draft.circle_lat = lat;
            draft.circle_radius_km = radius;
        }
        RegionalShapeKind::Shapefile => {
            let path = io.prompt_line(
                "Shapefile path (.shp)",
                (!draft.region_path.is_empty()).then_some(draft.region_path.as_str()),
                true,
                false,
                |v| {
                    if !v.to_ascii_lowercase().ends_with(".shp") {
                        return Err("Shapefile path must end with .shp.".into());
                    }
                    Ok(())
                },
            )?;
            draft.regional_shape_kind = kind;
            draft.region_path = path;
        }
        RegionalShapeKind::Close => {
            let fmt_options = [
                ChoiceOption::new(CloseMaskFormat::Nml, "Nml", ".nml"),
                ChoiceOption::new(CloseMaskFormat::Netcdf, "Netcdf", ".nc / .nc4"),
                ChoiceOption::new(CloseMaskFormat::PolygonShp, "PolygonShp", ".shp"),
                ChoiceOption::new(CloseMaskFormat::LonLatText, "LonLatText", ".txt / .csv"),
            ];
            let fmt_idx = match draft.close_format {
                CloseMaskFormat::Nml => 0,
                CloseMaskFormat::Netcdf => 1,
                CloseMaskFormat::PolygonShp => 2,
                CloseMaskFormat::LonLatText => 3,
            };
            let close_fmt = io.prompt_choice("Close mask format", &fmt_options, fmt_idx, true)?;
            let path = io.prompt_line(
                "Close mask path",
                (!draft.region_path.is_empty()).then_some(draft.region_path.as_str()),
                true,
                false,
                |v| {
                    let lower = v.to_ascii_lowercase();
                    let ok = match close_fmt {
                        CloseMaskFormat::Nml => lower.ends_with(".nml"),
                        CloseMaskFormat::Netcdf => {
                            lower.ends_with(".nc") || lower.ends_with(".nc4")
                        }
                        CloseMaskFormat::PolygonShp => lower.ends_with(".shp"),
                        CloseMaskFormat::LonLatText => {
                            lower.ends_with(".txt") || lower.ends_with(".csv")
                        }
                    };
                    if !ok {
                        return Err(
                            "Path extension does not match the selected close format.".into()
                        );
                    }
                    Ok(())
                },
            )?;
            draft.regional_shape_kind = kind;
            draft.close_format = close_fmt;
            draft.region_path = path;
        }
    }
    let sea_ratio_enabled = io.prompt_confirm(
        "Override regional sea_ratio?",
        draft.sea_ratio_enabled,
        true,
    )?;
    let sea_ratio = if sea_ratio_enabled {
        io.prompt_f64("sea_ratio [0..1]", Some(draft.sea_ratio), true, |v| {
            if !(0.0..=1.0).contains(&v) {
                return Err("sea_ratio must be between 0 and 1.".into());
            }
            Ok(())
        })?
    } else {
        draft.sea_ratio
    };
    draft.sea_ratio_enabled = sea_ratio_enabled;
    draft.sea_ratio = sea_ratio;
    Ok(())
}

fn step_target_kind_and_cell<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 4 — Physical Domain Kind & Cell Shape")?;
    io.navigation_hint(allow_back, false)?;
    let kind_options = [
        ChoiceOption::new(
            MeshDomainKind::Atmosphere,
            "Atmosphere",
            "Unmasked atmosphere sphere/region",
        ),
        ChoiceOption::new(
            MeshDomainKind::Earth,
            "Earth",
            "Unmasked full Earth surface",
        ),
        ChoiceOption::new(
            MeshDomainKind::Land,
            "Land",
            "Carved land surface (needs LandType raster)",
        ),
        ChoiceOption::new(
            MeshDomainKind::Ocean,
            "Ocean",
            "Carved ocean surface (needs LandType raster)",
        ),
        ChoiceOption::new(
            MeshDomainKind::Coupled,
            "Coupled",
            "Land-ocean coupled target",
        ),
    ];
    let default_idx = kind_options
        .iter()
        .position(|opt| opt.value == draft.domain_kind)
        .unwrap_or(0);
    let kind = io.prompt_choice(
        "Physical domain kind",
        &kind_options,
        default_idx,
        allow_back,
    )?;
    let cell = if let Some(required) = draft.model_format.spec().required_cell {
        let name = match required {
            MeshCellKind::Tri => "Tri",
            MeshCellKind::Hex => "Hex",
        };
        io.info(&format!(
            "Cell shape locked to {name} by {} ModelSpec.",
            draft.model_format.spec().canonical_name
        ))?;
        required
    } else {
        let cell_options = [
            ChoiceOption::new(MeshCellKind::Hex, "Hex", "Hexagonal/Voronoi dual cells"),
            ChoiceOption::new(MeshCellKind::Tri, "Tri", "Triangular primal cells"),
        ];
        let idx = if draft.cell_kind == MeshCellKind::Hex {
            0
        } else {
            1
        };
        io.prompt_choice("Cell shape", &cell_options, idx, true)?
    };
    draft.domain_kind = kind;
    draft.cell_kind = cell;
    Ok(())
}

fn step_landtype_path<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 5 — Land/Ocean Mask Raster")?;
    io.navigation_hint(allow_back, true)?;
    let default_path = if draft.landtype_path.trim().is_empty() {
        "input/landtype_usgs_update.nc"
    } else {
        draft.landtype_path.as_str()
    };
    let path = io.prompt_line(
        "LandType NetCDF path",
        Some(default_path),
        allow_back,
        false,
        |v| {
            if v.trim().is_empty() {
                return Err("LandType path cannot be empty for Land/Ocean/Coupled targets.".into());
            }
            Ok(())
        },
    )?;
    if !Path::new(&path).exists() {
        io.warn(&format!(
            "File '{path}' does not exist yet (allowed when authoring YAML before staging data)."
        ))?;
    }
    draft.landtype_path = path;
    Ok(())
}

fn step_resolution<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 6 — Base Resolution")?;
    io.navigation_hint(allow_back, false)?;
    io.hint(&format!(
        "Current conversion: NXP={} ≈ {:.1} km (spring spacing 2πR / (5·NXP))",
        draft.nxp,
        nxp_to_km(draft.nxp as i32)
    ))?;
    let options = [
        ChoiceOption::new(
            ResolutionMode::ApproxKm,
            "ApproxKm",
            "Specify target spacing in km",
        ),
        ChoiceOption::new(
            ResolutionMode::Nxp,
            "Nxp",
            "Specify icosahedral subdivision NXP",
        ),
    ];
    let default_idx = if draft.resolution_mode == ResolutionMode::ApproxKm {
        0
    } else {
        1
    };
    let mode = io.prompt_choice("Resolution mode", &options, default_idx, allow_back)?;
    match mode {
        ResolutionMode::ApproxKm => {
            let km = io.prompt_f64(
                "Target spacing (km)",
                Some(draft.approx_km),
                true,
                check_positive,
            )?;
            let nxp = km_to_nxp(km).max(1) as usize;
            io.info(&format!(
                "Mapped {km:.1} km → NXP={nxp} (≈ {:.1} km)",
                nxp_to_km(nxp as i32)
            ))?;
            draft.resolution_mode = mode;
            draft.approx_km = km;
            draft.nxp = nxp;
        }
        ResolutionMode::Nxp => {
            let nxp = io.prompt_usize("NXP subdivision", Some(draft.nxp), 4, 2048, true)?;
            let km = nxp_to_km(nxp as i32);
            io.info(&format!("Mapped NXP={nxp} → ≈ {km:.1} km"))?;
            draft.resolution_mode = mode;
            draft.nxp = nxp;
            draft.approx_km = km;
        }
    }
    Ok(())
}

fn step_refinement_strategy<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 7 — Refinement Strategy")?;
    io.navigation_hint(allow_back, false)?;
    let mut options: Vec<ChoiceOption<'_, RefinementStrategy>> = vec![
        ChoiceOption::new(
            RefinementStrategy::Cvsm,
            "CVSM",
            "Certified Variational Spherical Meshing (4 quadrants, recommended)",
        ),
        ChoiceOption::new(
            RefinementStrategy::None,
            "None",
            "Uniform baseline grid without refinement",
        ),
        ChoiceOption::new(
            RefinementStrategy::Cmrc,
            "CMRC",
            "Certified Mother-grid Reverse Coarsening",
        ),
        ChoiceOption::new(
            RefinementStrategy::Stretch,
            "Stretch",
            "Classic Schmidt stretch (fixed topology)",
        ),
        ChoiceOption::new(
            RefinementStrategy::MethodC,
            "Method-C",
            "Walko & Avissar nested transition rows",
        ),
        ChoiceOption::new(
            RefinementStrategy::RedGreen,
            "Red-Green",
            "Triangle 1→4 splitting with seam closure",
        ),
    ];
    if draft.is_closed_global_icon() {
        options.push(ChoiceOption::new(
            RefinementStrategy::IconNest,
            "IconNest",
            "ICON two-way nested child grids (global ICON only)",
        ));
    }
    let default_idx = options
        .iter()
        .position(|opt| opt.value == draft.refinement_strategy)
        .unwrap_or(0);
    let chosen = io.prompt_choice("Refinement strategy", &options, default_idx, allow_back)?;
    if chosen != draft.refinement_strategy {
        draft.refinement_strategy = chosen;
        if chosen == RefinementStrategy::Cvsm {
            draft.cvsm_quadrant = draft.default_cvsm_quadrant_for();
        }
    }
    Ok(())
}

fn step_cvsm_quadrant<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 7b — CVSM Quadrant")?;
    io.navigation_hint(allow_back, false)?;
    let forbids_5_7 = draft.forbids_5_7_on_current_domain();
    let mut options = vec![
        ChoiceOption::new(
            CvsmQuadrant::UniformSphere,
            "Uniform optimized sphere",
            "uniform_only=true (ModelSpec objective + PoleAligned)",
        ),
        ChoiceOption::new(
            CvsmQuadrant::ConformalStretch,
            "Conformal Stretch",
            "allow_heptagons=false, allow_far_side_coarsening=true (ICON-safe)",
        ),
        ChoiceOption::new(
            CvsmQuadrant::ZeroDefect,
            "Zero-defect moved mother",
            "allow_heptagons=false, allow_far_side_coarsening=false (far-side protected)",
        ),
    ];
    if !forbids_5_7 {
        options.push(ChoiceOption::new(
            CvsmQuadrant::AdaptiveScvt,
            "Adaptive variable-density SCVT",
            "allow_heptagons=true (5–7 pairs allowed, multigrid L1–L20)",
        ));
    } else {
        io.hint("Closed global ICON forbids 5–7 defect pairs; Adaptive SCVT is hidden.")?;
        if draft.cvsm_quadrant == CvsmQuadrant::AdaptiveScvt {
            draft.cvsm_quadrant = CvsmQuadrant::ZeroDefect;
        }
    }
    let default_idx = options
        .iter()
        .position(|opt| opt.value == draft.cvsm_quadrant)
        .unwrap_or(0);
    draft.cvsm_quadrant = io.prompt_choice("CVSM quadrant", &options, default_idx, allow_back)?;
    Ok(())
}

fn step_focus_regions<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 7c — Focus Regions (Multi-Circle / Bbox / None)")?;
    io.navigation_hint(allow_back, false)?;
    io.info(&format!("Current focus: {}", draft.focus_summary()))?;

    let mut options = vec![
        ChoiceOption::new(
            FocusShapeKind::Circle,
            "Circle(s)",
            "One or more lon/lat + radius_km focus regions",
        ),
        ChoiceOption::new(FocusShapeKind::Bbox, "Bbox", "Single W/E/S/N box focus"),
        ChoiceOption::new(
            FocusShapeKind::None,
            "None",
            "Threshold / hydro data only (no named geometric region)",
        ),
    ];
    if draft.focus_close.is_some() {
        options.push(ChoiceOption::new(
            FocusShapeKind::Close,
            "Keep cloned Close mask",
            "Retain specified_close from template YAML",
        ));
    }
    let default_idx = options
        .iter()
        .position(|opt| opt.value == draft.focus_kind)
        .unwrap_or(0);
    let kind = io.prompt_choice("Refinement focus shape", &options, default_idx, allow_back)?;

    match kind {
        FocusShapeKind::Circle => {
            let mut circles = draft.focus_circles.clone();
            let add_new = if !circles.is_empty() {
                let edit_opts = [
                    ChoiceOption::new(
                        CircleEditMode::Keep,
                        "Keep existing circles",
                        "Preserve the current circle list",
                    ),
                    ChoiceOption::new(
                        CircleEditMode::Add,
                        "Add more circle(s)",
                        "Append to the existing circle list",
                    ),
                    ChoiceOption::new(
                        CircleEditMode::Replace,
                        "Replace circle(s)",
                        "Enter a brand-new list of circles",
                    ),
                ];
                match io.prompt_choice("Edit focus circles", &edit_opts, 0, true)? {
                    CircleEditMode::Keep => false,
                    CircleEditMode::Add => true,
                    CircleEditMode::Replace => {
                        circles.clear();
                        true
                    }
                }
            } else {
                true
            };
            if add_new {
                loop {
                    let default_lon = circles.last().map_or(113.5, |c| c.lon);
                    let default_lat = circles.last().map_or(22.5, |c| c.lat);
                    let default_r = circles.last().map_or(800.0, |c| c.radius_km);
                    let idx = circles.len() + 1;
                    io.hint(&format!("Entering focus circle #{idx}:"))?;
                    let lon = io.prompt_f64(
                        "Focus center lon [-180..180]",
                        Some(default_lon),
                        true,
                        check_lon,
                    )?;
                    let lat = io.prompt_f64(
                        "Focus center lat [-90..90]",
                        Some(default_lat),
                        true,
                        check_lat,
                    )?;
                    let radius_km =
                        io.prompt_f64("Focus radius (km)", Some(default_r), true, check_positive)?;
                    circles.push(SpecifiedCircleRefinement {
                        lon,
                        lat,
                        radius_km,
                    });
                    if !io.prompt_confirm("Add another focus circle?", false, true)? {
                        break;
                    }
                }
            }
            draft.focus_kind = FocusShapeKind::Circle;
            draft.focus_circles = circles;
            draft.focus_bbox = None;
            draft.focus_close = None;
        }
        FocusShapeKind::Bbox => {
            let cur = draft.focus_bbox.clone().unwrap_or(SpecifiedBboxRefinement {
                w: 105.0,
                e: 122.0,
                s: 18.0,
                n: 30.0,
            });
            let w = io.prompt_f64("Focus west lon [-180..180]", Some(cur.w), true, check_lon)?;
            let e = io.prompt_f64("Focus east lon [-180..180]", Some(cur.e), true, |v| {
                check_lon(v)?;
                if v == w {
                    return Err("East lon must differ from west lon.".into());
                }
                Ok(())
            })?;
            let s = io.prompt_f64("Focus south lat [-90..90]", Some(cur.s), true, check_lat)?;
            let n = io.prompt_f64("Focus north lat [-90..90]", Some(cur.n), true, |v| {
                check_lat(v)?;
                if v <= s {
                    return Err("North lat must be > south lat.".into());
                }
                Ok(())
            })?;
            draft.focus_kind = FocusShapeKind::Bbox;
            draft.focus_bbox = Some(SpecifiedBboxRefinement { w, e, s, n });
            draft.focus_circles.clear();
            draft.focus_close = None;
        }
        FocusShapeKind::None => {
            draft.focus_kind = FocusShapeKind::None;
            draft.focus_circles.clear();
            draft.focus_bbox = None;
            draft.focus_close = None;
        }
        FocusShapeKind::Close => {
            draft.focus_kind = FocusShapeKind::Close;
            draft.focus_circles.clear();
            draft.focus_bbox = None;
        }
    }
    Ok(())
}

fn step_threshold_and_hydro<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 7d — Threshold & Hydro Data Layers")?;
    io.navigation_hint(allow_back, false)?;
    let enable = io.prompt_confirm(
        "Configure threshold / hydro refinement data layers?",
        draft.threshold_enabled,
        allow_back,
    )?;
    if !enable {
        draft.threshold_enabled = false;
        return Ok(());
    }
    draft.threshold_enabled = true;

    loop {
        io.writeln("")?;
        io.kv_row("active criteria", &draft.threshold_summary())?;
        let mut options = vec![
            ChoiceOption::new(
                ThresholdMenuChoice::AddContinuous,
                "Add continuous threshold layer",
                "LAI, Slope, DEM, SST, SSH, EKE, etc.",
            ),
            ChoiceOption::new(
                ThresholdMenuChoice::ConfigureLandtype,
                "Configure LandType criteria",
                "landcover class count / sea_ratio",
            ),
            ChoiceOption::new(
                ThresholdMenuChoice::ConfigureHydro,
                "Configure MERIT-Hydro / coast",
                "Regional river width, upstream area & coast buffer",
            ),
        ];
        if draft.has_any_threshold_source() {
            options.push(ChoiceOption::new(
                ThresholdMenuChoice::ClearAll,
                "Clear all threshold / hydro criteria",
                "Remove configured threshold and hydro entries",
            ));
        }
        options.push(ChoiceOption::new(
            ThresholdMenuChoice::Done,
            "Done with threshold layers",
            "Proceed to refinement levels",
        ));

        let choice = io.prompt_choice(
            "Threshold / hydro action",
            &options,
            options.len() - 1,
            allow_back,
        )?;
        match choice {
            ThresholdMenuChoice::AddContinuous => {
                let catalog = criterion_catalog();
                let labels: Vec<String> = catalog
                    .iter()
                    .map(|c| format!("{} ({})", c.gui.label, c.gui.unit))
                    .collect();
                let cat_opts: Vec<ChoiceOption<'_, usize>> = catalog
                    .iter()
                    .zip(labels.iter())
                    .enumerate()
                    .map(|(idx, (spec, label))| {
                        ChoiceOption::new(idx, label.as_str(), spec.physical_process)
                    })
                    .collect();
                let idx = match io.prompt_choice("Select threshold field", &cat_opts, 0, true) {
                    Ok(i) => i,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let spec = &catalog[idx];
                let existing = draft
                    .threshold_layers
                    .iter()
                    .find(|l| l.field == spec.field)
                    .cloned();
                let default_path = existing
                    .as_ref()
                    .map(|e| e.path.clone())
                    .unwrap_or_else(|| format!("input/{}.nc", spec.field.stem()));
                let path = match io.prompt_line(
                    &format!("{} NetCDF path", spec.gui.label),
                    Some(&default_path),
                    true,
                    false,
                    |v| {
                        if v.trim().is_empty() {
                            return Err("Path cannot be empty.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(p) => p,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                if !Path::new(&path).exists() {
                    io.warn(&format!(
                        "File '{path}' does not exist yet (allowed when authoring YAML)."
                    ))?;
                }
                let axis_opts = [
                    ChoiceOption::new(AxisMode::Both, "Both mean & std", "Enable both axes"),
                    ChoiceOption::new(AxisMode::MeanOnly, "Mean only", "Enable _mean only"),
                    ChoiceOption::new(AxisMode::StdOnly, "Std only", "Enable _std only"),
                ];
                let axis = match io.prompt_choice("Criterion axis", &axis_opts, 0, true) {
                    Ok(a) => a,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let (mean_enabled, std_enabled) = match axis {
                    AxisMode::Both => (true, true),
                    AxisMode::MeanOnly => (true, false),
                    AxisMode::StdOnly => (false, true),
                };
                let mean_value = if mean_enabled {
                    match io.prompt_f64(
                        &format!("{}_mean threshold ({})", spec.field.stem(), spec.gui.unit),
                        Some(spec.gui.default),
                        true,
                        check_nonnegative,
                    ) {
                        Ok(v) => Some(v),
                        Err(PromptError::Back) => continue,
                        Err(err) => return Err(err),
                    }
                } else {
                    None
                };
                let std_value = if std_enabled {
                    match io.prompt_f64(
                        &format!("{}_std threshold ({})", spec.field.stem(), spec.gui.unit),
                        Some(spec.gui.default),
                        true,
                        check_nonnegative,
                    ) {
                        Ok(v) => Some(v),
                        Err(PromptError::Back) => continue,
                        Err(err) => return Err(err),
                    }
                } else {
                    None
                };
                draft.threshold_layers.retain(|l| l.field != spec.field);
                draft.threshold_layers.push(ThresholdLayerDraft {
                    field: spec.field,
                    path,
                    mean_enabled,
                    mean_value,
                    std_enabled,
                    std_value,
                });
                io.ok(&format!("Added threshold layer '{}'.", spec.field.stem()))?;
            }
            ThresholdMenuChoice::ConfigureLandtype => {
                if draft.landtype_path.trim().is_empty() {
                    draft.landtype_path = "input/landtype_usgs_update.nc".to_string();
                }
                let path = match io.prompt_line(
                    "LandType NetCDF path",
                    Some(&draft.landtype_path),
                    true,
                    false,
                    |v| {
                        if v.trim().is_empty() {
                            return Err("LandType path cannot be empty.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(p) => p,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                if !Path::new(&path).exists() {
                    io.warn(&format!(
                        "File '{path}' does not exist yet (allowed when authoring YAML)."
                    ))?;
                }
                let lc_on = match io.prompt_confirm(
                    "Enable landcover class-count criterion?",
                    draft.landcover_enabled,
                    true,
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let lc_val = if lc_on {
                    match io.prompt_f64(
                        "landcover class threshold (> 0)",
                        Some(draft.landcover_value),
                        true,
                        check_positive,
                    ) {
                        Ok(v) => v,
                        Err(PromptError::Back) => continue,
                        Err(err) => return Err(err),
                    }
                } else {
                    draft.landcover_value
                };
                let sr_on = match io.prompt_confirm(
                    "Enable sea_ratio minority-share criterion?",
                    draft.sea_ratio_crit_enabled,
                    true,
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let sr_val = if sr_on {
                    match io.prompt_f64(
                        "sea_ratio threshold [0..0.5)",
                        Some(draft.sea_ratio_crit_value),
                        true,
                        |v| {
                            if !(0.0..0.5).contains(&v) {
                                return Err("sea_ratio threshold must be >= 0 and < 0.5.".into());
                            }
                            Ok(())
                        },
                    ) {
                        Ok(v) => v,
                        Err(PromptError::Back) => continue,
                        Err(err) => return Err(err),
                    }
                } else {
                    draft.sea_ratio_crit_value
                };
                draft.landtype_path = path;
                draft.landcover_enabled = lc_on;
                draft.landcover_value = lc_val;
                draft.sea_ratio_crit_enabled = sr_on;
                draft.sea_ratio_crit_value = sr_val;
                io.ok("Updated LandType threshold criteria.")?;
            }
            ThresholdMenuChoice::ConfigureHydro => {
                if draft.domain_mode != DomainMode::Regional {
                    io.warn("MERIT-Hydro hydro_coast requires a Regional domain (Step 3).")?;
                    continue;
                }
                let prev = draft.hydro_coast.clone();
                let merit_default = prev
                    .as_ref()
                    .map(|h| h.merit_root.as_str())
                    .unwrap_or("input/MERIT_Hydro");
                let merit_root = match io.prompt_line(
                    "MERIT-Hydro root directory",
                    Some(merit_default),
                    true,
                    false,
                    |v| {
                        if v.trim().is_empty() {
                            return Err("merit_root cannot be empty.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let cama_default = prev
                    .as_ref()
                    .and_then(|h| h.cama_root.as_deref())
                    .unwrap_or("");
                let cama_raw = match io.prompt_line(
                    "Optional CaMa root directory (blank for none)",
                    (!cama_default.is_empty()).then_some(cama_default),
                    true,
                    true,
                    |_| Ok(()),
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let river_width = match io.prompt_f64(
                    "river_width_threshold_m (>= 50)",
                    Some(
                        prev.as_ref()
                            .map_or(300.0, |h| h.effective_river_width_threshold_m()),
                    ),
                    true,
                    |v| {
                        if v < 50.0 {
                            return Err("river_width_threshold_m must be >= 50.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let river_upa = match io.prompt_f64(
                    "river_upstream_area_threshold_km2 (>= 5000)",
                    Some(prev.as_ref().map_or(50_000.0, |h| {
                        h.effective_river_upstream_area_threshold_km2()
                    })),
                    true,
                    |v| {
                        if v < 5_000.0 {
                            return Err("river_upstream_area_threshold_km2 must be >= 5000.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                let coast_buffer = match io.prompt_f64(
                    "coast_buffer_km [0..=1000]",
                    Some(prev.as_ref().map_or(50.0, |h| h.coast_buffer_km)),
                    true,
                    |v| {
                        if !(0.0..=1_000.0).contains(&v) {
                            return Err("coast_buffer_km must be between 0 and 1000.".into());
                        }
                        Ok(())
                    },
                ) {
                    Ok(v) => v,
                    Err(PromptError::Back) => continue,
                    Err(err) => return Err(err),
                };
                draft.hydro_coast = Some(HydroCoastConfig {
                    merit_root,
                    cama_root: (!cama_raw.trim().is_empty()).then_some(cama_raw),
                    merit_stride: 1,
                    r3_width_m: 300.0,
                    r2_width_m: 50.0,
                    r3_upa_km2: 50_000.0,
                    r2_upa_km2: 5_000.0,
                    river_refinement_enabled: true,
                    river_width_refinement_enabled: true,
                    river_upstream_area_refinement_enabled: true,
                    river_width_threshold_m: Some(river_width),
                    river_upstream_area_threshold_km2: Some(river_upa),
                    coast_refinement_enabled: true,
                    coast_buffer_km: coast_buffer,
                    coast_land_refinement_enabled: true,
                    coast_ocean_refinement_enabled: true,
                });
                io.ok("Configured MERIT-Hydro / coast refinement.")?;
            }
            ThresholdMenuChoice::ClearAll => {
                draft.threshold_layers.clear();
                draft.landcover_enabled = false;
                draft.sea_ratio_crit_enabled = false;
                draft.hydro_coast = None;
                io.ok("Cleared all threshold and hydro criteria.")?;
            }
            ThresholdMenuChoice::Done => break,
        }
    }
    Ok(())
}

fn step_max_passes<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 7e — Refinement Levels")?;
    io.navigation_hint(allow_back, false)?;
    let max_level = if draft.refinement_strategy == RefinementStrategy::Cvsm {
        20
    } else {
        5
    };
    let default_passes = draft.max_passes.clamp(1, max_level);
    draft.max_passes =
        io.prompt_usize("max_passes", Some(default_passes), 1, max_level, allow_back)?;
    Ok(())
}

fn step_delivery_options<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    io.section("Step 8 — Model Delivery Options")?;
    io.navigation_hint(allow_back, false)?;
    if draft.model_format.spec().supports_mpas_netcdf_format {
        let options = [
            ChoiceOption::new(
                Some(MpasNetcdfFormat::Cdf5),
                "cdf5",
                "NC_64BIT_DATA (.nc) — directly readable by MPAS v8 SMIOL/PnetCDF",
            ),
            ChoiceOption::new(
                Some(MpasNetcdfFormat::Netcdf4),
                "netcdf4",
                "HDF5-backed NetCDF-4 (.nc4) — legacy default",
            ),
            ChoiceOption::new(
                None,
                "default (netcdf4)",
                "Omit explicit container override (legacy NetCDF-4 default)",
            ),
        ];
        let default_idx = match draft.mpas_netcdf_format {
            Some(MpasNetcdfFormat::Cdf5) => 0,
            Some(MpasNetcdfFormat::Netcdf4) => 1,
            None => 2,
        };
        draft.mpas_netcdf_format =
            io.prompt_choice("MPAS NetCDF format", &options, default_idx, allow_back)?;
    } else if draft.model_format == ModelFormat::CoLM {
        let current = draft.colm_pixels_per_degree.unwrap_or(0);
        let pixels = io.prompt_usize(
            "CoLM delivery pixels_per_degree (0 disables mesh export)",
            Some(current),
            0,
            240.max(current),
            allow_back,
        )?;
        draft.colm_pixels_per_degree = (pixels > 0).then_some(pixels);
    }
    Ok(())
}

fn step_review_and_validate<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    draft: &mut ProjectDraft,
    allow_back: bool,
) -> Result<(), PromptError> {
    let project = draft.build_project();
    let spec = project.target.model_format.spec();
    io.section("Step 9 — Preflight Review")?;
    io.kv_row("name", &project.metadata.name)?;
    io.kv_row("output", &draft.output_path)?;
    io.kv_row("model_format", spec.canonical_name)?;
    io.kv_row(
        "uniform_objective",
        &format!("{:?}", spec.uniform_objective),
    )?;
    io.kv_row(
        "orientation",
        &format!("{:?}", spec.icosahedron_orientation),
    )?;
    io.kv_row("domain", &format!("{:?}", draft.domain_mode))?;
    io.kv_row(
        "target",
        &format!("{:?} / {:?}", project.target.kind, project.target.cell),
    )?;
    io.kv_row("resolution", &format!("{:?}", project.target.resolution))?;
    io.kv_row("backend", &format!("{:?}", project.refinement.backend))?;
    if project.refinement.backend == RefinementBackend::Certified {
        io.kv_row(
            "cmrc_mode",
            &format!("{:?}", project.refinement.certified.mode),
        )?;
    }
    if is_refining_non_uniform(draft) {
        io.kv_row("focus_regions", &draft.focus_summary())?;
        io.kv_row("threshold_layers", &draft.threshold_summary())?;
        io.kv_row("max_passes", &project.refinement.max_passes.to_string())?;
    }
    if project.expert != ExpertOverrides::default() {
        io.kv_row("expert", "custom overrides preserved")?;
    }
    if let Some(fmt) = project.delivery.mpas_netcdf_format {
        io.kv_row("mpas_netcdf_format", fmt.engine_str())?;
    }
    if let Some(colm) = &project.delivery.colm_mesh {
        io.kv_row("pixels_per_degree", &colm.pixels_per_degree.to_string())?;
    }

    let check = project
        .validate()
        .and_then(|()| project.try_lower().map(|_| ()));
    match check {
        Ok(()) => {
            draft.validation_error = None;
            io.ok("ProjectConfig::validate() and lower() passed.")?;
            let save = io.prompt_confirm("Save this project YAML now?", true, allow_back)?;
            if save {
                Ok(())
            } else {
                Err(PromptError::Back)
            }
        }
        Err(err) => {
            draft.validation_error = Some(err.clone());
            io.error(&format!("Validation failed: {err}"))?;
            io.hint("Press b/back to adjust your answers without losing previous values.")?;
            let options = [ChoiceOption::new(
                (),
                "Go back and fix",
                "Return to previous step",
            )];
            io.prompt_choice("Cannot save invalid project", &options, 0, allow_back)?;
            Err(PromptError::Back)
        }
    }
}

fn check_lon(v: f64) -> Result<(), String> {
    if !(-180.0..=180.0).contains(&v) {
        return Err("Longitude must be in -180..=180.".into());
    }
    Ok(())
}

fn check_lat(v: f64) -> Result<(), String> {
    if !(-90.0..=90.0).contains(&v) {
        return Err("Latitude must be in -90..=90.".into());
    }
    Ok(())
}

fn check_positive(v: f64) -> Result<(), String> {
    if v <= 0.0 {
        return Err("Value must be > 0.".into());
    }
    Ok(())
}

fn check_nonnegative(v: f64) -> Result<(), String> {
    if v < 0.0 {
        return Err("Value must be >= 0.".into());
    }
    Ok(())
}
