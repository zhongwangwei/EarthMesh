use crate::{
    criterion_catalog, threshold_criterion_by_id, CoupledMeshConfig, DomainConfig, ExpertOverrides,
    HfieldRefinementRecipe, HydroCoastConfig, MeshCellKind, MeshDomainKind, MeshTargetConfig,
    MethodCAlgorithm, MethodCRefinementRecipe, ProjectConfig, ProjectDataLayer, ProjectLayerRole,
    ProjectTargetTriple, QualityConfig, QualityPolicy, RefinementBackend, RefinementRecipe,
    RegionShape, ResolutionSpec, SpecifiedBboxRefinement, SpecifiedCircleRefinement,
    SpecifiedCloseRefinement, ThresholdCriterionConfig, ThresholdField, ThresholdStatistic,
    LANDCOVER_CRITERION_ID, METHOD_C_MAX_AUTO_REFINE_LEVEL, PROJECT_SCHEMA_VERSION,
    SEA_RATIO_CRITERION_ID,
};
use std::collections::HashSet;

/// Keys a project no longer has that older files still carry: read and
/// dropped, so they change nothing. `refinement.certified.materialization`
/// was retired when a regional run came to be built as its region and a
/// global run whole, with nothing to choose (guide 11.116).
const RETIRED_KEYS: &[&[&str]] = &[&["refinement", "certified", "materialization"]];

/// Removes the retired keys from a parsed JSON document; whether any was.
fn drop_retired_json_keys(document: &mut serde_json::Value) -> bool {
    let mut dropped = false;
    for path in RETIRED_KEYS {
        let (last, parents) = path.split_last().expect("retired keys are non-empty");
        let node = parents
            .iter()
            .try_fold(&mut *document, |node, key| node.get_mut(*key));
        if let Some(map) = node.and_then(serde_json::Value::as_object_mut) {
            dropped |= map.remove(*last).is_some();
        }
    }
    dropped
}

/// Removes the retired keys from a parsed YAML document; whether any was.
fn drop_retired_yaml_keys(document: &mut serde_yaml::Value) -> bool {
    let mut dropped = false;
    for path in RETIRED_KEYS {
        let (last, parents) = path.split_last().expect("retired keys are non-empty");
        let node = parents
            .iter()
            .try_fold(&mut *document, |node, key| node.get_mut(*key));
        if let Some(map) = node.and_then(serde_yaml::Value::as_mapping_mut) {
            dropped |= map.remove(*last).is_some();
        }
    }
    dropped
}

fn reject_namelist_control_chars(field: &str, value: &str) -> Result<(), String> {
    if value
        .chars()
        .any(|c| matches!(c, '\n' | '\r' | '\'' | '\0'))
    {
        return Err(format!(
            "{field} must not contain quotes, null bytes, or line breaks"
        ));
    }
    Ok(())
}

impl ProjectConfig {
    pub fn from_json(s: &str) -> Result<Self, String> {
        let mut document: serde_json::Value = serde_json::from_str(s).map_err(|e| e.to_string())?;
        let retired = drop_retired_json_keys(&mut document);
        // Parsed from the text when nothing was dropped, so errors keep their
        // line and column.
        let config: Self = if retired {
            serde_json::from_value(document)
        } else {
            serde_json::from_str(s)
        }
        .map_err(|e| e.to_string())?;
        Self::validated(config)
    }

    pub fn to_json(&self) -> Result<String, String> {
        serde_json::to_string_pretty(self).map_err(|e| e.to_string())
    }

    pub fn from_yaml(s: &str) -> Result<Self, String> {
        let mut document: serde_yaml::Value = serde_yaml::from_str(s).map_err(|e| e.to_string())?;
        let retired = drop_retired_yaml_keys(&mut document);
        let config: Self = if retired {
            serde_yaml::from_value(document)
        } else {
            serde_yaml::from_str(s)
        }
        .map_err(|e| e.to_string())?;
        Self::validated(config)
    }

    pub fn to_yaml(&self) -> Result<String, String> {
        serde_yaml::to_string(self).map_err(|e| e.to_string())
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema_version != PROJECT_SCHEMA_VERSION {
            return Err(format!(
                "unsupported project schema_version {:?}; expected {PROJECT_SCHEMA_VERSION}",
                self.schema_version
            ));
        }
        if self.metadata.name.trim().is_empty() {
            return Err("project metadata.name must not be empty".to_string());
        }
        if matches!(self.metadata.name.trim(), "." | "..") {
            return Err("project metadata.name must not be '.' or '..'".to_string());
        }
        if self.metadata.name.chars().any(|c| matches!(c, '/' | '\\')) {
            return Err("project metadata.name must not contain path separators".to_string());
        }
        reject_namelist_control_chars("project metadata.name", &self.metadata.name)?;
        self.domain.validate()?;
        self.target.validate()?;
        self.validate_delivery()?;
        self.validate_data_layers()?;
        self.validate_landtype_requirements()?;
        self.refinement.validate()?;
        if self.refinement.method_c.algorithm == MethodCAlgorithm::LeppDelaunay
            && self.refinement.backend != crate::RefinementBackend::MethodC
        {
            return Err(
                "refinement.method_c.algorithm=lepp_delaunay requires refinement.backend=method_c"
                    .to_string(),
            );
        }
        self.validate_refinement_sources()?;
        self.validate_certified_merge()?;
        self.validate_backend_serves_refinement_route()?;
        self.validate_certified_delivery_matches_target_cell()?;
        self.validate_cvsm_options()?;
        self.validate_icon_refinement_on_closed_sphere()?;
        self.validate_icon_nest_target()?;
        self.validate_statistical_refinement_route()?;
        self.quality.validate()?;
        if self.quality.quality_policy == QualityPolicy::DomainExport
            && !matches!(
                self.refinement.backend,
                crate::RefinementBackend::Certified | crate::RefinementBackend::Cvsm
            )
        {
            return Err(
                "quality quality_policy=domain_export requires refinement.backend=certified or cvsm"
                    .to_string(),
            );
        }
        if self.quality.lepp_post_quality.is_some() {
            if !self.refinement.enabled {
                return Err(
                    "quality lepp_post_quality requires refinement.enabled=true".to_string()
                );
            }
            if self.refinement.backend != crate::RefinementBackend::MethodC {
                return Err(
                    "quality lepp_post_quality requires refinement.backend=method_c".to_string(),
                );
            }
            if !matches!(self.domain, DomainConfig::Global) {
                return Err(
                    "quality lepp_post_quality currently requires a global closed domain"
                        .to_string(),
                );
            }
            if self.refinement.method_c.algorithm == MethodCAlgorithm::LeppDelaunay {
                return Err(
                    "quality lepp_post_quality cannot be combined with the Method-C lepp_delaunay algorithm; the latter already owns refinement"
                        .to_string(),
                );
            }
        }
        self.validate_certified_regional_admission()?;
        let expert_max_level = if self.refinement.backend == crate::RefinementBackend::Cvsm {
            self.refinement.cvsm.maximum_level
        } else {
            METHOD_C_MAX_AUTO_REFINE_LEVEL
        };
        self.expert.validate(expert_max_level)?;
        self.validate_expert_refinement_levels()?;
        if let Some(hydro_coast) = &self.hydro_coast {
            hydro_coast.validate()?;
            self.hydro_execution_plan()?;
        }
        if let Some(coupling) = &self.coupling {
            coupling.validate(self)?;
        }
        Ok(())
    }

    fn validated(config: Self) -> Result<Self, String> {
        config.validate()?;
        Ok(config)
    }

    fn validate_delivery(&self) -> Result<(), String> {
        if let Some(colm_mesh) = &self.delivery.colm_mesh {
            if colm_mesh.pixels_per_degree == 0 {
                return Err("delivery colm_mesh pixels_per_degree must be positive".to_string());
            }
            if self.target.model_format != crate::ModelFormat::CoLM {
                return Err("delivery colm_mesh requires target.model_format=CoLM".to_string());
            }
        }
        if self.delivery.mpas_netcdf_format.is_some()
            && !matches!(
                self.target.model_format,
                crate::ModelFormat::Mpas
                    | crate::ModelFormat::MpasOcean
                    | crate::ModelFormat::MpasSimple
            )
        {
            return Err(
                "delivery mpas_netcdf_format requires target.model_format=Mpas, MpasOcean, or MpasSimple"
                    .to_string(),
            );
        }
        Ok(())
    }

    /// ICON allows at most six edges per vertex (`ne=6`). On a closed sphere
    /// a triangulation always has sum(6 - degree) = 12, so with no vertex
    /// above six only the twelve icosahedral pentagons can differ from six:
    /// the mesh has to be a plain icosahedral grid. Local refinement grades
    /// the mesh through paired degree-5/degree-7 vertices whatever the backend
    /// (LEPP, Method-C, red-green and CMRC all produce them), so the ICON
    /// export would fail after the whole run. A masked or regional mesh gains
    /// boundaries that can absorb those pairs, so it is left to the export,
    /// which checks the actual degrees. CMRC's safe-mother mode delivers the
    /// uniform certified mother grid, which grades nothing.
    fn validate_icon_refinement_on_closed_sphere(&self) -> Result<(), String> {
        // CMRC's safe mother grades nothing, stretch keeps the icosahedral
        // topology by construction, and nests leave the global grid alone.
        let grades = self.refinement.enabled
            && self.refinement.backend != RefinementBackend::Stretch
            && self.refinement.backend != RefinementBackend::IconNest
            && !(self.refinement.backend == RefinementBackend::Cvsm
                && self.refinement.cvsm.allow_heptagons != Some(true))
            && !(self.refinement.backend == RefinementBackend::Certified
                && matches!(
                    self.refinement.certified.mode,
                    crate::CertifiedMode::SafeMotherOnly
                        | crate::CertifiedMode::StretchedMother
                        | crate::CertifiedMode::EquidistributedMother
                ));
        if grades
            && self.target.cell == MeshCellKind::Tri
            && self.target.model_format == crate::ModelFormat::Icon
            && self.expected_euler_characteristic() == Some(2)
        {
            return Err(
                "target.model_format=Icon cannot be refined on a closed global mesh by inserting cells: ICON allows at most 6 edges per vertex, which on a closed sphere leaves room for only the 12 icosahedral pentagons, while every local refinement adds paired degree-5/degree-7 vertices. Use refinement.backend=IconNest, which keeps the global grid and refines in ICON nests (separate grids of bisected parent triangles), or Stretch, which keeps the icosahedral grid and moves its vertices toward the demand (finer there, coarser elsewhere), or Cvsm (with allow_heptagons=false or auto), or Certified with certified.mode=stretched_mother or equidistributed_mother; or set refinement.enabled=false; or choose another model_format (the refined EarthMesh gridfile is written for every format)"
                    .to_string(),
            );
        }
        Ok(())
    }

    /// ICON nests are ICON's own way of refining, cut from a global grid the
    /// ICON writer publishes; any other delivery has no use for them.
    fn validate_icon_nest_target(&self) -> Result<(), String> {
        if !self.refinement.enabled || self.refinement.backend != RefinementBackend::IconNest {
            return Ok(());
        }
        if self.target.cell != MeshCellKind::Tri
            || self.target.model_format != crate::ModelFormat::Icon
            || self.expected_euler_characteristic() != Some(2)
        {
            return Err(
                "refinement.backend=IconNest writes ICON nests over a closed global grid: it needs target.cell Tri, target.model_format Icon and a global atmosphere or earth domain. For any other target use Method-C, RedGreen or Certified"
                    .to_string(),
            );
        }
        Ok(())
    }

    fn validate_certified_delivery_matches_target_cell(&self) -> Result<(), String> {
        if !self.refinement.enabled || self.refinement.backend != RefinementBackend::Certified {
            return Ok(());
        }
        match (self.refinement.certified.delivery, self.target.cell) {
            (crate::CertifiedDeliveryMode::Tri, MeshCellKind::Hex)
            | (crate::CertifiedDeliveryMode::Hex, MeshCellKind::Tri) => {
                Err("CMRC delivery must match target.cell unless delivery=coupled".to_string())
            }
            _ => Ok(()),
        }
    }

    fn validate_certified_regional_admission(&self) -> Result<(), String> {
        if !self.refinement.enabled || self.refinement.backend != RefinementBackend::Certified {
            return Ok(());
        }
        let DomainConfig::Regional { .. } = &self.domain else {
            return Ok(());
        };
        // A regional run is built as its region and published as it (guide
        // 11.116); these two move the vertices of a closed sphere, for a
        // global ICON grid.
        if let mode @ (crate::CertifiedMode::StretchedMother
        | crate::CertifiedMode::EquidistributedMother
        | crate::CertifiedMode::DensityScvt) = self.refinement.certified.mode
        {
            let (name, reason) = match mode {
                crate::CertifiedMode::StretchedMother => (
                    "stretched_mother",
                    "moves the vertices of a closed sphere for a global grid",
                ),
                crate::CertifiedMode::DensityScvt => {
                    ("density_scvt", "builds a closed global sphere")
                }
                _ => (
                    "equidistributed_mother",
                    "moves the vertices of a closed sphere for a global grid",
                ),
            };
            return Err(format!(
                "CMRC mode {name} {reason}; a regional domain is built as its region, with mode reverse_coarsening or safe_mother_only"
            ));
        }
        if self.target.kind == MeshDomainKind::Coupled {
            return Err(
                "CMRC regional delivery does not support coupled targets; deliver land/ocean regions separately"
                    .to_string(),
            );
        }
        if self.target.kind != MeshDomainKind::Ocean {
            return Ok(());
        }
        if self.target.cell == MeshCellKind::Tri {
            Ok(())
        } else {
            Err(
                "CMRC regional ocean delivery supports only TRI domains; HEX regional ocean regions are rejected before run"
                    .to_string(),
            )
        }
    }

    fn validate_cvsm_options(&self) -> Result<(), String> {
        if self.refinement.backend != RefinementBackend::Cvsm {
            return Ok(());
        }
        let cvsm = &self.refinement.cvsm;
        if cvsm.maximum_cells == 0 {
            return Err("refinement.cvsm.maximum_cells must be positive".to_string());
        }
        if cvsm.gradation_rings_per_level == 0 {
            return Err("refinement.cvsm.gradation_rings_per_level must be positive".to_string());
        }
        if cvsm.maximum_level > 20 {
            return Err(format!(
                "refinement.cvsm.maximum_level must be <= 20, got {}",
                cvsm.maximum_level
            ));
        }
        match (cvsm.delivery, self.target.cell) {
            (crate::CertifiedDeliveryMode::Tri, MeshCellKind::Hex)
            | (crate::CertifiedDeliveryMode::Hex, MeshCellKind::Tri) => {
                return Err(
                    "CVSM delivery must match target.cell unless delivery=coupled".to_string(),
                );
            }
            _ => {}
        }
        let fixed_topology = self.target.model_format.spec().forbids_5_7_pairs
            && self.expected_euler_characteristic() == Some(2);
        if fixed_topology && cvsm.allow_heptagons == Some(true) {
            return Err(
                "CVSM allow_heptagons=true is incompatible with a closed global target that forbids 5-7 defect pairs (such as ICON); set allow_heptagons to false or auto"
                    .to_string(),
            );
        }
        let effective_heptagons = if fixed_topology {
            false
        } else {
            cvsm.allow_heptagons.unwrap_or(true)
        };
        if !cvsm.uniform_only && effective_heptagons && cvsm.allow_far_side_coarsening {
            return Err(
                "CVSM allow_far_side_coarsening=true applies only to zero-heptagon conformal stretching; set allow_heptagons=false or allow_far_side_coarsening=false"
                    .to_string(),
            );
        }
        if let DomainConfig::Regional { .. } = &self.domain {
            if self.target.kind == MeshDomainKind::Coupled {
                return Err(
                    "CVSM regional cut-out delivery does not support coupled targets; deliver land/ocean regions separately"
                        .to_string(),
                );
            }
        }
        Ok(())
    }

    fn validate_data_layers(&self) -> Result<(), String> {
        let mut ids = HashSet::new();
        let mut threshold_fields = HashSet::new();
        let mut enabled_landtype_seen = false;
        for layer in &self.data_layers {
            layer.validate()?;
            if layer.enabled && layer.role == ProjectLayerRole::LandType {
                if enabled_landtype_seen {
                    return Err("enabled LandType source is duplicated".to_string());
                }
                enabled_landtype_seen = true;
            }
            if let ProjectLayerRole::Threshold(field) = layer.role {
                self.validate_threshold_layer(layer, field)?;
                if layer.enabled && !threshold_fields.insert(field.stem()) {
                    return Err(format!(
                        "enabled threshold field '{}' is duplicated",
                        field.stem()
                    ));
                }
            }
            if !ids.insert(layer.id.as_str()) {
                return Err(format!("data layer id '{}' is duplicated", layer.id));
            }
        }
        let mut criterion_ids = HashSet::new();
        for criterion in &self.refinement.threshold_criteria {
            criterion.validate()?;
            if !criterion_ids.insert(criterion.id.as_str()) {
                return Err(format!(
                    "threshold criterion id '{}' is duplicated",
                    criterion.id
                ));
            }
            if criterion.id == LANDCOVER_CRITERION_ID {
                if matches!(criterion.value, Some(value) if value <= 0.0) {
                    return Err("landcover class threshold must be > 0".to_string());
                }
                self.validate_landtype_criterion_source(LANDCOVER_CRITERION_ID)?;
                continue;
            }
            if criterion.id == SEA_RATIO_CRITERION_ID {
                if let Some(value) = criterion.value {
                    if !(0.0..0.5).contains(&value) {
                        return Err("sea_ratio threshold must be >= 0 and < 0.5".to_string());
                    }
                }
                self.validate_landtype_criterion_source(SEA_RATIO_CRITERION_ID)?;
                continue;
            }
            let spec = threshold_criterion_by_id(&criterion.id)
                .ok_or_else(|| unknown_threshold_criterion(&criterion.id))?;
            if !self
                .data_layers
                .iter()
                .any(|layer| layer.role == ProjectLayerRole::Threshold(spec.source_field))
            {
                return Err(format!(
                    "threshold criterion '{}' has no matching '{}' data source",
                    criterion.id,
                    spec.source_field.stem()
                ));
            }
        }
        Ok(())
    }

    fn validate_landtype_criterion_source(&self, id: &str) -> Result<(), String> {
        if self
            .data_layers
            .iter()
            .any(|layer| layer.role == ProjectLayerRole::LandType)
        {
            Ok(())
        } else {
            Err(format!(
                "threshold criterion '{id}' has no matching LandType data source"
            ))
        }
    }

    fn validate_landtype_requirements(&self) -> Result<(), String> {
        let requires_surface_carve = matches!(
            self.target.kind,
            MeshDomainKind::Land | MeshDomainKind::Ocean
        );
        let requires_coupling_source = self.target.kind == MeshDomainKind::Coupled
            && (self.coupling.is_some() || self.hydro_coast.is_some());
        if !requires_surface_carve && !requires_coupling_source {
            return Ok(());
        }
        if self.data_layers.iter().any(|layer| {
            layer.role == ProjectLayerRole::LandType
                && layer.enabled
                && !layer.path.trim().is_empty()
        }) {
            Ok(())
        } else {
            Err(format!(
                "{:?} target requires an enabled landtype layer for surface carve/coupling",
                self.target.kind
            ))
        }
    }

    fn validate_refinement_sources(&self) -> Result<(), String> {
        if !self.refinement.enabled {
            return Ok(());
        }
        if self.has_specified_refinement_source()
            || self.has_calculated_refinement_source()
            || self.has_certified_merge_requirement()
            || (self.refinement.backend == RefinementBackend::Cvsm
                && self.refinement.cvsm.uniform_only)
        {
            Ok(())
        } else if self.has_active_hydro_refinement() && !self.refinement.threshold_enabled {
            Err(
                "refinement is enabled with hydro_coast but refinement.threshold_enabled is false (set refinement.threshold_enabled: true to drive hydro refinement, add a specified bbox/circle/close source, or disable refinement)"
                    .to_string(),
            )
        } else {
            Err(
                "refinement is enabled but no refinement source is enabled (add a threshold or specified bbox/circle/close source, or disable refinement)"
                    .to_string(),
            )
        }
    }

    /// A backend that cannot serve the h-field must not be paired with one.
    ///
    /// The run refuses this combination at the dispatch, which is the only
    /// place that knows what each backend can do -- but a project is edited and
    /// saved long before it is run, so the refusal has to exist here too or the
    /// only way to learn is to start a run and watch it fail. Measured before
    fn validate_backend_serves_refinement_route(&self) -> Result<(), String> {
        if !self.refinement.enabled {
            return Ok(());
        }
        let wants_hfield = matches!(&self.refinement.hfield, Some(recipe) if recipe.enabled);
        let wants_adaptive = matches!(&self.refinement.adaptive, Some(recipe) if recipe.enabled);
        if self.refinement.backend == crate::RefinementBackend::Certified && wants_adaptive {
            return Err(
                "refinement.backend certified does not consume the &adaptive point-and-radius route; use threshold or named requirement sources, or turn refinement.adaptive off"
                    .to_string(),
            );
        }
        if self.refinement.backend == crate::RefinementBackend::Cvsm && wants_adaptive {
            return Err(
                "refinement.backend cvsm does not consume the &adaptive point-and-radius route; use threshold or named requirement sources, or turn refinement.adaptive off"
                    .to_string(),
            );
        }
        if !wants_hfield {
            return Ok(());
        }
        if self.refinement.backend == crate::RefinementBackend::MethodC
            && self.refinement.method_c.algorithm == MethodCAlgorithm::LeppDelaunay
        {
            return Err(
                "refinement.method_c.algorithm lepp_delaunay does not consume the gradient-limited h-field; use refinement.adaptive or named regions"
                    .to_string(),
            );
        }
        match self.refinement.backend {
            // Red-green marks the triangles whose centres the field asks deeper;
            // stretch reads each vertex's target depth from it.
            crate::RefinementBackend::MethodC
            | crate::RefinementBackend::RedGreen
            | crate::RefinementBackend::Stretch
            | crate::RefinementBackend::IconNest => Ok(()),
            crate::RefinementBackend::Certified => Err(
                "refinement.backend certified does not consume the Method-C h-field route; use threshold or named requirement sources, or turn refinement.hfield off"
                    .to_string(),
            ),
            crate::RefinementBackend::Cvsm => Err(
                "refinement.backend cvsm does not consume the Method-C h-field route; use threshold or named requirement sources, or turn refinement.hfield off"
                    .to_string(),
            ),
        }
    }

    fn has_certified_merge_requirement(&self) -> bool {
        self.refinement.backend == crate::RefinementBackend::Certified
            && self.refinement.certified.merge.is_some()
    }

    /// CMRC's merge criteria (guide 11.111) are reverse coarsening of a
    /// regional domain, built and published as the region, and the only requirement:
    /// the engine refuses anything else, so the project does too, before a
    /// run is started.
    fn validate_certified_merge(&self) -> Result<(), String> {
        if !self.refinement.enabled || !self.has_certified_merge_requirement() {
            return Ok(());
        }
        let certified = &self.refinement.certified;
        let merge = certified.merge.as_ref().expect("checked above");
        if certified.mode != crate::CertifiedMode::ReverseCoarsening {
            return Err(
                "refinement.certified.merge needs refinement.certified.mode reverse_coarsening"
                    .to_string(),
            );
        }
        if !matches!(self.domain, DomainConfig::Regional { .. }) {
            return Err("refinement.certified.merge needs a regional domain".to_string());
        }
        if self.has_specified_refinement_source() || self.has_calculated_refinement_source() {
            return Err(
                "refinement.certified.merge replaces the threshold and specified sources; turn those off"
                    .to_string(),
            );
        }
        let nxp = self.expert.nxp.unwrap_or(match self.target.resolution {
            ResolutionSpec::Nxp(nxp) => nxp,
            ResolutionSpec::ApproxKm(km) => crate::km_to_nxp(km),
            ResolutionSpec::ApproxDegree(degrees) => crate::degree_to_nxp(degrees),
        });
        let nxp = usize::try_from(nxp.max(1)).unwrap_or(1);
        let base_m = earthmesh_core::resolution::base_cell_metres(nxp);
        let Some(levels) = earthmesh_core::resolution::levels_to_cell(nxp, merge.finest_m) else {
            return Err(format!(
                "refinement.certified.merge finest_m {} is not finer than the base cell ({base_m:.0} m)",
                merge.finest_m
            ));
        };
        if levels > usize::from(certified.maximum_level) {
            return Err(format!(
                "refinement.certified.merge finest_m {} is {levels} levels below the base cell ({base_m:.0} m); maximum_level is {}",
                merge.finest_m, certified.maximum_level
            ));
        }
        Ok(())
    }

    fn has_specified_refinement_source(&self) -> bool {
        self.refinement.specified_circle.is_some()
            || self.refinement.specified_bbox.is_some()
            || self.refinement.specified_close.is_some()
    }

    fn has_active_hydro_refinement(&self) -> bool {
        let merit_layer_disabled = self
            .data_layers
            .iter()
            .any(|layer| layer.role == ProjectLayerRole::MeritHydro)
            && !self
                .data_layers
                .iter()
                .any(|layer| layer.enabled && layer.role == ProjectLayerRole::MeritHydro);
        !merit_layer_disabled
            && self.hydro_coast.as_ref().is_some_and(|hydro| {
                !hydro.merit_root.trim().is_empty()
                    && (hydro.has_river_refinement()
                        || (hydro.coast_refinement_enabled
                            && (hydro.coast_land_refinement_enabled
                                || hydro.coast_ocean_refinement_enabled)))
            })
    }

    fn has_calculated_refinement_source(&self) -> bool {
        self.refinement.threshold_enabled
            && (self
                .data_layers
                .iter()
                .any(|layer| self.layer_has_threshold_criterion(layer))
                || self.has_active_hydro_refinement())
    }

    pub(crate) fn layer_has_threshold_criterion(&self, layer: &ProjectDataLayer) -> bool {
        if !layer.enabled {
            return false;
        }
        match layer.role {
            ProjectLayerRole::LandType => {
                self.effective_landcover_criterion()
                    .is_some_and(|criterion| criterion.enabled)
                    || self
                        .effective_sea_ratio_criterion()
                        .is_some_and(|criterion| criterion.enabled)
            }
            ProjectLayerRole::Threshold(field) => {
                self.threshold_statistic_enabled(field, ThresholdStatistic::Mean)
                    || self.threshold_statistic_enabled(field, ThresholdStatistic::Std)
            }
            ProjectLayerRole::MeritHydro | ProjectLayerRole::Cama => false,
        }
    }

    fn validate_statistical_refinement_route(&self) -> Result<(), String> {
        if !self.refinement.enabled || !self.refinement.threshold_enabled {
            return Ok(());
        }
        if !self
            .data_layers
            .iter()
            .any(|layer| self.layer_has_threshold_criterion(layer))
        {
            return if self.refinement.threshold_region.is_some() {
                Err("refinement.threshold_region requires an active statistical threshold criterion".into())
            } else {
                Ok(())
            };
        }
        let adaptive_enabled = self
            .refinement
            .adaptive
            .as_ref()
            .is_none_or(|recipe| recipe.enabled);
        let supported = match self.refinement.backend {
            crate::RefinementBackend::Certified | crate::RefinementBackend::Cvsm => true,
            crate::RefinementBackend::MethodC
                if self.refinement.method_c.algorithm == MethodCAlgorithm::Canonical =>
            {
                self.refinement
                    .hfield
                    .as_ref()
                    .is_some_and(|recipe| recipe.enabled)
                    || (self.refinement.threshold_region.is_none() && adaptive_enabled)
            }
            crate::RefinementBackend::RedGreen
            | crate::RefinementBackend::Stretch
            | crate::RefinementBackend::IconNest => {
                adaptive_enabled
                    || self
                        .refinement
                        .hfield
                        .as_ref()
                        .is_some_and(|recipe| recipe.enabled)
            }
            crate::RefinementBackend::MethodC => adaptive_enabled,
        };
        if !supported {
            return Err(if self.refinement.threshold_region.is_some() {
                "refinement.threshold_region requires Certified, canonical MethodC or RedGreen with hfield, or RedGreen/LEPP-Delaunay with adaptive enabled"
            } else {
                "statistical threshold refinement requires Certified, canonical MethodC or RedGreen with hfield, or adaptive enabled; disable threshold refinement for named regions only"
            }.into());
        }
        Ok(())
    }

    pub(crate) fn threshold_statistic_enabled(
        &self,
        field: ThresholdField,
        statistic: ThresholdStatistic,
    ) -> bool {
        self.effective_threshold_criterion(field, statistic)
            .is_some_and(|criterion| criterion.enabled)
    }

    fn validate_expert_refinement_levels(&self) -> Result<(), String> {
        if !self.refinement.enabled {
            return Ok(());
        }
        if self.has_specified_refinement_source() && self.expert.max_iter_spc == Some(0) {
            return Err(
                "expert max_iter_spc override must be > 0 when specified refinement is enabled"
                    .to_string(),
            );
        }
        if self.has_calculated_refinement_source() && self.expert.max_iter_cal == Some(0) {
            return Err(
                "expert max_iter_cal override must be > 0 when calculated refinement is enabled"
                    .to_string(),
            );
        }
        Ok(())
    }

    fn validate_threshold_layer(
        &self,
        layer: &ProjectDataLayer,
        field: ThresholdField,
    ) -> Result<(), String> {
        if !layer.enabled {
            return Ok(());
        }
        criterion_catalog()
            .iter()
            .find(|criterion| criterion.field == field)
            .ok_or_else(|| format!("unknown threshold field '{}'", field.stem()))?;
        Ok(())
    }
}

impl DomainConfig {
    fn validate(&self) -> Result<(), String> {
        match self {
            DomainConfig::Global => Ok(()),
            DomainConfig::Regional { shape, sea_ratio } => {
                shape.validate()?;
                if let Some(ratio) = sea_ratio {
                    if !ratio.is_finite() {
                        return Err("domain sea_ratio must be finite".to_string());
                    }
                    if !(0.0..=1.0).contains(ratio) {
                        return Err("domain sea_ratio must be between 0 and 1".to_string());
                    }
                }
                Ok(())
            }
        }
    }
}

impl RegionShape {
    fn validate(&self) -> Result<(), String> {
        match self {
            RegionShape::Bbox { w, e, n, s } => {
                if !w.is_finite() || !e.is_finite() || !n.is_finite() || !s.is_finite() {
                    return Err("bbox coordinates must be finite".to_string());
                }
                if !(-180.0..=180.0).contains(w) || !(-180.0..=180.0).contains(e) {
                    return Err("bbox longitudes must be between -180 and 180".to_string());
                }
                if !(-90.0..=90.0).contains(s) || !(-90.0..=90.0).contains(n) {
                    return Err("bbox latitudes must be between -90 and 90".to_string());
                }
                if w == e {
                    return Err("bbox west and east must differ".to_string());
                }
                if n <= s {
                    return Err("bbox south must be < north".to_string());
                }
                Ok(())
            }
            RegionShape::Circle {
                lon,
                lat,
                radius_km,
            } => {
                if !lon.is_finite() || !lat.is_finite() || !radius_km.is_finite() {
                    return Err("circle coordinates and radius must be finite".to_string());
                }
                if !(-180.0..=180.0).contains(lon) {
                    return Err("circle longitude must be between -180 and 180".to_string());
                }
                if !(-90.0..=90.0).contains(lat) {
                    return Err("circle latitude must be between -90 and 90".to_string());
                }
                if *radius_km <= 0.0 {
                    return Err("circle radius_km must be > 0".to_string());
                }
                const MAX_MINOR_CIRCLE_RADIUS_KM: f64 =
                    std::f64::consts::FRAC_PI_2 * (earthmesh_core::EARTH_RADIUS_METERS / 1000.0);
                if *radius_km > MAX_MINOR_CIRCLE_RADIUS_KM {
                    return Err(format!(
                        "circle radius_km must be <= {MAX_MINOR_CIRCLE_RADIUS_KM:.3} for minor-hemisphere domains"
                    ));
                }
                Ok(())
            }
            RegionShape::Shapefile { path } => {
                reject_namelist_control_chars("watershed shapefile path", path)?;
                if path.trim().is_empty() {
                    return Err("watershed shapefile path must not be empty".to_string());
                }
                let lower = path.to_ascii_lowercase();
                if !lower.ends_with(".shp") {
                    return Err("watershed domain path must end with .shp".to_string());
                }
                Ok(())
            }
            RegionShape::Close {
                path,
                format,
                boundary,
            } => {
                boundary.validate()?;
                reject_namelist_control_chars("close domain path", path)?;
                if path.trim().is_empty() {
                    return Err("close domain path must not be empty".to_string());
                }
                let lower = path.to_ascii_lowercase();
                let ok = match format {
                    crate::CloseMaskFormat::Nml => lower.ends_with(".nml"),
                    crate::CloseMaskFormat::Netcdf => {
                        lower.ends_with(".nc") || lower.ends_with(".nc4")
                    }
                    crate::CloseMaskFormat::PolygonShp => lower.ends_with(".shp"),
                    crate::CloseMaskFormat::LonLatText => {
                        lower.ends_with(".txt") || lower.ends_with(".csv")
                    }
                };
                if !ok {
                    return Err("close domain path extension does not match its format".to_string());
                }
                Ok(())
            }
        }
    }
}

impl QualityConfig {
    fn validate(&self) -> Result<(), String> {
        if !self.min_angle_deg.is_finite() {
            return Err("quality min_angle_deg must be finite".to_string());
        }
        if self.min_angle_deg <= 0.0 {
            return Err("quality min_angle_deg must be > 0".to_string());
        }
        if self.min_angle_deg >= 180.0 {
            return Err("quality min_angle_deg must be < 180".to_string());
        }
        if self.auto_refine_batch_cells == 0 {
            return Err("quality auto_refine_batch_cells must be > 0".to_string());
        }
        if self.auto_refine_batch_cells > i32::MAX as usize {
            return Err("quality auto_refine_batch_cells exceeds the engine limit".to_string());
        }
        match (self.quality_policy, &self.spatial_quality_domain) {
            (QualityPolicy::Legacy, None) => {}
            (QualityPolicy::Legacy, Some(_)) => {
                return Err(
                    "quality spatial_quality_domain requires quality_policy=domain_export"
                        .to_string(),
                )
            }
            (QualityPolicy::DomainExport, None) => {
                return Err(
                    "quality quality_policy=domain_export requires spatial_quality_domain"
                        .to_string(),
                )
            }
            (QualityPolicy::DomainExport, Some(domain)) => {
                domain.validate().map_err(|error| error.to_string())?;
            }
        }
        if let Some(lepp) = &self.lepp_post_quality {
            if lepp.maximum_insertions == 0 {
                return Err("quality lepp_post_quality maximum_insertions must be > 0".to_string());
            }
            if lepp.maximum_insertions > i32::MAX as usize {
                return Err(
                    "quality lepp_post_quality maximum_insertions exceeds the engine limit"
                        .to_string(),
                );
            }
            if matches!(lepp.maximum_edge_km, Some(value) if !value.is_finite() || value <= 0.0) {
                return Err(
                    "quality lepp_post_quality maximum_edge_km must be positive when set"
                        .to_string(),
                );
            }
        }
        Ok(())
    }
}

impl ProjectDataLayer {
    fn validate(&self) -> Result<(), String> {
        if self.id.trim().is_empty() {
            return Err("data layer id must not be empty".to_string());
        }
        if self.id.trim() != self.id {
            return Err("data layer id must not have leading or trailing whitespace".to_string());
        }
        if self.enabled && self.path.trim().is_empty() {
            return Err(format!(
                "data layer '{}' is enabled but has no path",
                self.id
            ));
        }
        reject_namelist_control_chars(&format!("data layer '{}' path", self.id), &self.path)?;
        if self.threshold_value.is_some()
            && !matches!(
                self.role,
                ProjectLayerRole::Threshold(_) | ProjectLayerRole::LandType
            )
        {
            return Err(format!(
                "data layer '{}' has a threshold value but is not a refinement layer",
                self.id
            ));
        }
        if matches!(self.threshold_value, Some(value) if !value.is_finite()) {
            return Err(format!(
                "data layer '{}' threshold value must be finite",
                self.id
            ));
        }
        if matches!(self.role, ProjectLayerRole::LandType)
            && matches!(self.threshold_value, Some(value) if value <= 0.0)
        {
            return Err(format!(
                "data layer '{}' landcover class threshold must be > 0",
                self.id
            ));
        }
        Ok(())
    }
}

impl ThresholdCriterionConfig {
    fn validate(&self) -> Result<(), String> {
        if self.id.trim().is_empty() || self.id.trim() != self.id {
            return Err(
                "threshold criterion id must be non-empty without surrounding whitespace"
                    .to_string(),
            );
        }
        if matches!(self.value, Some(value) if !value.is_finite()) {
            return Err(format!(
                "threshold criterion '{}' value must be finite",
                self.id
            ));
        }
        Ok(())
    }
}

impl RefinementRecipe {
    fn validate(&self) -> Result<(), String> {
        self.method_c.validate()?;
        self.certified.validate()?;
        if let Some(shape) = &self.threshold_region {
            shape
                .validate()
                .map_err(|err| format!("refinement.threshold_region: {err}"))?;
            if matches!(shape, RegionShape::Close { boundary, .. } if !matches!(boundary, crate::CloseBoundaryMode::Polyline))
            {
                return Err("refinement.threshold_region only supports polyline close boundaries; calculated masks do not apply boundary transforms".into());
            }
        }
        if let Some(circles) = &self.specified_circle {
            let circles = circles.as_slice();
            if circles.is_empty() {
                return Err(
                    "specified_circle must name at least one circle when present".to_string(),
                );
            }
            for circle in circles {
                circle.validate()?;
            }
        }
        if let Some(bbox) = &self.specified_bbox {
            bbox.validate()?;
        }
        if let Some(close) = &self.specified_close {
            close.validate()?;
        }
        if let Some(hfield) = &self.hfield {
            hfield.validate()?;
            if self.backend != crate::RefinementBackend::Cvsm
                && hfield.enabled
                && hfield.max_level > 5
            {
                return Err("h-field max_level must be in 0..=5".to_string());
            }
        }
        if let Some(adaptive) = &self.adaptive {
            if adaptive.max_level > METHOD_C_MAX_AUTO_REFINE_LEVEL {
                return Err(format!(
                    "refinement.adaptive.max_level must be <= {METHOD_C_MAX_AUTO_REFINE_LEVEL}"
                ));
            }
            if let Some(base_m) = adaptive.base_m {
                if !base_m.is_finite() || base_m <= 0.0 {
                    return Err("refinement.adaptive.base_m must be finite and > 0".to_string());
                }
            }
        }
        let shape_count = usize::from(self.specified_circle.is_some())
            + usize::from(self.specified_bbox.is_some())
            + usize::from(self.specified_close.is_some());
        if shape_count > 1 {
            return Err("only one specified refinement shape may be enabled".to_string());
        }
        if !self.enabled {
            return Ok(());
        }
        // CMRC's merge criteria take their levels from finest_m.
        if self.backend == crate::RefinementBackend::Certified && self.certified.merge.is_some() {
            return Ok(());
        }
        // CVSM uniform_only builds a level-0 uniform sphere with no refinement passes.
        if self.backend == crate::RefinementBackend::Cvsm && self.cvsm.uniform_only {
            return Ok(());
        }
        if self.max_passes == 0 {
            return Err("refinement max_passes must be > 0 when refinement is enabled".to_string());
        }
        let max_allowed = if self.backend == crate::RefinementBackend::Cvsm {
            self.cvsm.maximum_level
        } else {
            METHOD_C_MAX_AUTO_REFINE_LEVEL
        };
        if self.max_passes > max_allowed {
            if self.backend == crate::RefinementBackend::Cvsm {
                return Err(format!(
                    "CVSM refinement max_passes ({}) must be <= cvsm.maximum_level ({})",
                    self.max_passes, self.cvsm.maximum_level
                ));
            }
            return Err(format!(
                "refinement max_passes must be <= {METHOD_C_MAX_AUTO_REFINE_LEVEL}"
            ));
        }
        Ok(())
    }
}

impl crate::CertifiedRefinementRecipe {
    fn validate(&self) -> Result<(), String> {
        if self.maximum_level > 20 {
            return Err("refinement.certified maximum_level must be in 0..=20".to_string());
        }
        if self.maximum_cells == 0 {
            return Err("refinement.certified maximum_cells must be > 0".to_string());
        }
        if self.gradation_rings_per_level == 0 {
            return Err("refinement.certified gradation_rings_per_level must be > 0".to_string());
        }
        if self.search_budget == 0 {
            return Err("refinement.certified search_budget must be > 0".to_string());
        }
        if let Some(merge) = &self.merge {
            if !merge.finest_m.is_finite() || merge.finest_m <= 0.0 {
                return Err("refinement.certified.merge finest_m must be > 0".to_string());
            }
            if merge.criteria.is_empty() {
                return Err("refinement.certified.merge names no criterion".to_string());
            }
            for (index, criterion) in merge.criteria.iter().enumerate() {
                let index = index + 1;
                if criterion.path.trim().is_empty() || criterion.variable.trim().is_empty() {
                    return Err(format!(
                        "refinement.certified.merge criterion {index} needs a path and a variable"
                    ));
                }
                if [&criterion.path, &criterion.variable]
                    .iter()
                    .any(|text| text.contains(['\'', '\n', '\r', '\0']))
                {
                    return Err(format!(
                        "refinement.certified.merge criterion {index}: a path or variable cannot hold a quote, line break, or control character"
                    ));
                }
                if !criterion.threshold.is_finite() || criterion.threshold < 0.0 {
                    return Err(format!(
                        "refinement.certified.merge criterion {index} threshold must be >= 0"
                    ));
                }
                if criterion.statistic == crate::CertifiedMergeStatistic::Purity
                    && criterion.threshold > 1.0
                {
                    return Err(format!(
                        "refinement.certified.merge criterion {index}: a purity threshold is a share, at most 1"
                    ));
                }
            }
        }
        Ok(())
    }
}

impl MethodCRefinementRecipe {
    fn validate(&self) -> Result<(), String> {
        if self.max_cycles == 0 {
            return Err("refinement.method_c max_cycles must be > 0".to_string());
        }
        if !self.target_size_tolerance.is_finite() || self.target_size_tolerance < 1.0 {
            return Err(
                "refinement.method_c target_size_tolerance must be finite and >= 1".to_string(),
            );
        }
        if !self.maximum_neighbor_size_ratio.is_finite() || self.maximum_neighbor_size_ratio <= 1.0
        {
            return Err(
                "refinement.method_c maximum_neighbor_size_ratio must be finite and > 1"
                    .to_string(),
            );
        }
        if self.maximum_vertices == 0 {
            return Err("refinement.method_c maximum_vertices must be > 0".to_string());
        }
        if self.maximum_insertions_per_cycle == 0 {
            return Err("refinement.method_c maximum_insertions_per_cycle must be > 0".to_string());
        }
        if self.maximum_path_length == 0 {
            return Err("refinement.method_c maximum_path_length must be > 0".to_string());
        }
        if !self.minimum_triangle_angle_deg.is_finite()
            || !(0.0..60.0).contains(&self.minimum_triangle_angle_deg)
        {
            return Err(
                "refinement.method_c minimum_triangle_angle_deg must be finite and in [0, 60)"
                    .to_string(),
            );
        }
        Ok(())
    }
}

impl HfieldRefinementRecipe {
    fn validate(&self) -> Result<(), String> {
        if !self.enabled {
            return Ok(());
        }
        if !self.g.is_finite() || self.g <= 0.0 {
            return Err("h-field gradation g must be positive".to_string());
        }
        if self.max_level > 20 {
            return Err("h-field max_level must be in 0..=20".to_string());
        }
        if matches!(self.base_m, Some(base) if !base.is_finite() || base <= 0.0) {
            return Err("h-field base_m must be positive when set".to_string());
        }
        match (self.origin_lon, self.origin_lat) {
            (None, None) => {}
            (Some(lon), Some(lat))
                if lon.is_finite()
                    && lat.is_finite()
                    && (-180.0..=180.0).contains(&lon)
                    && (-90.0..=90.0).contains(&lat) => {}
            (Some(_), Some(_)) => {
                return Err("h-field origin must be valid WGS84 lon/lat".to_string())
            }
            _ => return Err("h-field origin_lon and origin_lat must be set together".to_string()),
        }
        Ok(())
    }
}

impl SpecifiedCircleRefinement {
    fn validate(&self) -> Result<(), String> {
        if !self.lon.is_finite() || !self.lat.is_finite() || !self.radius_km.is_finite() {
            return Err("specified refinement circle values must be finite".to_string());
        }
        if !(-180.0..=180.0).contains(&self.lon) {
            return Err("specified refinement longitude must be between -180 and 180".to_string());
        }
        if !(-90.0..=90.0).contains(&self.lat) {
            return Err("specified refinement latitude must be between -90 and 90".to_string());
        }
        if self.radius_km <= 0.0 {
            return Err("specified refinement radius_km must be > 0".to_string());
        }
        Ok(())
    }
}

impl SpecifiedBboxRefinement {
    fn validate(&self) -> Result<(), String> {
        RegionShape::Bbox {
            w: self.w,
            e: self.e,
            s: self.s,
            n: self.n,
        }
        .validate()
        .map_err(|e| format!("specified refinement {e}"))
    }
}

impl SpecifiedCloseRefinement {
    fn validate(&self) -> Result<(), String> {
        self.boundary.validate()?;
        reject_namelist_control_chars("specified refinement close path", &self.path)?;
        let path = self.path.trim();
        if path.is_empty() {
            return Err("specified refinement close path must not be empty".to_string());
        }
        let lower = path.to_ascii_lowercase();
        if [".shp", ".nml", ".nc", ".nc4", ".txt", ".csv"]
            .iter()
            .any(|extension| lower.ends_with(extension))
        {
            Ok(())
        } else {
            Err(
                "specified refinement close path must end with .shp, .nml, .nc, .nc4, .txt, or .csv"
                    .to_string(),
            )
        }
    }
}

impl MeshTargetConfig {
    fn validate(&self) -> Result<(), String> {
        match self.resolution {
            ResolutionSpec::Nxp(n) if n <= 0 => {
                Err("target resolution Nxp must be > 0".to_string())
            }
            ResolutionSpec::ApproxKm(km) if !km.is_finite() => {
                Err("target resolution ApproxKm must be finite".to_string())
            }
            ResolutionSpec::ApproxKm(km) if km <= 0.0 => {
                Err("target resolution ApproxKm must be > 0".to_string())
            }
            ResolutionSpec::ApproxDegree(degrees) if !degrees.is_finite() => {
                Err("target resolution ApproxDegree must be finite".to_string())
            }
            ResolutionSpec::ApproxDegree(degrees) if degrees <= 0.0 => {
                Err("target resolution ApproxDegree must be > 0".to_string())
            }
            _ => Ok(()),
        }?;
        // Every model stays selectable: the canonical EarthMesh gridfile is
        // written whatever the target, and a combination with no adapter simply
        // delivers no model-specific file. What that costs is stated by
        // `ProjectTargetTriple::skipped_adapter_reason` rather than by refusing
        // the project, so a user is not forced to guess which model will
        // consume the mesh before they can build it.
        if let Some(reason) = ProjectTargetTriple::from(self).rejection_reason() {
            Err(reason.message().to_string())
        } else {
            Ok(())
        }
    }
}

impl ExpertOverrides {
    fn validate(&self, max_refine_level_u8: u8) -> Result<(), String> {
        if matches!(self.nxp, Some(n) if n <= 0) {
            return Err("expert nxp override must be > 0".to_string());
        }
        if matches!(self.openmp, Some(n) if n <= 0) {
            return Err("expert openmp override must be > 0".to_string());
        }
        if matches!(self.niter, Some(n) if n <= 0) {
            return Err("expert niter override must be > 0".to_string());
        }
        if matches!(self.niter_refine, Some(n) if n <= 0) {
            return Err("expert niter_refine override must be > 0".to_string());
        }
        let max_refine_level = i32::from(max_refine_level_u8);
        if matches!(self.max_iter_spc, Some(n) if !(0..=max_refine_level).contains(&n)) {
            return Err(format!(
                "expert max_iter_spc override must be between 0 and {max_refine_level_u8}"
            ));
        }
        if matches!(self.max_iter_cal, Some(n) if !(0..=max_refine_level).contains(&n)) {
            return Err(format!(
                "expert max_iter_cal override must be between 0 and {max_refine_level_u8}"
            ));
        }
        if matches!(self.regional_mother_levels, Some(n) if n > METHOD_C_MAX_AUTO_REFINE_LEVEL) {
            return Err(format!(
                "expert regional_mother_levels must be between 0 and {METHOD_C_MAX_AUTO_REFINE_LEVEL}"
            ));
        }
        validate_expert_i32_list(&self.halo, "expert HALO override")?;
        validate_expert_i32_list(
            &self.max_transition_row,
            "expert max_transition_row override",
        )?;
        if let Some(set_dis_type) = &self.set_dis_type {
            match set_dis_type.as_str() {
                "linear" | "nonlinear1" | "nonlinear2" | "nonlinear3" => {}
                _ => {
                    return Err(
                        "expert set_dis_type must be linear/nonlinear1/nonlinear2/nonlinear3"
                            .to_string(),
                    );
                }
            }
        }
        if matches!(self.num_rc, Some(n) if n < 0) {
            return Err("expert num_rc override must be >= 0".to_string());
        }
        if matches!(self.vertex_pretect_layers, Some(n) if n <= 0) {
            return Err("expert vertex_pretect_layers override must be > 0".to_string());
        }
        if matches!(self.spring_global_type, Some(n) if !(0..=1).contains(&n)) {
            return Err("expert spring_global_type override must be 0 or 1".to_string());
        }
        if matches!(self.spring_regional_type, Some(n) if !(0..=2).contains(&n)) {
            return Err("expert spring_regional_type override must be 0, 1, or 2".to_string());
        }
        if self.spring_global_type.unwrap_or(0) > 0 && self.spring_regional_type.unwrap_or(0) > 0 {
            return Err(
                "only one of expert spring_global_type and spring_regional_type can be > 0"
                    .to_string(),
            );
        }
        if matches!(self.beta, Some(v) if !v.is_finite() || v <= 0.0) {
            return Err("expert beta override must be finite and > 0".to_string());
        }
        if matches!(self.relax, Some(v) if !v.is_finite() || v <= 0.0) {
            return Err("expert relax override must be finite and > 0".to_string());
        }
        Ok(())
    }
}

fn validate_expert_i32_list(values: &Option<Vec<i32>>, label: &str) -> Result<(), String> {
    let Some(values) = values else {
        return Ok(());
    };
    if values.is_empty() || values.len() > 9 {
        return Err(format!("{label} must contain 1 to 9 values"));
    }
    if values.iter().any(|value| *value < 0) {
        return Err(format!("{label} values must be >= 0"));
    }
    Ok(())
}

impl HydroCoastConfig {
    fn validate(&self) -> Result<(), String> {
        reject_namelist_control_chars("hydro_coast merit_root", &self.merit_root)?;
        if self.merit_root.trim().is_empty() {
            return Err("hydro_coast merit_root must not be empty".to_string());
        }
        if let Some(path) = &self.cama_root {
            reject_namelist_control_chars("hydro_coast cama_root", path)?;
        }
        if matches!(&self.cama_root, Some(path) if path.trim().is_empty()) {
            return Err("hydro_coast cama_root must not be empty when set".to_string());
        }
        if !self.r3_width_m.is_finite() || !self.r2_width_m.is_finite() {
            return Err("hydro_coast widths must be finite".to_string());
        }
        if self.r3_width_m <= 0.0 || self.r2_width_m <= 0.0 {
            return Err("hydro_coast widths must be > 0".to_string());
        }
        if self.r3_width_m < self.r2_width_m {
            return Err("hydro_coast r3_width_m must be >= r2_width_m".to_string());
        }
        if !self.r3_upa_km2.is_finite() || !self.r2_upa_km2.is_finite() {
            return Err("hydro_coast upstream areas must be finite".to_string());
        }
        if self.r3_upa_km2 <= 0.0 || self.r2_upa_km2 <= 0.0 {
            return Err("hydro_coast upstream areas must be > 0".to_string());
        }
        if self.r3_upa_km2 < self.r2_upa_km2 {
            return Err("hydro_coast r3_upa_km2 must be >= r2_upa_km2".to_string());
        }
        if let Some(value) = self.river_width_threshold_m {
            if !value.is_finite() || value <= 0.0 {
                return Err(
                    "hydro_coast river_width_threshold_m must be finite and > 0".to_string()
                );
            }
            if value < self.r2_width_m {
                return Err(
                    "hydro_coast river_width_threshold_m must be >= the supported river width minimum"
                        .to_string(),
                );
            }
        }
        if let Some(value) = self.river_upstream_area_threshold_km2 {
            if !value.is_finite() || value <= 0.0 {
                return Err(
                    "hydro_coast river_upstream_area_threshold_km2 must be finite and > 0"
                        .to_string(),
                );
            }
            if value < self.r2_upa_km2 {
                return Err(
                    "hydro_coast river_upstream_area_threshold_km2 must be >= the supported upstream area minimum"
                        .to_string(),
                );
            }
        }
        if !self.coast_buffer_km.is_finite() || self.coast_buffer_km < 0.0 {
            return Err("hydro_coast coast_buffer_km must be finite and >= 0".to_string());
        }
        if self.coast_buffer_km > 1_000.0 {
            return Err("hydro_coast coast_buffer_km must be <= 1000".to_string());
        }
        if self.merit_stride != 1 {
            return Err(
                "hydro_coast merit_stride must be 1 for physical coast adjacency and production coupling"
                    .to_string(),
            );
        }
        Ok(())
    }
}

impl CoupledMeshConfig {
    fn validate(&self, project: &ProjectConfig) -> Result<(), String> {
        if matches!(&self.cama_root, Some(path) if path.trim().is_empty()) {
            return Err("coupling cama_root must not be empty when set".to_string());
        }
        if let Some(path) = self.cama_root.as_deref() {
            if path.contains(['\'', '\n', '\r', '\0']) {
                return Err(
                    "coupling cama_root cannot hold a quote, line break, or control character"
                        .to_string(),
                );
            }
        }
        if project.target.kind != MeshDomainKind::Coupled {
            return Err("coupling config requires the coupled target kind".to_string());
        }
        if !project.data_layers.iter().any(|layer| {
            layer.enabled
                && !layer.path.trim().is_empty()
                && layer.role == ProjectLayerRole::LandType
        }) {
            return Err(
                "coupling config requires an enabled landtype layer for LOCmesh point sampling"
                    .to_string(),
            );
        }
        if self.identify_river_mouth
            && !matches!(
                self.cama_root.as_deref(),
                Some(path) if !path.trim().is_empty()
            )
        {
            return Err(
                "coupling river-mouth identification requires coupling.cama_root".to_string(),
            );
        }
        Ok(())
    }
}

/// The ids are the source file's stem plus `_mean` or `_std`, and the stem is
/// not always the catalog name: slope's file is `slope_avg.nc`, so `slope_mean`
/// is refused. Name the id that was meant, and every id there is.
fn unknown_threshold_criterion(id: &str) -> String {
    let catalog = crate::threshold_criterion_catalog();
    let meant = catalog.iter().find(|spec| {
        crate::criterion_by_id(id.rsplit_once('_').map_or(id, |(stem, _)| stem))
            .is_some_and(|named| named.field == spec.source_field)
            && id.ends_with(spec.statistic.suffix())
    });
    let ids = catalog
        .iter()
        .map(|spec| spec.id.as_str())
        .chain([LANDCOVER_CRITERION_ID, SEA_RATIO_CRITERION_ID])
        .collect::<Vec<_>>()
        .join(", ");
    match meant {
        Some(spec) => format!(
            "unknown threshold criterion '{id}'; did you mean '{}'? Criterion ids are the source \
             file stem plus _mean or _std: {ids}",
            spec.id
        ),
        None => format!(
            "unknown threshold criterion '{id}'; criterion ids are the source file stem plus \
             _mean or _std: {ids}"
        ),
    }
}
