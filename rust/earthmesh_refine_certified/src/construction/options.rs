//! CMRC's run options: which construction, which delivery, which angle
//! contract, and its resource bounds. The CLI reads them from `&certified`
//! (`earthmesh_cli::certified_options`); the construction takes them as they
//! are.

pub use crate::coarsen::{DualRepairMode, DualRepairOptions};
use crate::AngleContractId;
use earthmesh_mesh::{IcosahedronOrientation, UniformMeshObjective};
use earthmesh_quality::QualityThresholds;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CertifiedMode {
    #[default]
    SafeMotherOnly,
    ReverseCoarsening,
    /// A coarser certified mother stretched toward the demand, falling back
    /// to the safe mother when no stretch passes (guide 11.87).
    StretchedMother,
    /// The coarsest certified mother whose moved vertices serve the demand
    /// -- the Schmidt stretch or the equidistribution, whichever needs fewer
    /// cells -- falling back to the safe mother (guide 11.88).
    EquidistributedMother,
    /// Ideal Option 3: smooth continuous size field, structured coarse-to-fine
    /// Frontal-Delaunay initialization, diagonally preconditioned L-BFGS
    /// variable-density SCVT, `{5, 6, 7}` degree cleanup, and `Hybrid HR95 +
    /// SCVT` polish under CMRC's hard geometry and requirement certificates.
    DensityScvt,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CertifiedDelivery {
    Tri,
    Hex,
    #[default]
    Coupled,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CertifiedRunOptions {
    pub mode: CertifiedMode,
    pub delivery: CertifiedDelivery,
    pub angle_contract: AngleContractId,
    pub maximum_level: usize,
    pub maximum_cells: usize,
    pub gradation_rings_per_level: usize,
    pub search_budget: usize,
    pub dual_repair: DualRepairOptions,
    pub quality_thresholds: QualityThresholds,
    pub uniform_objective: UniformMeshObjective,
    pub icosahedron_orientation: IcosahedronOrientation,
}

impl Default for CertifiedRunOptions {
    fn default() -> Self {
        Self {
            mode: CertifiedMode::SafeMotherOnly,
            delivery: CertifiedDelivery::Coupled,
            // The projects' contract (`CertifiedAngleContract::default`): a
            // namelist that names none gets what a project would. Under the
            // strict 40-80 window reverse coarsening finds no legal state on
            // some mixed demands at all (guide 11.102).
            angle_contract: AngleContractId::DomainQuality38To82V1,
            maximum_level: 8,
            maximum_cells: 10_000_000,
            gradation_rings_per_level: 3,
            search_budget: 100_000,
            dual_repair: DualRepairOptions::coupled(),
            quality_thresholds: QualityThresholds::default(),
            uniform_objective: UniformMeshObjective::Balanced,
            icosahedron_orientation: IcosahedronOrientation::PoleAligned,
        }
    }
}

/// Certified Variational Spherical Meshing (CVSM) run options.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CvsmRunOptions {
    /// Build a uniform optimized zero-defect sphere (no local refinement).
    pub uniform_only: bool,
    /// Whether 5-7 defect pairs (heptagons) are allowed.
    /// `None` = auto (`false` for topology-fixed models such as ICON, `true` otherwise).
    pub allow_heptagons: Option<bool>,
    /// Whether far-side (antipodal) cells may coarsen below the base subdivision
    /// to keep a fixed cell count via certified conformal Schmidt stretching.
    /// Valid only when heptagons are disabled (`allow_heptagons == false`).
    pub allow_far_side_coarsening: bool,
    pub delivery: CertifiedDelivery,
    pub angle_contract: AngleContractId,
    pub maximum_level: usize,
    pub maximum_cells: usize,
    pub gradation_rings_per_level: usize,
    pub quality_thresholds: QualityThresholds,
    pub uniform_objective: UniformMeshObjective,
    pub icosahedron_orientation: IcosahedronOrientation,
}

impl Default for CvsmRunOptions {
    fn default() -> Self {
        Self {
            uniform_only: false,
            allow_heptagons: None,
            allow_far_side_coarsening: false,
            delivery: CertifiedDelivery::Coupled,
            angle_contract: AngleContractId::DomainQuality38To82V1,
            maximum_level: 8,
            maximum_cells: 10_000_000,
            gradation_rings_per_level: 3,
            quality_thresholds: QualityThresholds::default(),
            uniform_objective: UniformMeshObjective::Balanced,
            icosahedron_orientation: IcosahedronOrientation::PoleAligned,
        }
    }
}
