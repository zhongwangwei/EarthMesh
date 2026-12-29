//! Namelist controls for the CMRC peer backend.

use std::io;

use crate::namelist_reader::{namelist_assignments, namelist_has_section};
use earthmesh_refine_certified::requirement::heterogeneity::Statistic;
use earthmesh_refine_certified::AngleContractId;

pub use earthmesh_refine_certified::construction::{
    CertifiedDelivery, CertifiedMode, CertifiedRunOptions, CvsmRunOptions, DualRepairMode,
    DualRepairOptions,
};

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn parse_bool(field: &str, value: &str) -> io::Result<bool> {
    match value.trim().to_ascii_lowercase().as_str() {
        ".true." | "true" | "t" => Ok(true),
        ".false." | "false" | "f" => Ok(false),
        other => Err(invalid(format!("{field} must be a boolean, got {other}"))),
    }
}

/// Map a parsed `&quality` namelist block to `earthmesh_quality::QualityThresholds`.
pub fn quality_thresholds_from_namelist(
    q: &earthmesh_core::QualityNamelist,
) -> earthmesh_quality::QualityThresholds {
    earthmesh_quality::QualityThresholds {
        min_angle_warn_deg: q.min_angle_warn_deg,
        min_angle_fail_deg: q.min_angle_fail_deg,
        triangle_angle_window_deg: earthmesh_quality::TRIANGLE_ANGLE_WINDOW_DEG,
        boundary_triangle_angle_window_deg: None,
        angle_deviation_warn_deg: q.angle_deviation_warn_deg,
        aspect_ratio_warn: q.aspect_ratio_warn,
        aspect_ratio_fail: q.aspect_ratio_fail,
        cell_edge_cv_warn: q.cell_edge_cv_warn,
        area_cv_warn: q.area_cv_warn,
        max_adjacent_resolution_ratio_warn: q.max_adjacent_resolution_ratio_warn,
        worst_cells_limit: q.worst_cells_limit.max(0) as usize,
        repair_batch_limit: q.repair_batch_limit.max(0) as usize,
        repair_level_cap: None,
    }
}

fn parse_usize(field: &str, value: &str) -> io::Result<usize> {
    value.trim().parse().map_err(|_| {
        invalid(format!(
            "{field} must be a non-negative integer, got {value}"
        ))
    })
}

pub fn read_certified_options(contents: &str) -> io::Result<CertifiedRunOptions> {
    if !namelist_has_section(contents, "certified") {
        return Ok(CertifiedRunOptions::default());
    }
    let mut options = CertifiedRunOptions::default();
    let mut dual_topology_lookahead_override: Option<bool> = None;
    for assignment in namelist_assignments(contents, "certified")? {
        match assignment.field.as_str() {
            "mode" => {
                options.mode = match assignment.value.to_ascii_lowercase().as_str() {
                    "safe_mother_only" => CertifiedMode::SafeMotherOnly,
                    "reverse_coarsening" => CertifiedMode::ReverseCoarsening,
                    "stretched_mother" => CertifiedMode::StretchedMother,
                    "equidistributed_mother" => CertifiedMode::EquidistributedMother,
                    "density_scvt" => CertifiedMode::DensityScvt,
                    other => {
                        return Err(invalid(format!(
                    "certified mode must be safe_mother_only, reverse_coarsening, stretched_mother, equidistributed_mother or density_scvt, got {other}"
                )))
                    }
                }
            }
            "delivery" => {
                options.delivery = match assignment.value.to_ascii_lowercase().as_str() {
                    "tri" => CertifiedDelivery::Tri,
                    "hex" => CertifiedDelivery::Hex,
                    "coupled" => CertifiedDelivery::Coupled,
                    other => {
                        return Err(invalid(format!(
                            "certified delivery must be tri, hex, or coupled, got {other}"
                        )))
                    }
                }
            }
            "angle_contract" => {
                options.angle_contract = match assignment.value.to_ascii_lowercase().as_str() {
                    "legacy_strict_40_to_80" => AngleContractId::LegacyStrict40To80,
                    "domain_quality_38_to_82_v1" => AngleContractId::DomainQuality38To82V1,
                    other => {
                        return Err(invalid(format!(
                            "certified angle_contract must be legacy_strict_40_to_80 or domain_quality_38_to_82_v1, got {other}"
                        )))
                    }
                }
            }
            "maximum_level" => {
                options.maximum_level = parse_usize(&assignment.field, &assignment.value)?
            }
            "maximum_cells" => {
                options.maximum_cells = parse_usize(&assignment.field, &assignment.value)?
            }
            "gradation_rings_per_level" => {
                options.gradation_rings_per_level =
                    parse_usize(&assignment.field, &assignment.value)?
            }
            "search_budget" => {
                options.search_budget = parse_usize(&assignment.field, &assignment.value)?
            }
            "dual_repair" => {
                options.dual_repair = match assignment.value.trim().to_ascii_lowercase().as_str() {
                    "off" | "none" | ".false." | "false" | "f" => DualRepairOptions::off(),
                    "per_component" | "ratio_only" => DualRepairOptions {
                        mode: DualRepairMode::PerComponentRatioOnly,
                        topology_lookahead: false,
                    },
                    "coupled" | "whole_mesh" | ".true." | "true" | "t" => {
                        DualRepairOptions::coupled()
                    }
                    other => {
                        return Err(invalid(format!(
                            "certified dual_repair must be off, per_component, or coupled, got {other}"
                        )))
                    }
                }
            }
            "dual_topology_lookahead" => {
                dual_topology_lookahead_override =
                    Some(parse_bool(&assignment.field, &assignment.value)?);
            }
            // Retired (guide 11.116): a regional run is built and published
            // as its region, a global run whole. Older namelists still name it.
            "materialization" => eprintln!(
                "earthmesh_cli: warning: &certified materialization='{}' is ignored: a regional \
                 run is built as its region, a global run as the whole sphere",
                assignment.value
            ),
            other => return Err(invalid(format!("unknown &certified field '{other}'"))),
        }
    }
    if let Some(lookahead) = dual_topology_lookahead_override {
        options.dual_repair.topology_lookahead = lookahead;
    }
    if options.maximum_cells == 0
        || options.gradation_rings_per_level == 0
        || options.search_budget == 0
    {
        return Err(invalid(
            "certified maximum_cells, gradation_rings_per_level, and search_budget must be positive",
        ));
    }
    Ok(options)
}

/// Parse `&cvsm` options for the independent CVSM backend.
pub fn read_cvsm_options(contents: &str) -> io::Result<CvsmRunOptions> {
    if !namelist_has_section(contents, "cvsm") {
        return Ok(CvsmRunOptions::default());
    }
    let mut options = CvsmRunOptions::default();
    for assignment in namelist_assignments(contents, "cvsm")? {
        match assignment.field.as_str() {
            "uniform_only" => {
                options.uniform_only = parse_bool(&assignment.field, &assignment.value)?;
            }
            "allow_heptagons" => {
                options.allow_heptagons = match assignment.value.trim().to_ascii_lowercase().as_str()
                {
                    "auto" => None,
                    other => Some(parse_bool(&assignment.field, other)?),
                };
            }
            "allow_far_side_coarsening" => {
                options.allow_far_side_coarsening =
                    parse_bool(&assignment.field, &assignment.value)?;
            }
            "delivery" => {
                options.delivery = match assignment.value.to_ascii_lowercase().as_str() {
                    "tri" => CertifiedDelivery::Tri,
                    "hex" => CertifiedDelivery::Hex,
                    "coupled" => CertifiedDelivery::Coupled,
                    other => {
                        return Err(invalid(format!(
                            "cvsm delivery must be tri, hex, or coupled, got {other}"
                        )))
                    }
                }
            }
            "angle_contract" => {
                options.angle_contract = match assignment.value.to_ascii_lowercase().as_str() {
                    "legacy_strict_40_to_80" => AngleContractId::LegacyStrict40To80,
                    "domain_quality_38_to_82_v1" => AngleContractId::DomainQuality38To82V1,
                    other => {
                        return Err(invalid(format!(
                            "cvsm angle_contract must be legacy_strict_40_to_80 or domain_quality_38_to_82_v1, got {other}"
                        )))
                    }
                }
            }
            "maximum_level" => {
                options.maximum_level = parse_usize(&assignment.field, &assignment.value)?
            }
            "maximum_cells" => {
                options.maximum_cells = parse_usize(&assignment.field, &assignment.value)?
            }
            "gradation_rings_per_level" => {
                options.gradation_rings_per_level =
                    parse_usize(&assignment.field, &assignment.value)?
            }
            other => return Err(invalid(format!("unknown &cvsm field '{other}'"))),
        }
    }
    if options.maximum_cells == 0 || options.gradation_rings_per_level == 0 {
        return Err(invalid(
            "cvsm maximum_cells and gradation_rings_per_level must be positive",
        ));
    }
    if options.maximum_level > 20 {
        return Err(invalid(format!(
            "cvsm maximum_level must be <= 20, got {}",
            options.maximum_level
        )));
    }
    Ok(options)
}

/// How fine the merge requirement starts: a number of levels below the base
/// (NXP), or a cell size the levels are snapped to.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CertifiedFinest {
    Levels(usize),
    Metres(f64),
}

/// One merge criterion: a data layer -- a NetCDF file, or a directory of
/// 5-degree tiles -- its variable, a statistic over the samples a lattice
/// face holds, and the threshold it must meet for the face to merge.
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedMergeCriterion {
    pub file: std::path::PathBuf,
    pub variable: String,
    pub statistic: Statistic,
    pub threshold: f64,
}

/// CMRC's merge-if-homogeneous requirement (`&certified_merge`, design H3,
/// `docs/certified_mesh/heterogeneity_merge.md`): reverse coarsening starts
/// at the finest level and forms a parent only where every criterion passes
/// on the data it covers, stopping at the base (NXP). It replaces the
/// h-field requirement of `&mkrefine`.
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedMergeOptions {
    pub finest: CertifiedFinest,
    pub criteria: Vec<CertifiedMergeCriterion>,
    /// Fewer samples of a layer than this in a face give no evidence
    /// against merging it.
    pub minimum_samples: u64,
}

impl CertifiedMergeOptions {
    /// Levels below a base of `base_nxp`: as given, or the level nearest
    /// `finest_m` on the resolution ladder (`earthmesh_core::resolution`).
    pub fn levels(&self, base_nxp: usize) -> io::Result<usize> {
        match self.finest {
            CertifiedFinest::Levels(levels) => Ok(levels),
            CertifiedFinest::Metres(metres) => {
                earthmesh_core::resolution::levels_to_cell(base_nxp, metres).ok_or_else(|| {
                    invalid(format!(
                        "certified_merge finest_m={metres} is not finer than the base cell \
                         ({:.0} m at NXP={base_nxp})",
                        earthmesh_core::resolution::base_cell_metres(base_nxp)
                    ))
                })
            }
        }
    }
}

/// `&certified_merge`, if the namelist has one. Criteria are numbered:
///
/// ```text
/// &certified_merge
///   NL%finest_m = 30.            ! or NL%levels = 5
///   NL%minimum_samples = 4
///   NL%layer_file(1) = '/data/merit_hydro'   NL%layer_variable(1) = 'elv'
///   NL%statistic(1) = 'std'                  NL%threshold(1) = 5.
/// /
/// ```
///
/// Statistics are `std` (standard deviation, at most the threshold), `cv`
/// (coefficient of variation, at most) and `purity` (the most frequent
/// class's share of a categorical layer, at least).
pub fn read_certified_merge_options(contents: &str) -> io::Result<Option<CertifiedMergeOptions>> {
    if !namelist_has_section(contents, "certified_merge") {
        return Ok(None);
    }
    #[derive(Default)]
    struct Partial {
        file: Option<String>,
        variable: Option<String>,
        statistic: Option<Statistic>,
        threshold: Option<f64>,
    }
    let mut finest_m = None;
    let mut levels = None;
    let mut minimum_samples = 4u64;
    let mut partial = std::collections::BTreeMap::<usize, Partial>::new();
    for assignment in namelist_assignments(contents, "certified_merge")? {
        let value = assignment.value.trim();
        let field = assignment.field.as_str();
        let indexed = matches!(
            field,
            "layer_file" | "layer_variable" | "statistic" | "threshold"
        );
        if indexed != (assignment.indices.len() == 1) {
            return Err(invalid(format!(
                "&certified_merge {field} {}",
                if indexed {
                    "takes one criterion index, as statistic(1)"
                } else {
                    "takes no index"
                }
            )));
        }
        let criterion = || partial_entry(&assignment.indices);
        match field {
            "finest_m" => {
                let metres = value.replace(['d', 'D'], "e").parse::<f64>().ok();
                finest_m = Some(
                    metres
                        .filter(|m| m.is_finite() && *m > 0.0)
                        .ok_or_else(|| {
                            invalid(format!(
                                "certified_merge finest_m must be positive, got {value}"
                            ))
                        })?,
                )
            }
            "levels" => levels = Some(parse_usize(field, value)?),
            "minimum_samples" => minimum_samples = parse_usize(field, value)? as u64,
            "layer_file" => partial.entry(criterion()?).or_default().file = Some(value.to_owned()),
            "layer_variable" => {
                partial.entry(criterion()?).or_default().variable = Some(value.to_owned())
            }
            "statistic" => {
                partial.entry(criterion()?).or_default().statistic =
                    Some(match value.to_ascii_lowercase().as_str() {
                        "std" | "standard_deviation" => Statistic::StandardDeviation,
                        "cv" | "coefficient_of_variation" => Statistic::CoefficientOfVariation,
                        "purity" => Statistic::Purity,
                        other => {
                            return Err(invalid(format!(
                                "certified_merge statistic must be std, cv or purity, got {other}"
                            )))
                        }
                    })
            }
            "threshold" => {
                let threshold = value.replace(['d', 'D'], "e").parse::<f64>().ok();
                partial.entry(criterion()?).or_default().threshold = Some(
                    threshold
                        .filter(|t| t.is_finite() && *t >= 0.0)
                        .ok_or_else(|| {
                            invalid(format!(
                            "certified_merge threshold must be a non-negative number, got {value}"
                        ))
                        })?,
                )
            }
            other => return Err(invalid(format!("unknown &certified_merge field '{other}'"))),
        }
    }
    let finest = match (finest_m, levels) {
        (Some(metres), None) => CertifiedFinest::Metres(metres),
        (None, Some(levels)) if levels > 0 => CertifiedFinest::Levels(levels),
        (None, Some(_)) => return Err(invalid("certified_merge levels must be positive")),
        _ => {
            return Err(invalid(
                "&certified_merge needs exactly one of finest_m and levels",
            ))
        }
    };
    let mut criteria = Vec::new();
    for (index, entry) in partial {
        let (Some(file), Some(variable), Some(statistic), Some(threshold)) =
            (entry.file, entry.variable, entry.statistic, entry.threshold)
        else {
            return Err(invalid(format!(
                "certified_merge criterion {index} needs layer_file, layer_variable, statistic \
                 and threshold"
            )));
        };
        if statistic == Statistic::Purity && threshold > 1.0 {
            return Err(invalid(format!(
                "certified_merge criterion {index}: a purity threshold is a share, at most 1"
            )));
        }
        criteria.push(CertifiedMergeCriterion {
            file: file.into(),
            variable,
            statistic,
            threshold,
        });
    }
    if criteria.is_empty() {
        return Err(invalid("&certified_merge names no criterion"));
    }
    Ok(Some(CertifiedMergeOptions {
        finest,
        criteria,
        minimum_samples,
    }))
}

pub(crate) fn format_cvsm_namelist_section(opts: &CvsmRunOptions) -> String {
    let allow_heptagons = match opts.allow_heptagons {
        None => "'auto'",
        Some(true) => ".true.",
        Some(false) => ".false.",
    };
    let delivery = match opts.delivery {
        CertifiedDelivery::Tri => "tri",
        CertifiedDelivery::Hex => "hex",
        CertifiedDelivery::Coupled => "coupled",
    };
    format!(
        "&cvsm\n  NL%uniform_only = {}\n  NL%allow_heptagons = {allow_heptagons}\n  NL%allow_far_side_coarsening = {}\n  NL%delivery = '{delivery}'\n  NL%angle_contract = '{}'\n  NL%maximum_level = {}\n  NL%maximum_cells = {}\n  NL%gradation_rings_per_level = {}\n/\n",
        if opts.uniform_only { ".true." } else { ".false." },
        if opts.allow_far_side_coarsening { ".true." } else { ".false." },
        opts.angle_contract.as_str(),
        opts.maximum_level,
        opts.maximum_cells,
        opts.gradation_rings_per_level,
    )
}

fn partial_entry(indices: &[usize]) -> io::Result<usize> {
    match indices {
        [index] if *index > 0 => Ok(*index),
        _ => Err(invalid("certified_merge criteria are numbered from 1")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_the_merge_criteria_and_rejects_incomplete_ones() {
        let options = read_certified_merge_options(
            "&certified_merge\n NL%finest_m=30.\n NL%minimum_samples=6\n \
             NL%layer_file(1)='/data/merit'\n NL%layer_variable(1)='elv'\n \
             NL%statistic(1)='std'\n NL%threshold(1)=5.\n \
             NL%layer_file(2)='/data/lc.nc'\n NL%layer_variable(2)='landtype'\n \
             NL%statistic(2)='purity'\n NL%threshold(2)=0.8\n/",
        )
        .unwrap()
        .unwrap();
        assert_eq!(options.finest, CertifiedFinest::Metres(30.0));
        assert_eq!(options.minimum_samples, 6);
        assert_eq!(
            options.criteria,
            vec![
                CertifiedMergeCriterion {
                    file: "/data/merit".into(),
                    variable: "elv".into(),
                    statistic: Statistic::StandardDeviation,
                    threshold: 5.0,
                },
                CertifiedMergeCriterion {
                    file: "/data/lc.nc".into(),
                    variable: "landtype".into(),
                    statistic: Statistic::Purity,
                    threshold: 0.8,
                },
            ]
        );
        // 30 m from a 1 km base: five levels, 31 m.
        let nxp = (earthmesh_core::resolution::NXP1_CELL_METRES / 1000.0).round() as usize;
        assert_eq!(options.levels(nxp).unwrap(), 5);
        assert!(read_certified_merge_options("&mkgrd\n/").unwrap().is_none());

        let criterion = " NL%layer_file(1)='a.nc'\n NL%layer_variable(1)='v'\n \
                         NL%statistic(1)='cv'\n NL%threshold(1)=0.1\n";
        let with =
            |extra: &str| read_certified_merge_options(&format!("&certified_merge\n{extra}/"));
        assert_eq!(
            with(&format!(" NL%levels=2\n{criterion}"))
                .unwrap()
                .unwrap()
                .finest,
            CertifiedFinest::Levels(2)
        );
        // Neither or both of finest_m and levels; no criterion; a criterion
        // without its threshold; a purity over 1; an unknown statistic.
        assert!(with(criterion).is_err());
        assert!(with(&format!(" NL%levels=2\n NL%finest_m=30.\n{criterion}")).is_err());
        assert!(with(" NL%levels=2\n").is_err());
        assert!(with(
            " NL%levels=2\n NL%layer_file(1)='a.nc'\n NL%layer_variable(1)='v'\n \
                       NL%statistic(1)='std'\n"
        )
        .is_err());
        assert!(with(&format!(
            " NL%levels=2\n{}",
            criterion.replace("'cv'", "'purity'").replace("0.1", "1.5")
        ))
        .is_err());
        assert!(with(&format!(
            " NL%levels=2\n{}",
            criterion.replace("'cv'", "'median'")
        ))
        .is_err());
        assert!(with(&format!(" NL%levels=2\n NL%statistic=3\n{criterion}")).is_err());
        // A cell no finer than the base.
        let coarse = with(&format!(" NL%finest_m=900000.\n{criterion}"))
            .unwrap()
            .unwrap();
        assert!(coarse.levels(16).is_err());
    }

    #[test]
    fn parses_every_certified_option_and_rejects_unknown_values() {
        let options = read_certified_options(
            "&certified\n NL%mode='reverse_coarsening'\n NL%delivery='tri'\n \
             NL%maximum_level=5\n NL%maximum_cells=9000\n \
             NL%angle_contract='domain_quality_38_to_82_v1'\n \
             NL%gradation_rings_per_level=4\n NL%search_budget=700\n/",
        )
        .unwrap();
        assert_eq!(options.mode, CertifiedMode::ReverseCoarsening);
        assert_eq!(options.delivery, CertifiedDelivery::Tri);
        assert_eq!(
            options.angle_contract,
            AngleContractId::DomainQuality38To82V1
        );
        assert_eq!(options.maximum_level, 5);
        assert_eq!(options.maximum_cells, 9000);
        assert_eq!(options.gradation_rings_per_level, 4);
        assert_eq!(options.search_budget, 700);
        assert_eq!(options.dual_repair, DualRepairOptions::coupled());

        let disabled = read_certified_options("&certified\n NL%dual_repair='off'\n/").unwrap();
        assert_eq!(disabled.dual_repair, DualRepairOptions::off());
        let coupled = read_certified_options("&certified\n NL%dual_repair='coupled'\n/").unwrap();
        assert_eq!(coupled.dual_repair, DualRepairOptions::coupled());
        assert_eq!(
            read_certified_options("&certified\n NL%dual_repair=.true.\n/")
                .unwrap()
                .dual_repair,
            DualRepairOptions::coupled()
        );
        assert_eq!(
            read_certified_options("&certified\n NL%dual_repair=.false.\n/")
                .unwrap()
                .dual_repair,
            DualRepairOptions::off()
        );
        assert_eq!(
            read_certified_options("&certified\n NL%dual_repair='per_component'\n/")
                .unwrap()
                .dual_repair,
            DualRepairOptions {
                mode: DualRepairMode::PerComponentRatioOnly,
                topology_lookahead: false,
            }
        );
        // `dual_topology_lookahead` overrides regardless of field order in `&certified`.
        assert_eq!(
            read_certified_options(
                "&certified\n NL%dual_topology_lookahead=.false.\n NL%dual_repair='coupled'\n/"
            )
            .unwrap()
            .dual_repair,
            DualRepairOptions {
                mode: DualRepairMode::WholeMeshCoupled,
                topology_lookahead: false,
            }
        );
        assert_eq!(
            read_certified_options(
                "&certified\n NL%dual_repair='coupled'\n NL%dual_topology_lookahead=.false.\n/"
            )
            .unwrap()
            .dual_repair,
            DualRepairOptions {
                mode: DualRepairMode::WholeMeshCoupled,
                topology_lookahead: false,
            }
        );
        assert!(read_certified_options("&certified\n NL%dual_repair='typo'\n/").is_err());
        assert!(
            read_certified_options("&certified\n NL%dual_topology_lookahead='maybe'\n/").is_err()
        );

        // Retired: older namelists still name it, and it changes nothing.
        for value in ["whole", "on_demand", "regional"] {
            assert_eq!(
                read_certified_options(&format!("&certified\n NL%materialization='{value}'\n/"))
                    .unwrap(),
                CertifiedRunOptions::default()
            );
        }
        assert!(read_certified_options("&certified\n NL%mode='typo'\n/").is_err());
        assert!(read_certified_options("&certified\n NL%angle_contract='typo'\n/").is_err());
        assert!(read_certified_options("&certified\n NL%maximum_cells=0\n/").is_err());
        assert!(read_certified_options("&certified\n NL%extra=1\n/").is_err());
    }

    #[test]
    fn parses_every_cvsm_option_and_rejects_unknown_values() {
        assert_eq!(read_cvsm_options("").unwrap(), CvsmRunOptions::default());
        let parsed = read_cvsm_options(
            "&cvsm\n NL%uniform_only=.true.\n NL%allow_heptagons=.false.\n NL%allow_far_side_coarsening=.true.\n NL%delivery='tri'\n NL%angle_contract='legacy_strict_40_to_80'\n NL%maximum_level=6\n NL%maximum_cells=500000\n NL%gradation_rings_per_level=5\n/\n",
        )
        .unwrap();
        assert!(parsed.uniform_only);
        assert_eq!(parsed.allow_heptagons, Some(false));
        assert!(parsed.allow_far_side_coarsening);
        assert_eq!(parsed.delivery, CertifiedDelivery::Tri);
        assert_eq!(parsed.angle_contract, AngleContractId::LegacyStrict40To80);
        assert_eq!(parsed.maximum_level, 6);
        assert_eq!(parsed.maximum_cells, 500_000);
        assert_eq!(parsed.gradation_rings_per_level, 5);
        assert_eq!(
            read_cvsm_options("&cvsm\n NL%allow_heptagons='auto'\n/\n")
                .unwrap()
                .allow_heptagons,
            None
        );
        assert!(read_cvsm_options("&cvsm\n NL%maximum_cells=0\n/\n").is_err());
        assert!(read_cvsm_options("&cvsm\n NL%bogus=1\n/\n").is_err());
    }
}
