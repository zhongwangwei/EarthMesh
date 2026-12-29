use std::collections::BTreeMap;

use super::*;
use crate::certificate::AngleContractId;
use crate::density_scvt::size_field::raster_cell_center;

fn lonlat_unit(lon_deg: f64, lat_deg: f64) -> P {
    let (lon, lat) = (lon_deg.to_radians(), lat_deg.to_radians());
    [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
}

fn spot_raster(nlon: usize, nlat: usize, spots: &[((f64, f64), f64, usize)]) -> RasterLevelField {
    let mut levels = vec![0usize; nlon * nlat];
    for j in 0..nlat {
        for i in 0..nlon {
            let p = raster_cell_center(nlon, nlat, i, j);
            for &((lon, lat), radius_km, level) in spots {
                if arc_unit(p, lonlat_unit(lon, lat)) * 6371.229 <= radius_km {
                    levels[j * nlon + i] = levels[j * nlon + i].max(level);
                }
            }
        }
    }
    RasterLevelField::new(nlon, nlat, levels).unwrap()
}

fn degree_histogram(mesh: &MeshState) -> BTreeMap<usize, usize> {
    let degs = vertex_degrees(mesh);
    let mut hist = BTreeMap::new();
    for v in mesh.active_vertex_slots() {
        *hist.entry(degs[v]).or_insert(0) += 1;
    }
    hist
}

fn max_adjacent_area_ratio(mesh: &MeshState) -> f64 {
    let areas = dual_areas(mesh);
    let mut max_r = 1.0_f64;
    for t in mesh.active_triangle_slots() {
        let [a, b, c] = mesh.triangles()[t];
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let au = areas[u];
            let av = areas[v];
            if au > 0.0 && av > 0.0 {
                let r = (au / av).max(av / au);
                max_r = max_r.max(r);
            }
        }
    }
    max_r
}

#[test]
fn size_field_respects_lipschitz_and_raw_caps() {
    let raster = spot_raster(180, 90, &[((0.0, 0.0), 2000.0, 2)]);
    let field = SmoothSizeField::new(&raster, 16, 16, 0.94, 5);
    assert!(field.has_refinement());
    let pred = field.predicted_cell_count();
    let uniform_n = 10 * 16 * 16 + 2;
    assert!(
        pred > uniform_n,
        "predicted {pred} should exceed base {uniform_n}"
    );
    // Neighbor ratio should stay smoothly graded.
    assert!(
        field.max_lipschitz_ratio() < 0.20,
        "lip={}",
        field.max_lipschitz_ratio()
    );
    // Center of spot must be at least as fine as level 2 target.
    let h_center = field.h_at(lonlat_unit(0.0, 0.0));
    assert!(
        h_center <= 0.94 * field.h_base * 0.25 * 1.02,
        "h_center={h_center}"
    );
}

#[test]
fn level_zero_returns_certified_optimized_mother() {
    let raster = RasterLevelField::new(36, 18, vec![0; 36 * 18]).unwrap();
    let built = density_scvt_certified_mesh(
        8,
        0,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        10_000,
        5,
    )
    .expect("level-0 density_scvt must succeed");
    assert_eq!(built.geometry.primal().vertex_count(), 10 * 8 * 8 + 2);
    let hist = degree_histogram(built.geometry.primal());
    assert_eq!(hist.get(&5).copied(), Some(12));
    assert_eq!(hist.get(&7).copied().unwrap_or(0), 0);
}

#[test]
fn single_circle_level2_certifies_and_smooths_transition() {
    let raster = spot_raster(180, 90, &[((0.0, 0.0), 2200.0, 2)]);
    let built = density_scvt_certified_mesh(
        16,
        2,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        100_000,
        5,
    )
    .expect("single-circle density_scvt must certify");
    let mesh = built.geometry.primal();
    let cert = built.geometry.certificate();
    assert_eq!(cert.delaunay_violations, 0);
    assert_eq!(cert.degree_outside_window, 0);
    assert!(cert.min_angle_degrees >= 38.0);
    assert!(cert.max_angle_degrees <= 82.0);
    let hist = degree_histogram(mesh);
    assert!(
        hist.keys().all(|d| (5..=7).contains(d)),
        "bad degrees: {hist:?}"
    );
    let deg7 = hist.get(&7).copied().unwrap_or(0);
    assert!(
        deg7 <= 60,
        "expected multigrid deg7 <= 60, got {deg7} ({hist:?})"
    );
    let adj = max_adjacent_area_ratio(mesh);
    assert!(
        adj < 1.35,
        "expected smooth transition adjA < 1.35, got {adj:.3}"
    );
}

#[test]
fn bisect_mesh_global_1to4_preserves_heptagon_count() {
    let mother = MotherGrid::generate_optimized(4).unwrap();
    assert_eq!(mother.mesh.vertex_count(), 162);
    let mut pents = certified_icosahedron_vertices(&mother.addresses).unwrap();
    let sr = mother.mesh.sphere_radius();
    let bisected = multigrid_init::bisect_mesh_global_1to4(&mother.mesh, &mut pents, sr).unwrap();
    assert_eq!(bisected.vertex_count(), 642);
    let hist = degree_histogram(&bisected);
    assert_eq!(hist.get(&5).copied(), Some(12));
    assert_eq!(hist.get(&6).copied(), Some(630));
    assert_eq!(hist.get(&7).copied().unwrap_or(0), 0);
    let cert = match crate::certify_geometry_with_contract(
        bisected,
        AngleContractId::DomainQuality38To82V1,
    ) {
        CertifiedMeshOutcome::GeometryCertified(g) => *g,
        other => panic!("expected certified bisected mother, got {other:?}"),
    };
    assert_eq!(cert.certificate().delaunay_violations, 0);
}

#[test]
fn two_circle_multi_region_level2_certifies() {
    let raster = spot_raster(
        180,
        90,
        &[((115.0, 30.0), 1800.0, 2), ((-60.0, -20.0), 1800.0, 2)],
    );
    let built = density_scvt_certified_mesh(
        16,
        2,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        120_000,
        5,
    )
    .expect("two-circle density_scvt must certify");
    let cert = built.geometry.certificate();
    assert_eq!(cert.delaunay_violations, 0);
    assert_eq!(cert.degree_outside_window, 0);
    assert!(cert.min_angle_degrees >= 38.0 && cert.max_angle_degrees <= 82.0);
}

#[test]
fn conformal_mobius_init_preserves_zero_heptagons_and_acute_angles() {
    let raster = spot_raster(180, 90, &[((0.0, 0.0), 2700.0, 2)]);
    let field = SmoothSizeField::new(&raster, 80, 80, 0.915, 5);
    let mother = MotherGrid::generate_optimized(8).unwrap();
    let sr = mother.mesh.sphere_radius();
    let mut mesh = mother.mesh;
    let c = multigrid_init::conformal_mobius_init(&mut mesh, &field, sr)
        .expect("conformal mobius init must apply on single-spot dipole field");
    assert!(c > 1.25, "expected c > 1.25, got {c}");
    let hist = degree_histogram(&mesh);
    assert_eq!(hist.get(&5).copied(), Some(12), "hist={hist:?}");
    assert_eq!(hist.get(&7).copied().unwrap_or(0), 0, "hist={hist:?}");
    let (lo, hi, _) = angle_stats(&mesh, 45.0, 78.0);
    assert!(
        lo >= 45.0 && hi <= 78.0,
        "expected angles in [45, 78], got [{lo:.2}, {hi:.2}]"
    );
    let areas = dual_areas(&mesh);
    let center = lonlat_unit(0.0, 0.0);
    let anti = lonlat_unit(180.0, 0.0);
    let fine_v = mesh
        .active_vertex_slots()
        .min_by(|&a, &b| {
            arc_unit(unit_xyz(mesh.vertices()[a]).unwrap(), center)
                .partial_cmp(&arc_unit(unit_xyz(mesh.vertices()[b]).unwrap(), center))
                .unwrap()
        })
        .unwrap();
    let coarse_v = mesh
        .active_vertex_slots()
        .min_by(|&a, &b| {
            arc_unit(unit_xyz(mesh.vertices()[a]).unwrap(), anti)
                .partial_cmp(&arc_unit(unit_xyz(mesh.vertices()[b]).unwrap(), anti))
                .unwrap()
        })
        .unwrap();
    assert!(
        areas[coarse_v] > 4.0 * areas[fine_v],
        "expected coarse area {} > 4x fine area {}",
        areas[coarse_v],
        areas[fine_v]
    );
}

#[test]
fn moser_equidistribute_preserves_validity_and_matches_density() {
    let raster = spot_raster(180, 90, &[((0.0, 0.0), 2700.0, 2)]);
    let field = SmoothSizeField::new(&raster, 80, 80, 0.91, 5);
    let mother = MotherGrid::generate_optimized(8).unwrap();
    let sr = mother.mesh.sphere_radius();
    let mut mesh = mother.mesh;
    assert!(
        multigrid_init::moser_equidistribute_mesh(&mut mesh, &field, sr),
        "moser equidistribution must succeed on MotherGrid(8)"
    );
    let verts = mesh.vertices();
    for t in mesh.active_triangle_slots() {
        let [a, b, c] = mesh.triangles()[t];
        assert!(
            matches!(
                earthmesh_mesh::orientation_on_sphere(verts[a], verts[b], verts[c]),
                Ok(earthmesh_mesh::Sign::Positive)
            ),
            "moser triangle {t} not positively oriented"
        );
        for corner in 0..3 {
            let nb = mesh.neighbours()[t][corner];
            if nb != 0 && t < nb {
                assert!(
                    !matches!(mesh.edge_is_illegal(t, corner), Ok(true)),
                    "moser edge ({t}, {corner}) violates Delaunay"
                );
            }
        }
    }
    let areas = dual_areas(&mesh);
    let center = lonlat_unit(0.0, 0.0);
    let anti = lonlat_unit(180.0, 0.0);
    let fine_v = mesh
        .active_vertex_slots()
        .min_by(|&a, &b| {
            let da = arc_unit(unit_xyz(mesh.vertices()[a]).unwrap(), center);
            let db = arc_unit(unit_xyz(mesh.vertices()[b]).unwrap(), center);
            da.partial_cmp(&db).unwrap()
        })
        .unwrap();
    let coarse_v = mesh
        .active_vertex_slots()
        .min_by(|&a, &b| {
            let da = arc_unit(unit_xyz(mesh.vertices()[a]).unwrap(), anti);
            let db = arc_unit(unit_xyz(mesh.vertices()[b]).unwrap(), anti);
            da.partial_cmp(&db).unwrap()
        })
        .unwrap();
    assert!(
        areas[coarse_v] > 4.0 * areas[fine_v],
        "expected coarse area {} > 4x fine area {}",
        areas[coarse_v],
        areas[fine_v]
    );
}

#[test]
fn density_scvt_is_deterministic() {
    let raster = spot_raster(90, 45, &[((20.0, 10.0), 2500.0, 1)]);
    let a = density_scvt_certified_mesh(
        8,
        1,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        20_000,
        5,
    )
    .unwrap();
    let b = density_scvt_certified_mesh(
        8,
        1,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        20_000,
        5,
    )
    .unwrap();
    assert_eq!(
        a.geometry.primal().vertex_count(),
        b.geometry.primal().vertex_count()
    );
    assert_eq!(
        a.geometry.primal().vertices(),
        b.geometry.primal().vertices()
    );
    assert_eq!(a.delivered_levels, b.delivered_levels);
}

#[test]
fn angle_barrier_gradient_matches_finite_differences() {
    let mut mesh = MotherGrid::generate_optimized(2).unwrap().mesh;
    let layout = scvt_lbfgs::ActiveLayout::build(&mesh);
    let mut x = scvt_lbfgs::read_positions_from_mesh(&mesh, &layout);
    // Perturb vertices deterministically so some corners fall below 42 deg and above 78 deg.
    for (i, xi) in x.iter_mut().enumerate() {
        let s = if i % 2 == 0 { 0.35 } else { -0.35 };
        let perturb = [
            xi[0] + s * 0.25 * (i as f64 * 1.7).sin(),
            xi[1] + s * 0.25 * (i as f64 * 2.3).cos(),
            xi[2] + s * 0.25 * (i as f64 * 3.1).sin(),
        ];
        *xi = normalize_p(perturb).unwrap();
        let sr = mesh.sphere_radius();
        mesh.move_vertex(
            layout.slots[i],
            CartesianPoint::new(xi[0] * sr, xi[1] * sr, xi[2] * sr),
        );
    }

    let lo_deg = 42.0;
    let hi_deg = 78.0;
    let weight = 1.5;
    let (e0, g_ana, h_bar) =
        scvt_lbfgs::evaluate_angle_barrier(&mesh, &layout, &x, lo_deg, hi_deg, weight);
    assert!(e0 > 0.0, "expected active barrier energy > 0, got {e0}");
    assert!(
        h_bar.iter().any(|&h| h > 0.0),
        "expected positive curvature"
    );

    let mut max_abs_err = 0.0_f64;
    let mut max_rel_err = 0.0_f64;
    let eps = 1.0e-6_f64;
    for i in 0..x.len() {
        let p = x[i];
        let ref_v = if p[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let e1 = normalize_p(cross_p(p, ref_v)).unwrap();
        let e2 = cross_p(p, e1);
        for d in [e1, e2] {
            let mut xp = x.clone();
            let mut xm = x.clone();
            xp[i] = normalize_p(add_p(p, scale_p(d, eps))).unwrap();
            xm[i] = normalize_p(add_p(p, scale_p(d, -eps))).unwrap();
            let ep =
                scvt_lbfgs::evaluate_angle_barrier(&mesh, &layout, &xp, lo_deg, hi_deg, weight).0;
            let em =
                scvt_lbfgs::evaluate_angle_barrier(&mesh, &layout, &xm, lo_deg, hi_deg, weight).0;
            let fd = (ep - em) / (2.0 * eps);
            let ana = dot_p(g_ana[i], d);
            let abs_err = (fd - ana).abs();
            let rel_err = abs_err / fd.abs().max(ana.abs()).max(1.0e-9);
            max_abs_err = max_abs_err.max(abs_err);
            max_rel_err = max_rel_err.max(rel_err);
        }
    }
    assert!(
        max_rel_err < 1.0e-6,
        "barrier gradient mismatch: max_rel_err={max_rel_err:.3e}, max_abs_err={max_abs_err:.3e}"
    );
}

#[test]
fn coarse_mesh_quality_metrics_are_small_and_finite_on_mother_grid() {
    let raster = RasterLevelField::new(36, 18, vec![0; 36 * 18]).unwrap();
    let field = SmoothSizeField::new(&raster, 4, 4, 0.92, 5);
    let mother = MotherGrid::generate_optimized(4).unwrap();
    let q = multigrid_init::evaluate_coarse_mesh_quality(&mother.mesh, &field)
        .expect("coarse quality evaluation must succeed on MotherGrid(4)");
    assert!(q.deg_ok, "expected deg_ok=true on MotherGrid(4)");
    assert_eq!(q.deg7, 0, "expected deg7=0, got {}", q.deg7);
    assert_eq!(q.flat_coarse_deg7, 0);
    assert_eq!(q.flat_fine_deg7, 0);
    assert_eq!(q.unpaired_deg7, 0);
    assert!(q.cv_rms < 0.15, "expected cv_rms < 0.15, got {}", q.cv_rms);
    assert_eq!(
        q.cv_w_frac, 0.0,
        "expected cv_w_frac=0, got {}",
        q.cv_w_frac
    );
    assert!(
        q.lap_l2 < 0.045,
        "expected lap_l2 < 0.045, got {}",
        q.lap_l2
    );
    assert!(
        q.lap_linf < 0.06,
        "expected lap_linf < 0.06, got {}",
        q.lap_linf
    );
    assert!(
        q.score.is_finite(),
        "expected finite score, got {}",
        q.score
    );
    let mask = hybrid_polish::defect_halo_mask(&mother.mesh, 1)
        .expect("MotherGrid(4) must have 12 pentagon defects");
    let degs = vertex_degrees(&mother.mesh);
    let pent_marked = mother
        .mesh
        .active_vertex_slots()
        .filter(|&v| degs[v] == 5 && mask[v])
        .count();
    assert_eq!(
        pent_marked, 12,
        "all 12 pentagons must be marked in defect halo"
    );
}

#[test]
fn cvsm_uniform_only_delivers_zero_defect_certified_mother() {
    use crate::construction::{build_cvsm_construction, CvsmRunOptions};

    let raster = spot_raster(36, 18, &[((20.0, 10.0), 1500.0, 2)]);
    let options = CvsmRunOptions {
        uniform_only: true,
        angle_contract: AngleContractId::DomainQuality38To82V1,
        ..CvsmRunOptions::default()
    };
    let built = build_cvsm_construction::<()>(4, 2, &options, &raster, 100_000, false)
        .expect("cvsm uniform_only must succeed");
    assert_eq!(built.coarsening_strategy, "cvsm_uniform");
    let hist = degree_histogram(built.geometry.primal());
    assert_eq!(hist.get(&5).copied().unwrap_or(0), 12);
    assert!(
        hist.keys().all(|&d| d == 5 || d == 6),
        "expected zero defects in uniform CVSM, got {hist:?}"
    );
    assert!(built.final_cell_requirements.is_some());
}

#[test]
fn cvsm_conformal_stretch_certifies_fixed_cell_count_with_far_side_coarsening() {
    use crate::construction::{build_cvsm_construction, CvsmRunOptions};

    let raster = spot_raster(72, 36, &[((20.0, 10.0), 800.0, 1)]);
    let options = CvsmRunOptions {
        allow_heptagons: Some(false),
        allow_far_side_coarsening: true,
        angle_contract: AngleContractId::DomainQuality38To82V1,
        ..CvsmRunOptions::default()
    };
    let built = build_cvsm_construction::<()>(8, 1, &options, &raster, 100_000, true)
        .expect("cvsm conformal stretch must certify");
    assert_eq!(built.coarsening_strategy, "cvsm_conformal_stretch");
    assert_eq!(
        built.geometry.primal().vertex_count(),
        10 * 8 * 8 + 2,
        "fixed-count conformal stretch must preserve exact vertex count"
    );
    let hist = degree_histogram(built.geometry.primal());
    assert_eq!(hist.get(&5).copied().unwrap_or(0), 12);
    assert!(
        hist.keys().all(|&d| d < 7),
        "conformal stretch must have zero heptagons, got {hist:?}"
    );
    assert!(built.final_cell_requirements.is_some());
}

#[test]
fn cvsm_zero_defect_no_far_side_coarsening_keeps_zero_heptagons() {
    use crate::construction::{build_cvsm_construction, CvsmRunOptions};

    let raster = spot_raster(72, 36, &[((20.0, 10.0), 800.0, 2)]);
    let options = CvsmRunOptions {
        allow_heptagons: Some(false),
        allow_far_side_coarsening: false,
        angle_contract: AngleContractId::DomainQuality38To82V1,
        ..CvsmRunOptions::default()
    };
    let built = build_cvsm_construction::<()>(4, 2, &options, &raster, 200_000, true)
        .expect("cvsm zero-defect must succeed");
    assert!(
        matches!(
            built.coarsening_strategy,
            "schmidt_stretch" | "equidistribution" | "none"
        ),
        "unexpected strategy {}",
        built.coarsening_strategy
    );
    let hist = degree_histogram(built.geometry.primal());
    assert_eq!(hist.get(&5).copied().unwrap_or(0), 12);
    assert!(
        hist.keys().all(|&d| d < 7),
        "fixed_topology=true must forbid degree >= 7, got {hist:?}"
    );
}

#[test]
fn cvsm_heptagons_allowed_routes_multi_region_to_density_scvt() {
    use crate::construction::{build_cvsm_construction, CvsmRunOptions};

    let raster = spot_raster(
        90,
        45,
        &[((20.0, 10.0), 2500.0, 1), ((-160.0, -10.0), 2500.0, 1)],
    );
    let options = CvsmRunOptions {
        allow_heptagons: None,
        allow_far_side_coarsening: false,
        angle_contract: AngleContractId::DomainQuality38To82V1,
        gradation_rings_per_level: 5,
        ..CvsmRunOptions::default()
    };
    let built = build_cvsm_construction::<()>(8, 1, &options, &raster, 40_000, false)
        .expect("cvsm multi-region must succeed");
    assert_eq!(built.coarsening_strategy, "density_scvt");
    assert!(built.final_cell_requirements.is_some());
    let hist = degree_histogram(built.geometry.primal());
    assert!(
        hist.keys().all(|&d| matches!(d, 5..=7)),
        "expected degrees in {{5,6,7}}, got {hist:?}"
    );
}

#[test]
fn cvsm_rejects_heptagons_on_fixed_topology_and_far_side_with_heptagons() {
    use crate::construction::{build_cvsm_construction, CvsmRunOptions};

    let raster = spot_raster(36, 18, &[((20.0, 10.0), 1500.0, 1)]);
    let bad_icon = CvsmRunOptions {
        allow_heptagons: Some(true),
        ..CvsmRunOptions::default()
    };
    let err = match build_cvsm_construction::<()>(8, 1, &bad_icon, &raster, 40_000, true) {
        Ok(_) => panic!("fixed_topology with allow_heptagons=true must fail"),
        Err(err) => err,
    };
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);

    let bad_far_side = CvsmRunOptions {
        allow_heptagons: Some(true),
        allow_far_side_coarsening: true,
        ..CvsmRunOptions::default()
    };
    let err = match build_cvsm_construction::<()>(8, 1, &bad_far_side, &raster, 40_000, false) {
        Ok(_) => panic!("allow_heptagons=true with allow_far_side_coarsening=true must fail"),
        Err(err) => err,
    };
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
}

#[test]
fn fast_spherical_triangle_area_and_log_size_field_match_reference() {
    use earthmesh_mesh::{spherical_triangle_area_unit, CartesianPoint};

    let norm = |p: [f64; 3]| {
        let l = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        [p[0] / l, p[1] / l, p[2] / l]
    };
    let tris = [
        // Tiny sub-degree triangle
        (
            norm([1.0, 0.0, 0.0]),
            norm([1.0, 0.004, 0.001]),
            norm([1.0, 0.001, 0.005]),
        ),
        // Medium ~10-degree triangle near pole
        (
            norm([0.0, 0.0, 1.0]),
            norm([0.15, 0.0, 0.99]),
            norm([0.0, 0.17, 0.985]),
        ),
        // Large octant
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ];
    for (a, b, c) in tris {
        let fast = super::scvt_lbfgs::fast_spherical_triangle_area_unit(a, b, c);
        let ref_a = spherical_triangle_area_unit([
            CartesianPoint::new(a[0], a[1], a[2]),
            CartesianPoint::new(b[0], b[1], b[2]),
            CartesianPoint::new(c[0], c[1], c[2]),
        ]);
        assert!(
            (fast - ref_a).abs() < 1.0e-12,
            "fast={fast:.16e}, ref={ref_a:.16e}, diff={:.3e}",
            (fast - ref_a).abs()
        );
    }

    let raster = spot_raster(36, 18, &[((20.0, 10.0), 1500.0, 1)]);
    let field = super::size_field::SmoothSizeField::new(&raster, 8, 8, 0.9, 5);
    for p in [
        [1.0, 0.0, 0.0],
        norm([0.9, 0.35, 0.17]),
        norm([0.0, -0.7, 0.7]),
    ] {
        let h = field.h_at(p);
        let rho = field.rho_at(p);
        let rho_half = field.rho_pow_at(p, 0.5);
        assert!(h.is_finite() && h > 0.0);
        assert!((rho - (field.h_crystal / h).powi(4)).abs() < 1.0e-10 * rho.max(1.0));
        assert!((rho_half - rho.sqrt()).abs() < 1.0e-10 * rho_half.max(1.0));
    }
}

#[test]
fn active_tile_windowed_diffusion_and_bound_short_circuit_are_exact() {
    use std::f64::consts::PI;

    let (nlon, nlat) = (144usize, 72usize);
    let raster = spot_raster(nlon, nlat, &[((115.0, 22.0), 350.0, 3)]);
    let mut field = super::size_field::SmoothSizeField::new(&raster, 16, 16, 0.98, 5);
    let bg_cap = field.h_crystal;

    // Naive full-grid reference mirroring enforce_lipschitz_and_smooth(bg_cap).
    let levels = raster.levels();
    let is_ref: Vec<bool> = levels.iter().map(|&l| l > 0).collect();
    let raw: Vec<f64> = levels
        .iter()
        .map(|&l| {
            if l == 0 {
                bg_cap
            } else {
                (0.98 * bg_cap * 2.0_f64.powi(-(l as i32))).min(bg_cap)
            }
        })
        .collect();
    let dlat_rad = PI / nlat as f64;
    let dilate_steps = ((0.026 / dlat_rad).round() as usize).clamp(1, 3);
    let mut dilated = raw.clone();
    let mut next_d = vec![0.0_f64; raw.len()];
    for _ in 0..dilate_steps {
        for j in 0..nlat {
            for i in 0..nlon {
                let mut best = dilated[j * nlon + i];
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
                next_d[j * nlon + i] = best;
            }
        }
        std::mem::swap(&mut dilated, &mut next_d);
    }
    let mut cos_lat = Vec::with_capacity(nlat);
    for j in 0..nlat {
        cos_lat.push(
            (-90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64)
                .to_radians()
                .cos(),
        );
    }
    let rings = (5.0 * 8.4_f64).max(28.5);
    let grad = (2.0_f64.ln() / rings).clamp(0.012, 0.080);
    let mut sz = dilated;
    let mut heap = std::collections::BinaryHeap::new();
    for (idx, &h) in sz.iter().enumerate() {
        if h < bg_cap {
            heap.push(std::cmp::Reverse((h.to_bits(), idx)));
        }
    }
    let center = |i: usize, j: usize| super::size_field::raster_cell_center(nlon, nlat, i, j);
    while let Some(std::cmp::Reverse((bits, idx))) = heap.pop() {
        let h = f64::from_bits(bits);
        if h > sz[idx] {
            continue;
        }
        let (i, j) = (idx % nlon, idx / nlon);
        let here = center(i, j);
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
                let other = ju * nlon + iu;
                let cand = h + grad * arc_unit(here, center(iu, ju));
                if cand < sz[other] {
                    sz[other] = cand;
                    heap.push(std::cmp::Reverse((cand.to_bits(), other)));
                }
            }
        }
    }
    let dlat_deg = 180.0 / nlat as f64;
    let smooth_passes = (2.0 * (6.5 / dlat_deg).powi(2)).round().clamp(12.0, 360.0) as usize;
    let alpha: Vec<f64> = sz
        .iter()
        .map(|&h| (h / bg_cap).clamp(0.12, 1.0).powf(1.15))
        .collect();
    let log_bg = bg_cap.ln();
    let mut lh: Vec<f64> = sz.iter().map(|&h| h.ln()).collect();
    let mut nlh = vec![0.0_f64; lh.len()];
    for _ in 0..smooth_passes {
        for j in 0..nlat {
            for i in 0..nlon {
                let idx = j * nlon + i;
                let c = lh[idx];
                let mut s = 2.0 * c;
                let mut ws = 2.0;
                for dj in [-1i64, 0, 1] {
                    let jj = j as i64 + dj;
                    if jj < 0 || jj >= nlat as i64 {
                        continue;
                    }
                    let ju = jj as usize;
                    let lw = cos_lat[ju].max(1.0e-3);
                    for di in [-1i64, 0, 1] {
                        if di == 0 && dj == 0 {
                            continue;
                        }
                        let iu = (i as i64 + di).rem_euclid(nlon as i64) as usize;
                        let w = if di == 0 || dj == 0 { lw } else { 0.5 * lw };
                        s += w * lh[ju * nlon + iu];
                        ws += w;
                    }
                }
                nlh[idx] = (c + alpha[idx] * (s / ws - c)).min(log_bg);
            }
        }
        std::mem::swap(&mut lh, &mut nlh);
    }
    let sm = (0.986 / 0.98_f64).clamp(1.0, 1.07);
    let mut max_rel = 0.0_f64;
    for j in 0..nlat {
        for i in 0..nlon {
            let idx = j * nlon + i;
            let mut ref_h = lh[idx].exp();
            if is_ref[idx] {
                ref_h = ref_h.min(raw[idx] * sm);
            }
            let got = field.h_at(center(i, j));
            max_rel = max_rel.max((got - ref_h).abs() / ref_h.max(1.0e-12));
        }
    }
    assert!(
        max_rel < 1.0e-12,
        "active-tile diffusion max_rel={max_rel:.3e}"
    );

    // Bound-check short-circuits should clamp cleanly at 0.55 and 1.45.
    assert!((field.calibrate_background_for_cell_count(10_000_000) - 0.55).abs() < 1.0e-12);
    assert!((field.calibrate_background_for_cell_count(100) - 1.45).abs() < 1.0e-12);
}

#[test]
fn fast_spherical_triangle_area_avoids_cancellation_for_tiny_triangles() {
    let norm = |p: [f64; 3]| {
        let l = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        [p[0] / l, p[1] / l, p[2] / l]
    };
    let anchor = norm([0.6, -0.5, 0.62]);
    // Build orthonormal tangent basis (t1, t2) at anchor.
    let raw_t1 = [anchor[1], -anchor[0], 0.0];
    let t1 = norm(raw_t1);
    let t2 = [
        anchor[1] * t1[2] - anchor[2] * t1[1],
        anchor[2] * t1[0] - anchor[0] * t1[2],
        anchor[0] * t1[1] - anchor[1] * t1[0],
    ];
    for eps in [1.0e-5_f64, 1.0e-6_f64, 3.0e-8_f64] {
        let b = norm([
            anchor[0] + eps * t1[0],
            anchor[1] + eps * t1[1],
            anchor[2] + eps * t1[2],
        ]);
        let c = norm([
            anchor[0] + 0.3 * eps * t1[0] + 0.9 * eps * t2[0],
            anchor[1] + 0.3 * eps * t1[1] + 0.9 * eps * t2[1],
            anchor[2] + 0.3 * eps * t1[2] + 0.9 * eps * t2[2],
        ]);
        let fast = super::scvt_lbfgs::fast_spherical_triangle_area_unit(anchor, b, c);
        // Planar right-height area matches spherical excess to O(eps^2) <= 1e-10 here.
        let ref_a = 0.5 * eps * (0.9 * eps);
        let rel = (fast - ref_a).abs() / ref_a;
        assert!(
            rel < 1.0e-6,
            "eps={eps:.1e} fast={fast:.16e} ref={ref_a:.16e} rel={rel:.3e}"
        );
    }
}

#[test]
fn shrink_deficit_cells_uses_area_scaled_tolerance_at_l17_scale() {
    use earthmesh_mesh::CartesianPoint;

    let mut mesh = MotherGrid::generate(4).unwrap().mesh;
    let sr = mesh.sphere_radius();
    // Apply an exact conformal stereographic scaling toward the north pole
    // (c = 6.0e5). Every triangle on the sphere stays near-equilateral and
    // Delaunay, while the pole cell shrinks to ~2.3e-13 sr (L17 scale at NXP=16,
    // well below the old fixed 1e-12 sr tolerance).
    let c = 6.0e5_f64;
    let slots: Vec<usize> = mesh.active_vertex_slots().collect();
    for v in slots {
        let p = mesh.vertices()[v];
        let x = p.x / sr;
        let y = p.y / sr;
        let z = (p.z / sr).clamp(-1.0, 1.0);
        let one_plus_z = 1.0 + z;
        if one_plus_z <= 1.0e-12 {
            mesh.move_vertex(v, CartesianPoint::new(0.0, 0.0, -sr));
            continue;
        }
        // Stereographic plane point scaled by 1/c, then inverse-projected.
        let sx = x / (one_plus_z * c);
        let sy = y / (one_plus_z * c);
        let s2 = sx * sx + sy * sy;
        let inv = 1.0 / (1.0 + s2);
        let nx = 2.0 * sx * inv;
        let ny = 2.0 * sy * inv;
        let nz = (1.0 - s2) * inv;
        mesh.move_vertex(v, CartesianPoint::new(nx * sr, ny * sr, nz * sr));
    }
    let site = mesh
        .active_vertex_slots()
        .min_by(|&a, &b| {
            let pa = mesh.vertices()[a];
            let pb = mesh.vertices()[b];
            (pa.x * pa.x + pa.y * pa.y)
                .total_cmp(&(pb.x * pb.x + pb.y * pb.y))
                .then_with(|| pb.z.total_cmp(&pa.z))
        })
        .expect("north pole site");
    let before = dual_areas(&mesh)[site];
    assert!(
        before > 1.0e-15 && before < 1.0e-12,
        "expected L17-scale dual area in (1e-15, 1e-12), got {before:.3e}"
    );
    // Demand a target cap slightly below `before` so shrink_deficit_cells must move neighbors.
    let a_base = (before * 0.995) / 0.996;
    let moved = super::hybrid_polish::shrink_deficit_cells(
        &mut mesh,
        &[(site, 0)],
        a_base,
        AngleContractId::DomainQuality38To82V1,
        sr,
    );
    let after = dual_areas(&mesh)[site];
    assert!(
        moved > 0 && after < before,
        "shrink_deficit_cells stalled at L17 scale: moved={moved} before={before:.6e} after={after:.6e}"
    );
}

#[test]
fn isolated_peak_suppression_keeps_unrequired_lowering_separate_from_required_cells() {
    let mesh = MotherGrid::generate(2).unwrap().mesh;
    let n = mesh.active_vertex_slots().count();
    let mut delivered = vec![0usize; n];
    let mut required = vec![0usize; n];
    delivered[0] = 1;
    let geometric = delivered.clone();
    let suppressed = super::suppress_isolated_refined_peaks(&mesh, &mut delivered, &required);
    assert_eq!(suppressed, 1);
    assert_eq!(delivered[0], 0);
    assert_eq!(geometric[0], 1);

    let mut delivered_req = vec![0usize; n];
    delivered_req[0] = 1;
    required[0] = 1;
    let suppressed_req =
        super::suppress_isolated_refined_peaks(&mesh, &mut delivered_req, &required);
    assert_eq!(suppressed_req, 0);
    assert_eq!(delivered_req[0], 1);
}

#[test]
fn multigrid_fallback_reason_is_preserved_when_crystal_also_fails() {
    let raster = spot_raster(72, 36, &[((0.0, 0.0), 600.0, 7)]);
    // Huge contrast (>40x) enters the fallback path when budget is too small
    // for multigrid and dyadic_crystal; both error causes must be surfaced.
    let err = super::density_scvt_certified_mesh(
        8,
        7,
        &raster,
        AngleContractId::DomainQuality38To82V1,
        1000,
        1,
    )
    .err()
    .expect("tiny budget must fail");
    assert!(
        err.contains("multigrid_init") && err.contains("dyadic_crystal fallback"),
        "expected both multigrid and fallback error reasons, got: {err}"
    );
}
