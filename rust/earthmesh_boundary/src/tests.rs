use super::*;

fn vertex(lon: f64, lat: f64) -> BoundaryVertex {
    BoundaryVertex {
        lon_degrees: lon,
        lat_degrees: lat,
        pinned: false,
    }
}

fn square() -> Vec<BoundaryVertex> {
    vec![
        vertex(0.0, 0.0),
        vertex(1.0, 0.0),
        vertex(1.0, 1.0),
        vertex(0.0, 1.0),
    ]
}

/// An island with a lake: the shape the model exists to hold.
#[test]
fn an_outer_loop_with_a_hole_inside_it_validates() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.25, 0.25),
        vertex(0.75, 0.25),
        vertex(0.75, 0.75),
        vertex(0.25, 0.75),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            BoundaryLoop {
                loop_type: LoopType::Outer,
                role: BoundaryRole::HardDomain,
                vertices: vec![0, 1, 2, 3],
                parent: None,
            },
            BoundaryLoop {
                loop_type: LoopType::Hole,
                role: BoundaryRole::HardDomain,
                vertices: vec![4, 5, 6, 7],
                parent: Some(0),
            },
        ],
    };
    model.validate().expect("an island with a lake is legal");
    assert_eq!(model.topology_counts(), (1, 1));
}

/// A hole with nothing to be inside of is not a hole.
#[test]
fn a_hole_without_a_parent_is_refused() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![BoundaryLoop {
            loop_type: LoopType::Hole,
            role: BoundaryRole::HardDomain,
            vertices: vec![0, 1, 2, 3],
            parent: None,
        }],
    };
    let errors = model.validate().expect_err("an orphan hole is not a hole");
    assert!(errors.contains(&BoundaryError::OrphanHole { loop_index: 0 }));
}

/// A ring that visits a vertex twice pinches, and a pinch is what the
/// perimeter walks cannot close.
#[test]
fn a_ring_that_visits_a_vertex_twice_is_refused() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![BoundaryLoop {
            loop_type: LoopType::Outer,
            role: BoundaryRole::HardDomain,
            vertices: vec![0, 1, 2, 1],
            parent: None,
        }],
    };
    let errors = model.validate().expect_err("a pinched ring is not a ring");
    assert!(errors.contains(&BoundaryError::RepeatedVertex {
        loop_index: 0,
        vertex: 1
    }));
}

/// Fewer than three vertices encloses nothing.
#[test]
fn a_ring_of_two_vertices_is_refused() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![BoundaryLoop {
            loop_type: LoopType::Outer,
            role: BoundaryRole::HardDomain,
            vertices: vec![0, 1],
            parent: None,
        }],
    };
    let errors = model.validate().expect_err("two points enclose nothing");
    assert!(errors.contains(&BoundaryError::DegenerateLoop {
        loop_index: 0,
        vertices: 2
    }));
}

/// Every error is reported, not only the first.
#[test]
fn validation_reports_every_fault_it_finds() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![
            BoundaryLoop {
                loop_type: LoopType::Outer,
                role: BoundaryRole::HardDomain,
                vertices: vec![0, 1],
                parent: Some(1),
            },
            BoundaryLoop {
                loop_type: LoopType::Hole,
                role: BoundaryRole::HardDomain,
                vertices: vec![0, 1, 99],
                parent: None,
            },
        ],
    };
    let errors = model.validate().expect_err("this model has several faults");
    assert!(
        errors.len() >= 4,
        "a caller fixing this should see all of it at once: {errors:?}"
    );
}

/// The roles differ in what they permit, and the difference is the point.
#[test]
fn only_a_guide_may_be_flipped_away_and_only_hard_curves_block_the_mesh() {
    assert!(BoundaryRole::RefinementGuide.permits_edge_flip());
    assert!(!BoundaryRole::HardDomain.permits_edge_flip());
    assert!(!BoundaryRole::EmbeddedFeature.permits_edge_flip());

    assert!(BoundaryRole::HardDomain.is_impassable());
    assert!(BoundaryRole::PeriodicSeam.is_impassable());
    assert!(
        !BoundaryRole::MaterialInterface.is_impassable(),
        "cells live on both sides of an interface"
    );
}

#[test]
fn containment_rejects_nonphysical_query_coordinates() {
    let points = square();
    let model = SphericalBoundaryModel {
        vertices: points.clone(),
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    for query in [
        (f64::NAN, 0.5),
        (0.5, f64::INFINITY),
        (0.5, -90.1),
        (0.5, 90.1),
    ] {
        assert!(!model.contains(query.0, query.1));
        assert!(!spherical_ring_contains_minor(
            &points,
            query.0,
            query.1,
            |point| (point.lon_degrees, point.lat_degrees),
        ));
    }
}

fn ring(loop_type: LoopType, vertices: Vec<usize>, parent: Option<usize>) -> BoundaryLoop {
    BoundaryLoop {
        loop_type,
        role: BoundaryRole::HardDomain,
        vertices,
        parent,
    }
}

/// The island-with-a-lake case, asked the question it exists to answer.
///
/// Three places, three different answers: the sea outside the island, the land
/// between coast and lake shore, and the lake itself. A model that joined the
/// hole to the outer ring by a cut would have to call the lake land or the
/// island sea; keeping the hole as its own loop is what makes all three
/// answerable.
#[test]
fn a_lake_inside_an_island_is_outside_the_domain() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.25, 0.25),
        vertex(0.75, 0.25),
        vertex(0.75, 0.75),
        vertex(0.25, 0.75),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };
    model.validate().expect("valid");

    assert!(!model.contains(2.0, 2.0), "the sea outside the island");
    assert!(
        model.contains(0.1, 0.5),
        "land between coast and lake shore"
    );
    assert!(!model.contains(0.5, 0.5), "the lake");
}

/// A coastline that crosses the dateline is inside-out to a planar ray cast.
///
/// This is the case a longitude-interval test gets wrong and the reason the
/// winding is summed on the sphere: the ring below spans 170 east to 170 west,
/// which as plain numbers looks like almost the whole globe rather than a
/// twenty-degree strip.
#[test]
fn a_ring_across_the_dateline_still_knows_its_inside() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(170.0, -10.0),
            vertex(-170.0, -10.0),
            vertex(-170.0, 10.0),
            vertex(170.0, 10.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    model.validate().expect("valid");

    assert!(model.contains(180.0, 0.0), "the middle of the strip");
    assert!(model.contains(-179.0, 5.0), "east of the seam");
    assert!(model.contains(179.0, -5.0), "west of the seam");
    assert!(!model.contains(0.0, 0.0), "the far side of the globe");
    assert!(!model.contains(160.0, 0.0), "just outside the western edge");
}

#[test]
fn polygon_overlap_does_not_depend_on_the_centroid() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    let triangle = [(-1.0, 0.4), (-1.0, 0.6), (0.1, 0.5)];
    let centroid = (
        triangle.iter().map(|point| point.0).sum::<f64>() / 3.0,
        triangle.iter().map(|point| point.1).sum::<f64>() / 3.0,
    );

    assert!(!model.contains(centroid.0, centroid.1));
    assert!(model.overlaps_polygon(&triangle));
}

#[test]
fn polygon_overlap_requires_positive_area() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    model.validate().expect("valid");

    assert!(!model.overlaps_polygon(&[(0.5, 0.2), (0.5, 0.5), (0.5, 0.8)]));
    assert!(!model.overlaps_polygon(&[(-0.2, -0.2), (0.0, 0.0), (-0.2, 0.2)]));
    assert!(!model.overlaps_polygon(&[(0.2, -0.2), (0.8, -0.2), (0.5, 0.0)]));
}

#[test]
fn polygon_inside_a_hole_does_not_overlap_the_target() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.25, 0.25),
        vertex(0.75, 0.25),
        vertex(0.75, 0.75),
        vertex(0.25, 0.75),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };

    assert!(!model.overlaps_polygon(&[(0.4, 0.4), (0.6, 0.4), (0.5, 0.6)]));
    assert!(model.overlaps_polygon(&[(0.1, 0.4), (0.4, 0.4), (0.1, 0.6)]));
}

#[test]
fn polygon_overlap_reports_a_contained_hole_boundary() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.4, 0.4),
        vertex(0.6, 0.4),
        vertex(0.6, 0.6),
        vertex(0.4, 0.6),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };
    model.validate().expect("valid");

    let overlap = model
        .polygon_overlap(&[(0.2, 0.2), (0.8, 0.2), (0.5, 0.8)])
        .unwrap();
    assert!(overlap.positive_area);
    assert!(overlap.intersects_boundary);
}

#[test]
fn polygon_overlap_handles_multipart_dateline_and_poles() {
    let mut vertices = square();
    vertices.extend([
        vertex(10.0, 0.0),
        vertex(11.0, 0.0),
        vertex(11.0, 1.0),
        vertex(10.0, 1.0),
    ]);
    let multipart = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Outer, vec![4, 5, 6, 7], None),
        ],
    };
    multipart.validate().expect("valid multipart region");
    assert!(multipart.overlaps_polygon(&[(10.2, 0.2), (10.8, 0.2), (10.5, 0.8)]));

    let dateline = SphericalBoundaryModel {
        vertices: vec![
            vertex(170.0, -10.0),
            vertex(-170.0, -10.0),
            vertex(-170.0, 10.0),
            vertex(170.0, 10.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    dateline.validate().expect("valid dateline region");
    assert!(dateline.overlaps_polygon(&[(169.0, -1.0), (169.0, 1.0), (171.0, 0.0)]));
    assert!(!dateline.overlaps_polygon(&[(-1.0, -1.0), (1.0, -1.0), (0.0, 1.0)]));

    let polar = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 80.0),
            vertex(90.0, 80.0),
            vertex(180.0, 80.0),
            vertex(-90.0, 80.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    polar.validate().expect("valid polar region");
    assert!(polar.overlaps_polygon(&[(0.0, 79.0), (20.0, 82.0), (-20.0, 82.0)]));
    assert!(!polar.overlaps_polygon(&[(0.0, 69.0), (20.0, 72.0), (-20.0, 72.0)]));
}

#[test]
fn distance_to_boundary_uses_minor_great_circle_segments() {
    let model = SphericalBoundaryModel {
        vertices: square(),
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    model.validate().expect("valid");

    assert!(model
        .distance_to_boundary_radians(0.0, 0.0)
        .is_some_and(|distance| distance <= 1.0e-12));
    let outside = model
        .distance_to_boundary_radians(2.0, 0.5)
        .expect("distance");
    assert!(
        (outside.to_degrees() - 1.0).abs() < 0.01,
        "nearest point is on the one-degree east edge, got {} degrees",
        outside.to_degrees()
    );
}

/// A ring around the pole encloses the pole, which a latitude test denies.
#[test]
fn a_ring_around_the_pole_contains_it() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 80.0),
            vertex(90.0, 80.0),
            vertex(180.0, 80.0),
            vertex(-90.0, 80.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    model.validate().expect("valid");

    assert!(model.contains(0.0, 89.9), "the pole cap is inside");
    assert!(
        model.contains(137.0, 85.0),
        "and so is any longitude above 80"
    );
    assert!(!model.contains(0.0, 70.0), "below the ring is outside");
}

/// Every ring contributes its edges, and the last one closes it.
#[test]
fn segments_close_each_ring() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.25, 0.25),
        vertex(0.75, 0.25),
        vertex(0.75, 0.75),
        vertex(0.25, 0.75),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };

    let segments = model.segments();
    assert_eq!(segments.len(), 8, "four edges per ring: {segments:?}");
    assert!(segments.contains(&(3, 0)), "the outer ring closes");
    assert!(segments.contains(&(7, 4)), "and so does the hole");
}

/// The unit vector of a lon/lat point, written out rather than borrowed.
///
/// `earthmesh_mesh` has one, and this crate deliberately does not depend on it
/// -- the layout doc puts the two side by side, both feeding `refine`. Six
/// lines here is the price of that, and it also means the yardstick below is
/// independent of the code it is checking.
fn unit(lon_degrees: f64, lat_degrees: f64) -> [f64; 3] {
    let (lon, lat) = (lon_degrees.to_radians(), lat_degrees.to_radians());
    [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
}

/// `(a x b) . c > 0` exactly when a, b, c wind counter-clockwise seen from
/// outside the sphere. The textbook right-hand rule, and nothing this crate
/// computes goes into it.
fn winds_counter_clockwise(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> bool {
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    cross[0] * c[0] + cross[1] * c[1] + cross[2] * c[2] > 0.0
}

/// `contains` reads the direction the right-hand rule defines, not some other one.
///
/// Everything else about orientation in this crate was checked as a
/// *composition*: build a model, ask whether a lake is outside it, and the
/// answer came out right. That leaves the possibility that the winding's
/// handedness and the sign of whatever orients the ring are both wrong and
/// cancel -- the pair works and either half alone misleads the next caller.
///
/// So this pins the half that lives here against an outside yardstick. A
/// triangle the right-hand rule calls counter-clockwise must contain its own
/// centroid, and reversed it must not.
#[test]
fn the_winding_convention_is_the_right_hand_rule() {
    let corners = [(0.0, 0.0), (10.0, 0.0), (5.0, 8.0)];
    let [a, b, c] = corners.map(|(lon, lat)| unit(lon, lat));
    assert!(
        winds_counter_clockwise(a, b, c),
        "the fixture itself must be counter-clockwise, or this proves nothing"
    );
    assert!(
        !winds_counter_clockwise(c, b, a),
        "and its reverse must not be"
    );

    let vertices: Vec<BoundaryVertex> =
        corners.iter().map(|&(lon, lat)| vertex(lon, lat)).collect();
    let model = |order: Vec<usize>| SphericalBoundaryModel {
        vertices: vertices.clone(),
        loops: vec![BoundaryLoop {
            loop_type: LoopType::Outer,
            role: BoundaryRole::HardDomain,
            vertices: order,
            parent: None,
        }],
    };
    // Inside the triangle by construction: a point near its centroid.
    let (inside_lon, inside_lat) = (5.0, 2.5);

    assert!(
        model(vec![0, 1, 2]).contains(inside_lon, inside_lat),
        "a counter-clockwise ring encloses what is on its left"
    );
    assert!(
        !model(vec![2, 1, 0]).contains(inside_lon, inside_lat),
        "and the same ring reversed encloses the rest of the sphere instead"
    );
}

/// `enclosing` supplies the orientation the ring itself cannot carry.
///
/// This is what `closed_rings` hands off to. Given the same vertices either way
/// round and a point the loop must contain, both come back oriented the same --
/// which is the property the caller wanted and the ring alone could never give.
#[test]
fn enclosing_orients_a_ring_whichever_way_it_arrives() {
    let vertices = square();
    let inside = (0.5, 0.5);

    let forward = BoundaryLoop::enclosing(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![0, 1, 2, 3],
        None,
        &vertices,
        inside,
    )
    .expect("a square encloses its middle");
    let backward = BoundaryLoop::enclosing(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![3, 2, 1, 0],
        None,
        &vertices,
        inside,
    )
    .expect("and so does the same square reversed");

    assert_eq!(
        forward.vertices(),
        backward.vertices(),
        "the same loop either way in"
    );
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![forward],
    };
    assert!(model.contains(inside.0, inside.1));
    assert!(!model.contains(40.0, 40.0), "and not the far side");
}

/// A point on the ring orients nothing, so the loop is refused.
///
/// Both directions "contain" a vertex of the ring -- the winding is undefined
/// there -- so there is no answer to give, and inventing one would pick a side
/// the caller never chose.
#[test]
fn enclosing_refuses_a_point_that_lies_on_the_ring() {
    let vertices = square();
    assert!(BoundaryLoop::enclosing(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![0, 1, 2, 3],
        None,
        &vertices,
        (0.0, 0.0),
    )
    .is_none());
}

/// A ring of fewer than three vertices encloses nothing, whatever the point.
#[test]
fn enclosing_refuses_a_degenerate_ring() {
    let vertices = square();
    assert!(BoundaryLoop::enclosing(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![0, 1],
        None,
        &vertices,
        (0.5, 0.5),
    )
    .is_none());
}

/// This crate's signed area is positive on a right-hand-rule ring.
///
/// Pinned against `(a x b) . c > 0` and not against the other area function in
/// the workspace, because the two disagree: `earthmesh_mesh`'s is negative
/// where this one is positive. Checking them against each other would make
/// either one's convention depend on the other staying put.
#[test]
fn the_area_sign_matches_the_winding_sign_here() {
    let corners = [(0.0_f64, 0.0_f64), (10.0, 0.0), (5.0, 8.0)];
    let [a, b, c] = corners.map(|(lon, lat)| unit(lon, lat));
    assert!(winds_counter_clockwise(a, b, c), "fixture");

    let vertices: Vec<BoundaryVertex> =
        corners.iter().map(|&(lon, lat)| vertex(lon, lat)).collect();
    let forward = signed_area_on_unit_sphere(&[0, 1, 2], &vertices).expect("area");
    let backward = signed_area_on_unit_sphere(&[2, 1, 0], &vertices).expect("area");

    assert!(
        forward > 0.0,
        "counter-clockwise is positive here: {forward}"
    );
    assert!(backward < 0.0, "and its reverse negative: {backward}");
    assert!((forward + backward).abs() < 1.0e-12, "same magnitude");
}

/// `bounding_smaller_side` picks the island, not the ocean around it.
///
/// The constructor a ring walked off a mesh reaches for. Both ways in must give
/// the same loop, and it must be the one that contains the small patch rather
/// than the rest of the globe -- which is what makes a lake inside it nest.
#[test]
fn bounding_smaller_side_picks_the_island_either_way_in() {
    let vertices = square();
    let build = |order: Vec<usize>| {
        BoundaryLoop::bounding_smaller_side(
            LoopType::Outer,
            BoundaryRole::HardDomain,
            order,
            None,
            &vertices,
        )
        .expect("a square has a smaller side")
    };
    let forward = build(vec![0, 1, 2, 3]);
    let backward = build(vec![3, 2, 1, 0]);
    assert_eq!(forward.vertices(), backward.vertices());

    let model = SphericalBoundaryModel {
        vertices: vertices.clone(),
        loops: vec![forward],
    };
    assert!(model.contains(0.5, 0.5), "the square's own middle");
    assert!(
        !model.contains(120.0, -40.0),
        "and not the far side of the globe"
    );
}

#[test]
fn smaller_side_selection_handles_a_ring_whose_left_side_exceeds_a_hemisphere() {
    let points = [(0.0, -10.0), (90.0, -10.0), (180.0, -10.0), (-90.0, -10.0)];
    let vertices = points
        .iter()
        .map(|&(lon, lat)| vertex(lon, lat))
        .collect::<Vec<_>>();
    let boundary = BoundaryLoop::bounding_smaller_side(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![0, 1, 2, 3],
        None,
        &vertices,
    )
    .expect("non-degenerate ring");
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![boundary],
    };

    assert!(model.contains(0.0, -90.0));
    assert!(!model.contains(0.0, 90.0));
    assert!(spherical_ring_contains_minor(
        &points,
        0.0,
        -90.0,
        |point| *point
    ));
    assert!(!spherical_ring_contains_minor(
        &points,
        0.0,
        90.0,
        |point| *point
    ));
}

#[test]
fn spherical_ring_does_not_treat_a_vertex_antipode_as_inside() {
    let points = [(0.0, 0.0), (10.0, 0.0), (5.0, 8.0)];

    assert!(spherical_ring_contains_minor(&points, 0.0, 0.0, |point| {
        *point
    }));
    assert!(!spherical_ring_contains_minor(
        &points,
        180.0,
        0.0,
        |point| *point
    ));

    let vertices = points
        .iter()
        .map(|&(lon, lat)| vertex(lon, lat))
        .collect::<Vec<_>>();
    let boundary = BoundaryLoop::bounding_smaller_side(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![0, 1, 2],
        None,
        &vertices,
    )
    .expect("non-degenerate ring");
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![boundary],
    };
    assert!(model.contains(0.0, 0.0));
    assert!(!model.contains(180.0, 0.0));
}

/// It agrees with `enclosing` where both apply.
///
/// Two constructors that answer the same question differently would be worse
/// than one: a caller picking by which name reads better would get a different
/// boundary. Where the caller has an interior point *and* the region is the
/// smaller side, both must produce the same loop.
#[test]
fn the_two_orienting_constructors_agree_where_both_apply() {
    let vertices = square();
    let by_area = BoundaryLoop::bounding_smaller_side(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![3, 2, 1, 0],
        None,
        &vertices,
    )
    .expect("area");
    let by_point = BoundaryLoop::enclosing(
        LoopType::Outer,
        BoundaryRole::HardDomain,
        vec![3, 2, 1, 0],
        None,
        &vertices,
        (0.5, 0.5),
    )
    .expect("point");
    assert_eq!(by_area.vertices(), by_point.vertices());
}

fn wavy_global_ring_vertices() -> Vec<BoundaryVertex> {
    (0..240)
        .map(|index| {
            let lon = -180.0 + 1.5 * index as f64;
            let phase = 2.0 * std::f64::consts::PI * index as f64 / 240.0;
            vertex(lon, -30.0 + 40.0 * (2.0 * phase).sin())
        })
        .collect()
}

fn rotated_indices(count: usize, start: usize) -> Vec<usize> {
    (0..count).map(|offset| (start + offset) % count).collect()
}

#[test]
fn spherical_area_is_independent_of_fan_start_vertex() {
    let vertices = wavy_global_ring_vertices();
    let baseline =
        signed_area_on_unit_sphere(&rotated_indices(vertices.len(), 0), &vertices).expect("area");

    for start in 1..vertices.len() {
        let area = signed_area_on_unit_sphere(&rotated_indices(vertices.len(), start), &vertices)
            .unwrap_or_else(|| panic!("area for start {start}"));
        assert!(
            (area - baseline).abs() < 1.0e-10,
            "same ring changed signed area when fan started at {start}: {baseline} vs {area}"
        );
    }
}

#[test]
fn smaller_side_orientation_is_independent_of_fan_start_vertex() {
    let vertices = wavy_global_ring_vertices();

    for start in 0..vertices.len() {
        let boundary = BoundaryLoop::bounding_smaller_side(
            LoopType::Outer,
            BoundaryRole::HardDomain,
            rotated_indices(vertices.len(), start),
            None,
            &vertices,
        )
        .unwrap_or_else(|| panic!("boundary for start {start}"));
        let model = SphericalBoundaryModel {
            vertices: vertices.clone(),
            loops: vec![boundary],
        };

        assert!(model.contains(0.0, -80.0), "south cap, start {start}");
        assert!(!model.contains(0.0, 80.0), "north side, start {start}");
    }
}

#[test]
fn hole_orientation_uses_the_normalized_area_sign() {
    let vertices = wavy_global_ring_vertices();

    for start in [0, 54, 120, 186, 239] {
        let hole = BoundaryLoop::bounding_smaller_side(
            LoopType::Hole,
            BoundaryRole::HardDomain,
            rotated_indices(vertices.len(), start),
            Some(0),
            &vertices,
        )
        .unwrap_or_else(|| panic!("hole for start {start}"));
        let area = signed_area_on_unit_sphere(hole.vertices(), &vertices)
            .unwrap_or_else(|| panic!("hole area for start {start}"));

        assert!(
            area > 0.0,
            "holes describe their finite void, start {start}: {area}"
        );
    }
}

#[test]
fn validation_refuses_non_finite_and_out_of_range_vertices() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 0.0),
            vertex(f64::NAN, 0.0),
            vertex(0.0, f64::INFINITY),
            vertex(0.0, 91.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2], None)],
    };
    let errors = model
        .validate()
        .expect_err("bad coordinates must not validate");
    assert!(errors.iter().any(|error| matches!(
        error,
        BoundaryError::InvalidVertexCoordinate { vertex: 1, .. }
    )));
    assert!(errors.iter().any(|error| matches!(
        error,
        BoundaryError::InvalidVertexCoordinate { vertex: 2, .. }
    )));
    assert!(errors.iter().any(|error| matches!(
        error,
        BoundaryError::InvalidVertexCoordinate { vertex: 3, .. }
    )));
}

#[test]
fn validation_refuses_a_hole_outside_its_parent() {
    let mut vertices = square();
    vertices.extend([vertex(2.0, 2.0), vertex(3.0, 2.0), vertex(2.5, 3.0)]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a hole outside its island is invalid");
    assert!(errors.contains(&BoundaryError::HoleOutsideParent {
        loop_index: 1,
        parent: 0,
        vertex: 4,
    }));
}

#[test]
fn validation_refuses_a_hole_that_crosses_its_parent() {
    let mut vertices = square();
    vertices.extend([vertex(0.5, 0.5), vertex(1.5, 0.5), vertex(0.5, 0.8)]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a hole crossing its parent boundary is invalid");
    assert!(errors.contains(&BoundaryError::HoleIntersectsParent {
        loop_index: 1,
        parent: 0,
    }));
}

#[test]
fn validation_accepts_a_hole_inside_a_dateline_parent() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(170.0, -10.0),
            vertex(-170.0, -10.0),
            vertex(-170.0, 10.0),
            vertex(170.0, 10.0),
            vertex(178.0, -2.0),
            vertex(-178.0, -2.0),
            vertex(-178.0, 2.0),
            vertex(178.0, 2.0),
        ],
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };
    model
        .validate()
        .expect("spherical containment should handle the dateline");
}

#[test]
fn validation_accepts_finite_longitudes_outside_canonical_range() {
    let model = SphericalBoundaryModel {
        vertices: vec![vertex(190.0, 0.0), vertex(191.0, 0.0), vertex(190.5, 1.0)],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2], None)],
    };
    model
        .validate()
        .expect("finite longitudes are valid spherical coordinates");
}

#[test]
fn validation_refuses_a_self_intersecting_ring() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 0.0),
            vertex(1.0, 1.0),
            vertex(0.0, 1.0),
            vertex(1.0, 0.0),
        ],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2, 3], None)],
    };
    let errors = model.validate().expect_err("bow-tie rings are invalid");
    assert!(errors.contains(&BoundaryError::RingSelfIntersection {
        loop_index: 0,
        first_edge: 0,
        second_edge: 2,
    }));
}

#[test]
fn validation_refuses_a_reversed_hole() {
    let mut vertices = square();
    vertices.extend([
        vertex(0.25, 0.25),
        vertex(0.75, 0.25),
        vertex(0.75, 0.75),
        vertex(0.25, 0.75),
    ]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![7, 6, 5, 4], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a hole must describe the finite void, not the complement");
    assert!(errors.contains(&BoundaryError::HoleWrongOrientation { loop_index: 1 }));
}

#[test]
fn validation_refuses_a_hole_touching_parent_edge() {
    let mut vertices = square();
    vertices.extend([vertex(0.25, 0.0), vertex(0.75, 0.25), vertex(0.25, 0.5)]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a hole may not touch the parent edge");
    assert!(errors.contains(&BoundaryError::HoleIntersectsParent {
        loop_index: 1,
        parent: 0,
    }));
}

#[test]
fn validation_refuses_a_hole_touching_parent_vertex() {
    let mut vertices = square();
    vertices.extend([vertex(0.0, 0.0), vertex(0.4, 0.2), vertex(0.2, 0.4)]);
    let model = SphericalBoundaryModel {
        vertices,
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a hole may not touch the parent vertex");
    assert!(errors.contains(&BoundaryError::HoleIntersectsParent {
        loop_index: 1,
        parent: 0,
    }));
}

#[test]
fn validation_accepts_a_polar_hole_inside_a_polar_parent() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 80.0),
            vertex(90.0, 80.0),
            vertex(180.0, 80.0),
            vertex(-90.0, 80.0),
            vertex(0.0, 85.0),
            vertex(90.0, 85.0),
            vertex(180.0, 85.0),
            vertex(-90.0, 85.0),
        ],
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
        ],
    };
    model
        .validate()
        .expect("spherical validation should handle polar nesting");
}

#[test]
fn validation_refuses_consecutive_endpoints_that_are_the_same_point() {
    let model = SphericalBoundaryModel {
        vertices: vec![vertex(-180.0, 0.0), vertex(180.0, 0.0), vertex(179.0, 1.0)],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2], None)],
    };
    let errors = model
        .validate()
        .expect_err("different ids and wrapped longitudes can still be one point");
    assert!(errors.contains(&BoundaryError::CoincidentEdgeEndpoints {
        loop_index: 0,
        edge: 0,
        from: 0,
        to: 1,
    }));
}

#[test]
fn validation_refuses_antipodal_edge_endpoints() {
    let model = SphericalBoundaryModel {
        vertices: vec![vertex(0.0, 0.0), vertex(180.0, 0.0), vertex(90.0, 10.0)],
        loops: vec![ring(LoopType::Outer, vec![0, 1, 2], None)],
    };
    let errors = model
        .validate()
        .expect_err("an antipodal edge has no unique minor great-circle arc");
    assert!(errors.contains(&BoundaryError::AntipodalEdgeEndpoints {
        loop_index: 0,
        edge: 0,
        from: 0,
        to: 1,
    }));
}

#[test]
fn validation_refuses_sibling_holes_that_touch_or_overlap() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 0.0),
            vertex(10.0, 0.0),
            vertex(10.0, 10.0),
            vertex(0.0, 10.0),
            vertex(1.0, 1.0),
            vertex(4.0, 1.0),
            vertex(4.0, 4.0),
            vertex(1.0, 4.0),
            vertex(4.0, 2.0),
            vertex(7.0, 2.0),
            vertex(7.0, 5.0),
            vertex(4.0, 5.0),
        ],
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
            ring(LoopType::Hole, vec![8, 9, 10, 11], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("sibling holes may not touch or overlap");
    assert!(errors.contains(&BoundaryError::SiblingHolesIntersect {
        parent: 0,
        first_loop: 1,
        second_loop: 2,
    }));
}

#[test]
fn validation_refuses_sibling_holes_that_nest() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(0.0, 0.0),
            vertex(10.0, 0.0),
            vertex(10.0, 10.0),
            vertex(0.0, 10.0),
            vertex(1.0, 1.0),
            vertex(5.0, 1.0),
            vertex(5.0, 5.0),
            vertex(1.0, 5.0),
            vertex(2.0, 2.0),
            vertex(3.0, 2.0),
            vertex(3.0, 3.0),
            vertex(2.0, 3.0),
        ],
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
            ring(LoopType::Hole, vec![8, 9, 10, 11], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("a nested hole needs an outer island, not another hole");
    assert!(errors.contains(&BoundaryError::SiblingHoleNested {
        parent: 0,
        outer_loop: 1,
        inner_loop: 2,
    }));
}

#[test]
fn sibling_hole_validation_is_dateline_safe_and_keeps_finite_longitudes() {
    let model = SphericalBoundaryModel {
        vertices: vec![
            vertex(170.0, -10.0),
            vertex(190.0, -10.0),
            vertex(190.0, 10.0),
            vertex(170.0, 10.0),
            vertex(175.0, -5.0),
            vertex(185.0, -5.0),
            vertex(185.0, 5.0),
            vertex(175.0, 5.0),
            vertex(178.0, -2.0),
            vertex(182.0, -2.0),
            vertex(182.0, 2.0),
            vertex(178.0, 2.0),
        ],
        loops: vec![
            ring(LoopType::Outer, vec![0, 1, 2, 3], None),
            ring(LoopType::Hole, vec![4, 5, 6, 7], Some(0)),
            ring(LoopType::Hole, vec![8, 9, 10, 11], Some(0)),
        ],
    };
    let errors = model
        .validate()
        .expect_err("dateline wrapping must not hide nested sibling holes");
    assert!(errors.contains(&BoundaryError::SiblingHoleNested {
        parent: 0,
        outer_loop: 1,
        inner_loop: 2,
    }));
}

/// The every-pair scans the sweep replaced, kept as its oracle.
fn every_pair_self_intersection(units: &[[f64; 3]]) -> Option<(usize, usize)> {
    let count = units.len();
    for first in 0..count {
        for second in first + 1..count {
            if first + 1 == second || (first == 0 && second + 1 == count) {
                continue;
            }
            if spherical_segments_intersect(
                units[first],
                units[(first + 1) % count],
                units[second],
                units[(second + 1) % count],
            ) {
                return Some((first, second));
            }
        }
    }
    None
}

#[test]
fn swept_ring_checks_answer_as_every_pair_does() {
    let mut seed = 99u64;
    let mut next = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut crossing = 0;
    let mut touching = 0;
    for case in 0..50 {
        let n = 12 + case * 5;
        let jitter = if case % 2 == 0 { 0.2 } else { 2.5 };
        let star = |centre: f64, next: &mut dyn FnMut() -> f64| -> Vec<BoundaryVertex> {
            (0..n)
                .map(|k| {
                    let t = (k as f64 + jitter * (next() - 0.5) * 2.0) / n as f64
                        * std::f64::consts::TAU;
                    let r = 2.0 + 0.2 * (next() - 0.5);
                    vertex(centre + r * t.cos(), 20.0 + r * t.sin())
                })
                .collect()
        };
        let mut vertices = star(100.0, &mut next);
        // A second ring whose centre wanders from well apart to overlapping.
        vertices.extend(star(100.0 + 5.0 - case as f64 * 0.1, &mut next));
        let model = SphericalBoundaryModel {
            vertices,
            loops: vec![
                ring(LoopType::Outer, (0..n).collect(), None),
                ring(LoopType::Outer, (n..2 * n).collect(), None),
            ],
        };
        let units = model.ring_units(&model.loops[0]);
        let expected = every_pair_self_intersection(&units);
        crossing += usize::from(expected.is_some());
        assert_eq!(
            model.ring_self_intersection(&model.loops[0]),
            expected,
            "case {case}"
        );
        let other = model.ring_units(&model.loops[1]);
        let expected = (0..n).any(|a| {
            (0..n).any(|b| {
                spherical_segments_intersect(
                    units[a],
                    units[(a + 1) % n],
                    other[b],
                    other[(b + 1) % n],
                )
            })
        });
        touching += usize::from(expected);
        assert_eq!(
            model.rings_intersect(&model.loops[0], &model.loops[1]),
            expected,
            "case {case}"
        );
    }
    assert!(crossing > 5 && crossing < 45, "{crossing}");
    assert!(touching > 5 && touching < 45, "{touching}");
}

#[test]
fn a_prepared_minor_ring_answers_as_the_ring_does() {
    let star = |lon: f64, lat: f64, radius: f64, n: usize| -> Vec<(f64, f64)> {
        (0..n)
            .map(|k| {
                let t = k as f64 / n as f64 * std::f64::consts::TAU;
                let r = radius * (0.55 + 0.45 * (5.0 * t).sin().abs());
                (
                    lon + r * t.cos() / lat.to_radians().cos(),
                    lat + r * t.sin(),
                )
            })
            .collect()
    };
    let mut wide = star(30.0, 0.0, 80.0, 50);
    wide.reverse();
    let rings = [
        star(100.0, 40.0, 4.0, 400),
        star(179.0, -20.0, 6.0, 90),
        star(0.0, 80.0, 7.0, 60),
        wide,
    ];
    for (index, ring) in rings.iter().enumerate() {
        let prepared = PreparedMinorRing::new(ring, |&p| p);
        let exact = |lon: f64, lat: f64| spherical_ring_contains_minor(ring, lon, lat, |&p| p);
        let mut inside = 0;
        for i in 0..360 {
            for j in 0..181 {
                let (lon, lat) = (-180.0 + i as f64 + 0.37, -90.0 + j as f64);
                let expected = exact(lon, lat);
                assert_eq!(
                    prepared.contains(lon, lat),
                    expected,
                    "ring {index} {lon} {lat}"
                );
                inside += usize::from(expected);
            }
        }
        assert!(inside > 0, "ring {index}");
        if index == 0 {
            for i in 0..240 {
                for j in 0..180 {
                    let (lon, lat) = (91.003 + i as f64 * 0.075, 35.501 + j as f64 * 0.05);
                    assert_eq!(prepared.contains(lon, lat), exact(lon, lat), "{lon} {lat}");
                }
            }
        }
        for &(lon, lat) in ring {
            assert_eq!(prepared.contains(lon, lat), exact(lon, lat));
        }
    }
}

#[test]
fn points_on_boundary_edge_interior_are_contained_independent_of_winding_and_refused_by_enclosing()
{
    let ccw_coords = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    let mut cw_coords = ccw_coords.to_vec();
    cw_coords.reverse();

    assert!(spherical_ring_contains_minor(&ccw_coords, 5.0, 0.0, |&p| p));
    assert!(spherical_ring_contains_minor(&cw_coords, 5.0, 0.0, |&p| p));

    let ccw_prepared = PreparedMinorRing::new(&ccw_coords, |&p| p);
    let cw_prepared = PreparedMinorRing::new(&cw_coords, |&p| p);
    assert!(ccw_prepared.contains(5.0, 0.0));
    assert!(cw_prepared.contains(5.0, 0.0));

    let vertices = ccw_coords
        .iter()
        .map(|&(lon, lat)| vertex(lon, lat))
        .collect::<Vec<_>>();
    assert!(
        BoundaryLoop::enclosing(
            LoopType::Outer,
            BoundaryRole::HardDomain,
            vec![0, 1, 2, 3],
            None,
            &vertices,
            (5.0, 0.0),
        )
        .is_none(),
        "an edge midpoint must not be accepted as an interior point by BoundaryLoop::enclosing"
    );
}
