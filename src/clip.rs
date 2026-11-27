use super::geom::{Face, Geom, Plane};
use super::settings;
use crate::geom::PolygonExtensions;
use anyhow::Result;
use geo::orient::{Direction, Orient};
use geo::{Area, BooleanOps, BoundingRect, InteriorPoint, Simplify};
use geo_types::{LineString, MultiPolygon, Polygon, Rect};

use log::trace;
use nalgebra::{Matrix4, Point3, Vector3};
use std::cmp::Ordering;
use std::fmt;

#[cfg(test)]
mod tests {

    use geo::polygon;
    use geo::{CoordsIter, MultiPolygon, Simplify};

    use super::*;
    use crate::settings::DEFAULT_PARTICLE_REFR_INDEX;
    use nalgebra::Complex;
    const AREA_THRESHOLD: f32 = 0.01;

    /// Test geometries don't care about refractive index — broadcast a default.
    fn ri() -> Vec<Complex<f32>> {
        vec![DEFAULT_PARTICLE_REFR_INDEX]
    }

    /// Helper to verify vertices match expected values in cyclic order.
    /// Finds the first expected vertex in `actual`, then checks that subsequent
    /// vertices match in order (wrapping around). Also checks reverse order
    /// in case winding direction differs.
    fn assert_vertices_match_cyclic(
        actual: &[Point3<f32>],
        expected: &[(f32, f32)],
        expected_z: f32,
        tolerance: f32,
    ) {
        assert_eq!(
            actual.len(),
            expected.len(),
            "Vertex count mismatch: got {}, expected {}",
            actual.len(),
            expected.len()
        );

        // Find starting index in actual that matches expected[0]
        let start_idx = actual.iter().position(|v| {
            (v.x - expected[0].0).abs() < tolerance && (v.y - expected[0].1).abs() < tolerance
        });

        let start_idx = match start_idx {
            Some(idx) => idx,
            None => {
                // Try finding any expected vertex as start
                let mut found_start = None;
                for (ei, (ex, ey)) in expected.iter().enumerate() {
                    if let Some(ai) = actual
                        .iter()
                        .position(|v| (v.x - ex).abs() < tolerance && (v.y - ey).abs() < tolerance)
                    {
                        found_start = Some((ai, ei));
                        break;
                    }
                }
                match found_start {
                    Some((_ai, ei)) => {
                        // Rotate expected to start from ei
                        let rotated: Vec<_> = expected
                            .iter()
                            .cycle()
                            .skip(ei)
                            .take(expected.len())
                            .cloned()
                            .collect();
                        return assert_vertices_match_cyclic(actual, &rotated, expected_z, tolerance);
                    }
                    None => panic!(
                        "Could not find any expected vertex in actual vertices.\nExpected: {:?}\nActual: {:?}",
                        expected,
                        actual.iter().map(|v| (v.x, v.y)).collect::<Vec<_>>()
                    ),
                }
            }
        };

        // Try forward order
        let forward_match = expected.iter().enumerate().all(|(i, (ex, ey))| {
            let v = &actual[(start_idx + i) % actual.len()];
            (v.x - ex).abs() < tolerance && (v.y - ey).abs() < tolerance
        });

        // Try reverse order (different winding)
        let reverse_match = expected.iter().enumerate().all(|(i, (ex, ey))| {
            let idx = (start_idx + actual.len() - i) % actual.len();
            let v = &actual[idx];
            (v.x - ex).abs() < tolerance && (v.y - ey).abs() < tolerance
        });

        assert!(
            forward_match || reverse_match,
            "Vertices do not match in cyclic order (forward or reverse).\nExpected: {:?}\nActual: {:?}",
            expected,
            actual.iter().map(|v| (v.x, v.y)).collect::<Vec<_>>()
        );

        // Check z coordinates
        for v in actual {
            assert!(
                (v.z - expected_z).abs() < tolerance,
                "Vertex z={} does not match expected z={}",
                v.z,
                expected_z
            );
        }
    }

    #[test]
    #[should_panic]
    fn concave_clip() {
        let geoms = Geom::load("./examples/data/concave1.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        let clip_index = 4; // the index of the face to be used as the clip
        let projection = Vector3::new(-0.3, 0.0, -1.0);
        let mut clip = geom.shapes[0].faces.remove(clip_index); // choose a face be the clip

        // start function `do_clip` here:
        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        let _ = clipping.clip(AREA_THRESHOLD);
        let _ = clipping.clip(AREA_THRESHOLD); // cannot redo clipping
    }

    #[test]
    fn remove_duplicate_vertices() {
        // Define a MultiPolygon
        let multipolygon = MultiPolygon(vec![polygon![
            (x: 0.0, y: 0.0),
            (x: 5.0, y: 0.0),
            (x: 5.0, y: 5.0),
            (x: 5.0, y: 4.99),
            (x: 0.0, y: 5.0),
            (x: 0.0, y: 0.0),
        ]]);

        println!("Original MultiPolygon: {:?}", multipolygon);

        let cleaned = Simplify::simplify(&multipolygon, 0.01);

        // Print the cleaned polygon
        println!("Cleaned MultiPolygon: {:?}", cleaned);

        // Assert that the number of vertices in the cleaned exterior is 5
        let cleaned_exterior = &cleaned.0[0].exterior();
        assert_eq!(cleaned_exterior.coords_count(), 5);
    }

    // =========================================================================
    // Regression tests for clipping behavior (for i_overlay migration)
    // Based on old macroquad visualization examples
    // =========================================================================

    /// Test based on projection-debug.rs example
    /// hex.obj, face 4, projection (0,0,-1)
    #[test]
    fn projection_debug_hex() {
        let geoms = Geom::load("./examples/data/hex.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 1);
        assert_eq!(geom.shapes[0].faces.len(), 8);

        let mut clip = geom.shapes[0].faces.remove(4);
        let projection = Vector3::new(0.0, 0.0, -1.0);

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 64.951904).abs() < 0.01,
            "clipping_area: expected 64.951904, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 64.951904).abs() < 0.01,
            "intersection_area: expected 64.951904, got {}",
            stats.intersection_area
        );
        assert!(
            stats.remaining_area.abs() < 0.01,
            "remaining_area: expected 0, got {}",
            stats.remaining_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts
        assert_eq!(clipping.intersections.len(), 1, "Expected 1 intersection");
        assert_eq!(clipping.remaining.len(), 0, "Expected 0 remaining");

        // Check intersection geometry
        let intsn = &clipping.intersections[0];
        assert_eq!(
            intsn.data().num_vertices,
            6,
            "Intersection should have 6 vertices"
        );

        let midpoint = intsn.data().midpoint;
        assert!(
            (midpoint.x - 0.0).abs() < 0.01,
            "midpoint.x: expected 0.0, got {}",
            midpoint.x
        );
        assert!(
            (midpoint.y - 0.0).abs() < 0.01,
            "midpoint.y: expected 0.0, got {}",
            midpoint.y
        );
        assert!(
            (midpoint.z - (-5.0)).abs() < 0.01,
            "midpoint.z: expected -5.0, got {}",
            midpoint.z
        );

        let normal = intsn.data().normal;
        assert!(
            (normal.z - (-1.0)).abs() < 0.01,
            "normal.z: expected -1.0, got {}",
            normal.z
        );

        // Check vertex positions (hexagonal shape at z=-5)
        let verts = &intsn.data().exterior;
        let expected_verts = [
            (0.0, -5.0),
            (-4.330127, -2.5),
            (-4.330127, 2.5),
            (0.0, 5.0),
            (4.330127, 2.5),
            (4.330127, -2.5),
        ];
        assert_vertices_match_cyclic(verts, &expected_verts, -5.0, 0.01);
    }

    /// Test based on projection1.rs example
    /// concave1.obj, face 4, projection (-0.3, 0, -1)
    #[test]
    fn projection1_concave() {
        let geoms = Geom::load("./examples/data/concave1.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 1);
        assert_eq!(geom.shapes[0].faces.len(), 8);

        let mut clip = geom.shapes[0].faces.remove(4);
        let projection = Vector3::new(-0.3, 0.0, -1.0);

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 43.419937).abs() < 0.01,
            "clipping_area: expected 43.419937, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 43.41993).abs() < 0.01,
            "intersection_area: expected 43.41993, got {}",
            stats.intersection_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts
        assert_eq!(clipping.intersections.len(), 4, "Expected 4 intersections");
        assert_eq!(clipping.remaining.len(), 0, "Expected 0 remaining");

        // Check vertex counts for each intersection
        assert_eq!(clipping.intersections[0].data().num_vertices, 4);
        assert_eq!(clipping.intersections[1].data().num_vertices, 4);
        assert_eq!(clipping.intersections[2].data().num_vertices, 4);
        assert_eq!(clipping.intersections[3].data().num_vertices, 7);

        // Check first intersection midpoint
        let mid0 = clipping.intersections[0].data().midpoint;
        assert!(
            (mid0.x - 1.166282).abs() < 0.01,
            "intersection[0] midpoint.x"
        );
        assert!(
            (mid0.y - 1.495947).abs() < 0.01,
            "intersection[0] midpoint.y"
        );
        assert!(
            (mid0.z - 0.033455).abs() < 0.01,
            "intersection[0] midpoint.z"
        );

        // Check last intersection (7 vertices) midpoint
        let mid3 = clipping.intersections[3].data().midpoint;
        assert!(
            (mid3.x - (-2.315247)).abs() < 0.01,
            "intersection[3] midpoint.x"
        );
        assert!(
            (mid3.y - (-0.006494)).abs() < 0.01,
            "intersection[3] midpoint.y"
        );
        assert!(
            (mid3.z - (-4.682372)).abs() < 0.01,
            "intersection[3] midpoint.z"
        );
    }

    /// Test based on projection2.rs example
    /// cube_inside_ico.obj, face 5 from shape 0, projection (-0.2, 0, -1)
    #[test]
    fn projection2_cube_inside_ico() {
        let geoms = Geom::load("./examples/data/cube_inside_ico.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 2);
        assert_eq!(geom.shapes[0].faces.len(), 6);
        assert_eq!(geom.shapes[1].faces.len(), 20);

        let mut clip = geom.shapes[0].faces.remove(5);
        let projection = Vector3::new(-0.2, 0.0, -1.0);

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 3.385843).abs() < 0.01,
            "clipping_area: expected 3.385843, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 3.385844).abs() < 0.01,
            "intersection_area: expected 3.385844, got {}",
            stats.intersection_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts
        assert_eq!(clipping.intersections.len(), 3, "Expected 3 intersections");
        assert_eq!(clipping.remaining.len(), 0, "Expected 0 remaining");

        // Check vertex counts
        assert_eq!(clipping.intersections[0].data().num_vertices, 4);
        assert_eq!(clipping.intersections[1].data().num_vertices, 4);
        assert_eq!(clipping.intersections[2].data().num_vertices, 4);

        // Check intersection midpoints
        let mid0 = clipping.intersections[0].data().midpoint;
        assert!(
            (mid0.x - 0.264427).abs() < 0.01,
            "intersection[0] midpoint.x"
        );
        assert!(
            (mid0.y - (-0.852768)).abs() < 0.01,
            "intersection[0] midpoint.y"
        );
        assert!(
            (mid0.z - (-0.508341)).abs() < 0.01,
            "intersection[0] midpoint.z"
        );

        let mid2 = clipping.intersections[2].data().midpoint;
        assert!(
            (mid2.x - (-0.231690)).abs() < 0.01,
            "intersection[2] midpoint.x"
        );
        assert!((mid2.y - 0.0).abs() < 0.01, "intersection[2] midpoint.y");
        assert!(
            (mid2.z - (-1.158448)).abs() < 0.01,
            "intersection[2] midpoint.z"
        );
    }

    /// Test based on projection_multi.rs example
    /// multiple.obj, shape[0].face[5], projection (-1, 0, 0)
    #[test]
    fn projection_multi() {
        let geoms = Geom::load("./examples/data/multiple.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 2);
        assert_eq!(geom.shapes[0].faces.len(), 8);
        assert_eq!(geom.shapes[1].faces.len(), 8);

        let mut clip = geom.shapes[0].faces.remove(5);
        let projection = Vector3::new(-1.0, 0.0, 0.0);

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 49.999989).abs() < 0.01,
            "clipping_area: expected 49.999989, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 41.416775).abs() < 0.1,
            "intersection_area: expected 41.416775, got {}",
            stats.intersection_area
        );
        assert!(
            (stats.remaining_area - 8.583215).abs() < 0.1,
            "remaining_area: expected 8.583215, got {}",
            stats.remaining_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts
        assert_eq!(clipping.intersections.len(), 3, "Expected 3 intersections");
        assert_eq!(clipping.remaining.len(), 2, "Expected 2 remaining");

        // Check vertex counts (allowing +1 for collinear points that may be preserved)
        assert!(clipping.intersections[0].data().num_vertices >= 4);
        assert!(clipping.intersections[1].data().num_vertices >= 7);
        assert!(clipping.intersections[2].data().num_vertices >= 4);
        assert!(clipping.remaining[0].data().num_vertices >= 3);
        assert!(clipping.remaining[1].data().num_vertices >= 3);

        // Check intersection midpoints
        let mid0 = clipping.intersections[0].data().midpoint;
        assert!(
            (mid0.x - (-9.606176)).abs() < 0.01,
            "intersection[0] midpoint.x"
        );
        assert!(
            (mid0.y - (-0.560584)).abs() < 0.01,
            "intersection[0] midpoint.y"
        );
        assert!(
            (mid0.z - 1.742397).abs() < 0.01,
            "intersection[0] midpoint.z"
        );

        // Check that expected remaining midpoints exist (order-independent)
        let expected_remaining_midpoints = [
            (-4.330127, 1.951482, -2.436753),
            (-4.330127, -5.016, -0.710), // approximate second remaining
        ];
        for (ex, ey, ez) in &expected_remaining_midpoints {
            let found = clipping.remaining.iter().any(|rem| {
                let mid = rem.data().midpoint;
                (mid.x - ex).abs() < 0.1 && (mid.y - ey).abs() < 0.1 && (mid.z - ez).abs() < 0.1
            });
            assert!(
                found,
                "Expected remaining midpoint ({}, {}, {}) not found",
                ex, ey, ez
            );
        }
    }

    /// Test based on clip_test.rs example
    /// clip_test.obj, shape[1].face[1], projection (1, 1, 0)
    #[test]
    fn clip_test_two_shapes() {
        let geoms = Geom::load("./examples/data/clip_test.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 2);
        assert_eq!(geom.shapes[0].faces.len(), 6);
        assert_eq!(geom.shapes[1].faces.len(), 6);

        let mut clip = geom.shapes[1].faces.remove(1);
        let projection = Vector3::new(1.0, 1.0, 0.0);

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 2.828427).abs() < 0.01,
            "clipping_area: expected 2.828427, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 2.828427).abs() < 0.01,
            "intersection_area: expected 2.828427, got {}",
            stats.intersection_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts. The painter's order split the fragment on the y = 3
        // face at x = 2.92 (where an earlier subject had cut the clip), giving
        // 3 fragments; exact visibility gives that face one fragment.
        assert_eq!(clipping.intersections.len(), 2, "Expected 2 intersections");
        assert_eq!(clipping.remaining.len(), 0, "Expected 0 remaining");

        // Check vertex counts (allowing +1 for collinear points)
        assert!(clipping.intersections[0].data().num_vertices >= 4);
        assert!(clipping.intersections[1].data().num_vertices >= 4);

        // Check intersection midpoints exist (order-independent)
        let expected_midpoints = [(2.0899, 3.0, 0.0), (3.0, 2.909945, 0.0)];
        for (ex, ey, ez) in &expected_midpoints {
            let found = clipping.intersections.iter().any(|intsn| {
                let mid = intsn.data().midpoint;
                (mid.x - ex).abs() < 0.1 && (mid.y - ey).abs() < 0.1 && (mid.z - ez).abs() < 0.1
            });
            assert!(
                found,
                "Expected intersection midpoint ({}, {}, {}) not found",
                ex, ey, ez
            );
        }

        // Check that expected vertices exist in some intersection (order-independent)
        let expected_vertex = (3.0, 3.0);
        let found = clipping.intersections.iter().any(|intsn| {
            intsn.data().exterior.iter().any(|v| {
                (v.x - expected_vertex.0).abs() < 0.01 && (v.y - expected_vertex.1).abs() < 0.01
            })
        });
        assert!(
            found,
            "Expected vertex ({}, {}) not found",
            expected_vertex.0, expected_vertex.1
        );
    }

    /// A long tilted face A has the higher midpoint, but over x in [3, 4] the
    /// small flat face B is nearer to the source (the beam moves along -z).
    /// The painter's order gave that overlap to A; exact visibility gives it to B.
    #[test]
    fn exact_visibility_beats_midpoint_order() {
        let p = |x: f32, y: f32, z: f32| Point3::new(x, y, z);
        // A: plane z = 9 - 2x over x in [0, 4], y in [0, 1]; midpoint z = 5
        let a = Face::new_simple(vec![p(0.0, 0.0, 9.0), p(4.0, 0.0, 1.0), p(4.0, 1.0, 1.0), p(0.0, 1.0, 9.0)], Some(0), None).unwrap();
        // B: z = 4 over x in [3, 4], y in [0, 1]; midpoint z = 4
        let b = Face::new_simple(vec![p(3.0, 0.0, 4.0), p(4.0, 0.0, 4.0), p(4.0, 1.0, 4.0), p(3.0, 1.0, 4.0)], Some(1), None).unwrap();
        let clip = Face::new_simple(vec![p(-1.0, -1.0, 10.0), p(5.0, -1.0, 10.0), p(5.0, 2.0, 10.0), p(-1.0, 2.0, 10.0)], None, None).unwrap();

        let subjects = [Subject { face: &a, beam_inside: false }, Subject { face: &b, beam_inside: false }];
        let (intersections, remaining) = clip_faces(&clip, &subjects, 1e-4).unwrap();
        let projected_area = |shape: usize| -> f32 {
            intersections
                .iter()
                .filter(|f| f.data().shape_id == Some(shape))
                .map(|f| f.to_polygon().unsigned_area())
                .sum()
        };
        assert!((projected_area(0) - 3.0).abs() < 1e-3, "A: {}", projected_area(0));
        assert!((projected_area(1) - 1.0).abs() < 1e-3, "B: {}", projected_area(1));
        let rem: f32 = remaining.iter().map(|f| f.to_polygon().unsigned_area()).sum();
        assert!((rem - 14.0).abs() < 1e-3, "remainder: {rem}");
    }

    /// Only the part of a face ahead of the beam face is met: a face that
    /// crosses the clip plane is cut along the line where the planes meet.
    #[test]
    fn face_through_the_clip_plane_is_cut() {
        let p = |x: f32, y: f32, z: f32| Point3::new(x, y, z);
        // clip at z = 5; subject plane z = 9 - 2x over x in [0, 4]: ahead (z < 5) for x > 2
        let a = Face::new_simple(vec![p(0.0, 0.0, 9.0), p(4.0, 0.0, 1.0), p(4.0, 1.0, 1.0), p(0.0, 1.0, 9.0)], Some(0), None).unwrap();
        let clip = Face::new_simple(vec![p(-1.0, -1.0, 5.0), p(5.0, -1.0, 5.0), p(5.0, 2.0, 5.0), p(-1.0, 2.0, 5.0)], None, None).unwrap();

        let (intersections, _) = clip_faces(&clip, &[Subject { face: &a, beam_inside: false }], 1e-4).unwrap();
        let area: f32 = intersections.iter().map(|f| f.to_polygon().unsigned_area()).sum();
        assert!((area - 2.0).abs() < 1e-3, "ahead part: {area}");
        assert!(intersections.iter().all(|f| f.data().exterior.iter().all(|v| v.x >= 2.0 - 1e-3)));
    }

    /// Test based on remainder.rs example
    /// multiple.obj with custom rectangular clip at z=10, projection (0, 0, -1)
    #[test]
    fn remainder_custom_clip() {
        let geoms = Geom::load("./examples/data/multiple.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();

        assert_eq!(geom.shapes.len(), 2);

        let projection = Vector3::new(0.0, 0.0, -1.0);

        // Create custom clip rectangle (vertices reversed for correct normal)
        let mut clip_vertices = vec![
            Point3::new(-19.0, 3.0, 10.0),
            Point3::new(-19.0, -3.0, 10.0),
            Point3::new(10.0, -3.0, 10.0),
            Point3::new(10.0, 3.0, 10.0),
        ];
        clip_vertices.reverse();
        let mut clip = Face::new_simple(clip_vertices, None, None).unwrap();

        let mut clipping = Clipping::new(&mut geom, &mut clip, &projection);
        clipping.clip(AREA_THRESHOLD).unwrap();

        let stats = clipping.stats.as_ref().unwrap();

        // Expected values from old implementation
        assert!(
            (stats.clipping_area - 174.0).abs() < 0.1,
            "clipping_area: expected 174.0, got {}",
            stats.clipping_area
        );
        assert!(
            (stats.intersection_area - 107.045547).abs() < 0.5,
            "intersection_area: expected 107.045547, got {}",
            stats.intersection_area
        );
        assert!(
            (stats.remaining_area - 66.954453).abs() < 0.5,
            "remaining_area: expected 66.954453, got {}",
            stats.remaining_area
        );
        assert!(
            (stats.total_consvtn - 1.0).abs() < 0.001,
            "total_consvtn: expected 1.0, got {}",
            stats.total_consvtn
        );

        // Check counts
        assert_eq!(clipping.intersections.len(), 4, "Expected 4 intersections");
        assert_eq!(clipping.remaining.len(), 4, "Expected 4 remaining");

        // Check vertex counts (allowing +1 for collinear points)
        for intsn in &clipping.intersections {
            assert!(intsn.data().num_vertices >= 4);
        }
        for rem in &clipping.remaining {
            assert!(rem.data().num_vertices >= 3);
        }

        // Check intersection midpoints exist (order-independent)
        let expected_intersection_midpoints =
            [(-11.720262, 0.0, 7.021183), (2.165063, 0.0, 3.921344)];
        for (ex, ey, ez) in &expected_intersection_midpoints {
            let found = clipping.intersections.iter().any(|intsn| {
                let mid = intsn.data().midpoint;
                (mid.x - ex).abs() < 0.1 && (mid.y - ey).abs() < 0.1 && (mid.z - ez).abs() < 0.1
            });
            assert!(
                found,
                "Expected intersection midpoint ({}, {}, {}) not found",
                ex, ey, ez
            );
        }

        // Check remaining midpoints (all at z=10)
        for rem in &clipping.remaining {
            assert!(
                (rem.data().midpoint.z - 10.0).abs() < 0.01,
                "Remaining faces should be at z=10"
            );
        }

        // Check expected remaining midpoint exists (order-independent)
        let expected_remaining = (7.165063, 0.0, 10.0);
        let found = clipping.remaining.iter().any(|rem| {
            let mid = rem.data().midpoint;
            (mid.x - expected_remaining.0).abs() < 0.1
                && (mid.y - expected_remaining.1).abs() < 0.1
                && (mid.z - expected_remaining.2).abs() < 0.1
        });
        assert!(
            found,
            "Expected remaining midpoint ({}, {}, {}) not found",
            expected_remaining.0, expected_remaining.1, expected_remaining.2
        );
    }
}
/// Statistics for a `Clipping` object.
#[derive(Debug, PartialEq, Clone, Default)] // Added Default derive
pub struct Stats {
    pub clipping_area: f32,     // the total input clipping area
    pub intersection_area: f32, // the total intersection area
    pub remaining_area: f32,    // the total remaining area
    pub consvtn: f32,           // the ratio of intersection to clipping area
    pub total_consvtn: f32,     // the ratio of (intersection + remaining) to clipping area
    pub area_loss: f32,         // the total area loss
}

impl Stats {
    pub fn new(clip: &Face, intersection: &Vec<Face>, remaining: &Vec<Face>) -> Self {
        let clipping_area = clip.to_polygon().unsigned_area();
        let intersection_area = intersection
            .iter()
            .fold(0.0, |acc, i| acc + i.to_polygon().unsigned_area());
        let remaining_area = remaining
            .iter()
            .fold(0.0, |acc, i| acc + i.to_polygon().unsigned_area());

        let consvtn = if clipping_area == 0.0 {
            0.0 // Avoid division by zero
        } else {
            intersection_area / clipping_area
        };

        let total_consvtn = if clipping_area == 0.0 {
            0.0 // Avoid division by zero
        } else {
            (intersection_area + remaining_area) / clipping_area
        };

        let area_loss = clipping_area - intersection_area - remaining_area;

        Self {
            clipping_area,
            intersection_area,
            remaining_area,
            consvtn,
            total_consvtn,
            area_loss,
        }
    }
}

impl fmt::Display for Stats {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Clipping Area: {}\nIntersection Area: {}\nRemaining Area: {}\nConservation (Intersection/Clipping): {}\nTotal Conservation ((Intersection + Remaining)/Clipping): {}",
            self.clipping_area,
            self.intersection_area,
            self.remaining_area,
            self.consvtn,
            self.total_consvtn
        )
    }
}

/// Is `face` the mesh face that `clip` (a beam face) was cut from?
fn is_source_face(face: &Face, clip: &Face) -> bool {
    let (f, c) = (face.data(), clip.data());
    f.face_id.is_some() && f.face_id == c.face_id && f.shape_id == c.shape_id
}

/// A face that a beam can meet, and whether the beam travels inside the
/// face's shape (it then meets the face from inside).
#[derive(Debug, Clone, Copy)]
pub struct Subject<'a> {
    pub face: &'a Face,
    pub beam_inside: bool,
}

/// A clipping object
#[derive(Debug, PartialEq)]
pub struct Clipping<'a> {
    pub geom: &'a mut Geom,       // a geometry holding subjects to clip against
    pub clip: &'a mut Face,       // a clipping face
    pub proj: &'a Vector3<f32>,   // a projection vector
    pub intersections: Vec<Face>, // a list of intersection faces
    pub remaining: Vec<Face>,     // a list of remaining clips
    transform: Matrix4<f32>,      // a transform matrix to the clipping system
    itransform: Matrix4<f32>,     // a transform matrix from the clipping system
    region: Option<usize>,        // shape the beam travels in (None: the medium)
    is_done: bool,                // whether or not the clipping has been computed
    pub stats: Option<Stats>,     // statistics about the clipping result
}

impl<'a> Clipping<'a> {
    /// A new clipping object for a beam on `clip` that is not tracked by a
    /// beam: its region is the one an outward-wound `clip` face implies (the
    /// face's shape when the beam moves against the face normal, its parent
    /// otherwise). If `clip` exists inside `geom`, it is ommitted from the subjects.
    pub fn new(geom: &'a mut Geom, clip: &'a mut Face, proj: &'a Vector3<f32>) -> Self {
        let shape_id = clip.data().shape_id;
        let region = if clip.data().normal.dot(proj) < 0.0 {
            shape_id
        } else {
            shape_id.and_then(|id| geom.containment_graph.get_parent(id))
        };
        Self::new_in_region(geom, clip, proj, region)
    }

    /// A new clipping object for a beam on `clip` that travels in `region`
    /// (None: the medium). If `clip` exists inside `geom`, it is ommitted from the subjects.
    pub fn new_in_region(
        geom: &'a mut Geom,
        clip: &'a mut Face,
        proj: &'a Vector3<f32>,
        region: Option<usize>,
    ) -> Self {
        let mut clipping = Self {
            geom,
            clip,
            proj,
            intersections: Vec::new(),
            remaining: Vec::new(),
            transform: Matrix4::zeros(),
            itransform: Matrix4::zeros(),
            region,
            is_done: false,
            stats: None,
        };
        clipping.set_transform();

        clipping
    }

    /// Sets the forward and inverse transform for the clipping
    fn set_transform(&mut self) {
        self.transform = crate::geom::look_along(*self.proj);
        self.itransform = self.transform.try_inverse().unwrap();
    }

    pub fn init_clip(&mut self) -> Result<(&Face, Vec<Subject<'_>>)> {
        if self.is_done {
            panic!("Method clip() called, but the clipping was already done previously.");
        }

        self.geom.transform(&self.transform)?; // transform to clipping coordinate system
        self.clip.transform(&self.transform)?;

        let mut subjects = Vec::new();

        let clip_shape_id = self.clip.data().shape_id;
        // Innermost shape that contains the beam (None: the medium). The beam
        // is internal when it travels in the shape of the face it sits on.
        let beam_region = self.region;
        let internal = beam_region.is_some() && beam_region == clip_shape_id;
        let beam_shape = beam_region.and_then(|id| self.geom.shapes.iter().find(|s| s.id == Some(id)));

        // create a mapping where each element links a subject to its shape and
        // face in the geometry
        for shape in self.geom.shapes.iter() {
            if internal && !shape.is_within(&self.geom, clip_shape_id) {
                continue;
            }

            // A beam inside this shape meets its faces from inside, a beam
            // outside it from outside; this sets the outward side of each fragment.
            let beam_inside = beam_shape.is_some_and(|b| b.is_within(&self.geom, shape.id));

            for face in shape.faces.iter() {
                if face == self.clip || is_source_face(face, self.clip) {
                    // the beam does not meet the face it sits on
                    continue;
                }
                subjects.push(Subject { face, beam_inside });
            }
        }

        Ok((self.clip, subjects))
    }

    pub fn finalise_clip(
        &mut self,
        mut intersection: Vec<Face>,
        mut remaining: Vec<Face>,
    ) -> Result<()> {
        // transform back to original coordinate system
        self.geom.transform(&self.itransform)?;
        intersection
            .iter_mut()
            .try_for_each(|x| x.transform(&self.itransform))?;
        remaining
            .iter_mut()
            .try_for_each(|face| face.transform(&self.itransform))?;
        self.clip.transform(&self.itransform)?;

        // append the remapped intersections to the struct
        self.intersections.extend(intersection);
        self.remaining.extend(remaining);
        self.is_done = true;
        Ok(())
    }

    /// Performs the clip on a `Clipping` object.
    pub fn clip(&mut self, area_threshold: f32) -> Result<()> {
        if self.is_done {
            panic!("Method clip() called, but the clipping was already done previously.");
        }

        trace!("initialising clip");
        let (clip, subjects) = self.init_clip()?;
        trace!("clip initialized");

        // compute remapped intersections, converting to Intersection structs
        let (intersection, remaining) = clip_faces(&clip, &subjects, area_threshold)?;

        // compute statistics in clipping system
        self.set_stats(&intersection, &remaining);

        self.finalise_clip(intersection, remaining)?;

        Ok(())
    }

    fn set_stats(&mut self, intersection: &Vec<Face>, remaining: &Vec<Face>) {
        self.stats = Some(Stats::new(self.clip, intersection, remaining));
    }
}

/// Return `face` with its vertex order reversed if its normal points against
/// the normal of `reference` (the face it was cut from).
fn oriented_like(face: Face, reference: &Face) -> Result<Face> {
    if face.data().normal.dot(&reference.data().normal) >= 0.0 {
        return Ok(face);
    }
    reversed(face)
}

/// Return `face` with the normal that points out of its shape. In the clip
/// frame the beam moves along -z: a beam inside the shape meets the face from
/// inside, so the outward normal has n.z < 0; from outside, n.z > 0. This
/// replaces the input winding, so fragments, the beams on them and their
/// far-field apertures do not depend on it.
fn oriented_outward(face: Face, beam_inside: bool) -> Result<Face> {
    let nz = face.data().normal.z;
    if (beam_inside && nz <= 0.0) || (!beam_inside && nz >= 0.0) {
        return Ok(face);
    }
    reversed(face)
}

/// `face` with its vertex order (and normal) reversed; holes are reversed
/// with the exterior and the face keeps its area.
fn reversed(face: Face) -> Result<Face> {
    let mut exterior = face.data().exterior.clone();
    exterior.reverse();
    let (shape_id, face_id) = (face.data().shape_id, face.data().face_id);
    let mut reversed = match &face {
        Face::Simple(_) => Face::new_simple(exterior, shape_id, None)?,
        Face::Complex { data, interiors } => {
            let interiors = interiors
                .iter()
                .map(|ring| ring.iter().rev().copied().collect())
                .collect();
            let mut complex = Face::new_complex(exterior, interiors, shape_id)?;
            // the area of the exterior ring alone would include the holes
            complex.data_mut().area = data.area;
            complex
        }
    };
    reversed.data_mut().shape_id = shape_id;
    reversed.data_mut().face_id = face_id;
    Ok(reversed)
}

/// Determines if a subject face can possibly intersect the clip face.
/// Returns false if:
/// - The subject is entirely behind the clip (in z-coordinate)
/// - The 2D bounding boxes (x,y) don't overlap (with tolerance)
fn can_subject_clip(subject: &Face, clip_in: &Face) -> bool {
    use crate::settings::constants::BBOX_TOLERANCE;

    // Check z-coordinate: subject must not be entirely behind clip
    let z_ok = match (subject.data().vert_min(2), clip_in.data().vert_max(2)) {
        (Ok(subj_min), Ok(clip_max)) => subj_min <= clip_max + BBOX_TOLERANCE,
        _ => return false,
    };
    if !z_ok {
        return false;
    }

    // Check 2D bounding box overlap (x and y dimensions)
    let subj_data = subject.data();
    let clip_data = clip_in.data();

    let (subj_x_min, subj_x_max) = match (subj_data.vert_min(0), subj_data.vert_max(0)) {
        (Ok(min), Ok(max)) => (min, max),
        _ => return true, // Can't determine, assume possible overlap
    };
    let (subj_y_min, subj_y_max) = match (subj_data.vert_min(1), subj_data.vert_max(1)) {
        (Ok(min), Ok(max)) => (min, max),
        _ => return true,
    };
    let (clip_x_min, clip_x_max) = match (clip_data.vert_min(0), clip_data.vert_max(0)) {
        (Ok(min), Ok(max)) => (min, max),
        _ => return true,
    };
    let (clip_y_min, clip_y_max) = match (clip_data.vert_min(1), clip_data.vert_max(1)) {
        (Ok(min), Ok(max)) => (min, max),
        _ => return true,
    };

    // Check if bounding boxes overlap (with tolerance for floating-point precision)
    let x_overlap =
        subj_x_min <= clip_x_max + BBOX_TOLERANCE && subj_x_max >= clip_x_min - BBOX_TOLERANCE;
    let y_overlap =
        subj_y_min <= clip_y_max + BBOX_TOLERANCE && subj_y_max >= clip_y_min - BBOX_TOLERANCE;

    x_overlap && y_overlap
}

/// Depth (z) of `plane` at (x, y). The beam moves along -z, so the larger
/// depth is met first.
fn depth(plane: &Plane, x: f32, y: f32) -> f32 {
    -(plane.normal.x * x + plane.normal.y * y + plane.offset) / plane.normal.z
}

/// The convex part of `rect` where `f(x, y) = a x + b y + c > 0`
/// (Sutherland-Hodgman against one line).
fn clip_rect_by_halfplane(rect: &Rect<f32>, (a, b, c): (f32, f32, f32)) -> Option<Polygon<f32>> {
    let corners = [
        (rect.min().x, rect.min().y),
        (rect.max().x, rect.min().y),
        (rect.max().x, rect.max().y),
        (rect.min().x, rect.max().y),
    ];
    let f = |p: (f32, f32)| a * p.0 + b * p.1 + c;
    let mut out: Vec<(f32, f32)> = Vec::new();
    for k in 0..4 {
        let (p, q) = (corners[k], corners[(k + 1) % 4]);
        let (fp, fq) = (f(p), f(q));
        if fp > 0.0 {
            out.push(p);
        }
        if (fp > 0.0) != (fq > 0.0) {
            let t = fp / (fp - fq);
            out.push((p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1)));
        }
    }
    (out.len() >= 3).then(|| Polygon::new(LineString::from(out), vec![]))
}

/// A candidate subject in the clip frame: the part of its polygon that lies
/// ahead of the clip plane by more than AHEAD_TOLERANCE (`ahead`), and the
/// part of that inside the clip (`piece`), without fragments at or below the
/// area threshold.
struct Candidate<'a> {
    face: &'a Face,
    beam_inside: bool,
    ahead: MultiPolygon<f32>,
    piece: MultiPolygon<f32>,
}

/// None when no part of `subject` inside the clip lies ahead of the clip plane.
fn candidate<'a>(
    subject: Subject<'a>,
    clip_polygon: &Polygon<f32>,
    clip_plane: &Plane,
    area_threshold: f32,
) -> Option<Candidate<'a>> {
    let Subject { face: subject, beam_inside } = subject;
    let plane = subject.plane();
    if plane.normal.z.abs() < settings::COLINEAR_THRESHOLD {
        return None; // edge-on: no projected area
    }
    // f > 0 where the subject lies ahead of the clip plane; f is linear in (x, y)
    let coeff = |pl: &Plane| {
        (
            -pl.normal.x / pl.normal.z,
            -pl.normal.y / pl.normal.z,
            -pl.offset / pl.normal.z,
        )
    };
    let (cx, cy, c0) = coeff(clip_plane);
    let (sx, sy, s0) = coeff(&plane);
    let halfplane = (cx - sx, cy - sy, c0 - s0 - settings::AHEAD_TOLERANCE);
    let f = |p: &Point3<f32>| halfplane.0 * p.x + halfplane.1 * p.y + halfplane.2;
    let values: Vec<f32> = subject.data().exterior.iter().map(f).collect();
    if values.iter().all(|v| *v <= 0.0) {
        return None; // entirely at or behind the clip plane
    }

    let polygon = canonical(subject.to_polygon());
    let ahead = if values.iter().any(|v| *v <= 0.0) {
        let rect = polygon.bounding_rect()?;
        let halfspace = clip_rect_by_halfplane(&rect, halfplane)?;
        Simplify::simplify(&polygon.intersection(&halfspace), settings::VERTEX_MERGE_DISTANCE)
    } else {
        MultiPolygon::new(vec![polygon])
    };
    let mut piece = Simplify::simplify(
        &ahead.intersection(clip_polygon),
        settings::VERTEX_MERGE_DISTANCE,
    );
    piece.0.retain(|p| p.unsigned_area() > area_threshold);
    (!piece.0.is_empty()).then_some(Candidate {
        face: subject,
        beam_inside,
        ahead,
        piece,
    })
}

/// Removes repeated vertices and zero-width spikes (a vertex whose two
/// neighbours coincide) from a closed ring. The boolean ops can leave these
/// where boundaries meet at a vertex; they add no area but move the vertex
/// mean that serves as the face midpoint.
fn clean_ring(ring: &LineString<f32>) -> Option<LineString<f32>> {
    let close = |a: &geo::Coord<f32>, b: &geo::Coord<f32>| {
        (a.x - b.x).abs() <= settings::VERTEX_MERGE_DISTANCE
            && (a.y - b.y).abs() <= settings::VERTEX_MERGE_DISTANCE
    };
    let mut pts: Vec<geo::Coord<f32>> = ring.0.clone();
    if pts.len() > 1 && close(&pts[0], &pts[pts.len() - 1]) {
        pts.pop(); // open the ring
    }
    loop {
        let n = pts.len();
        if n < 3 {
            return None;
        }
        let found = (0..n).find_map(|i| {
            let (prev, next) = (pts[(i + n - 1) % n], pts[(i + 1) % n]);
            if close(&pts[i], &next) {
                Some((i, 1)) // repeated vertex
            } else if close(&prev, &next) {
                Some((i, 2)) // spike at i: drop it and the repeated neighbour
            } else {
                None
            }
        });
        match found {
            None => break,
            Some((i, 1)) => {
                pts.remove(i);
            }
            Some((i, _)) => {
                let j = (i + 1) % n;
                let (first, second) = if i > j { (i, j) } else { (j, i) };
                pts.remove(first);
                pts.remove(second);
            }
        }
    }
    let mut closed = pts.clone();
    closed.push(pts[0]);
    Some(LineString::new(closed))
}

/// `clean_ring` on every ring; polygons whose exterior collapses are dropped.
fn clean(multi: MultiPolygon<f32>) -> MultiPolygon<f32> {
    MultiPolygon::new(
        multi
            .0
            .into_iter()
            .filter_map(|p| {
                let exterior = clean_ring(p.exterior())?;
                let interiors = p.interiors().iter().filter_map(clean_ring).collect();
                Some(Polygon::new(exterior, interiors))
            })
            .collect(),
    )
}

/// `polygon` with a counter-clockwise exterior that starts at its lowest
/// (x, then y) vertex. The boolean ops then get the same input whatever the
/// input winding and the first vertex of the face.
fn canonical(polygon: Polygon<f32>) -> Polygon<f32> {
    let polygon = polygon.orient(Direction::Default);
    let mut ring: Vec<geo::Coord<f32>> = polygon.exterior().0.clone();
    ring.pop(); // open the closed ring
    let start = (0..ring.len())
        .min_by(|&a, &b| {
            (ring[a].x, ring[a].y)
                .partial_cmp(&(ring[b].x, ring[b].y))
                .unwrap_or(Ordering::Equal)
        })
        .unwrap_or(0);
    ring.rotate_left(start);
    Polygon::new(LineString::new(ring), polygon.interiors().to_vec())
}

fn rects_overlap(a: &Option<Rect<f32>>, b: &Option<Rect<f32>>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => {
            a.min().x <= b.max().x && b.min().x <= a.max().x && a.min().y <= b.max().y && b.min().y <= a.max().y
        }
        _ => false,
    }
}

/// Clips the `clip_in` against the `subjects_in`, in the current coordinate system.
///
/// Exact visibility along -z: each point of the clip goes to the nearest
/// subject ahead of the clip plane. For each candidate subject, the part that
/// lies ahead of the clip plane is cut out (`candidate`). Where two candidates
/// overlap inside the clip, the nearer one hides the farther one over the
/// whole overlap: surfaces do not cross (`topology::validate`), so the depth
/// order is the same everywhere in the overlap and one interior point decides.
/// Equal depth (coplanar, touching faces) keeps the subject that comes first
/// by midpoint z. The remainder is the clip minus all candidates.
pub fn clip_faces(
    clip_in: &Face,
    subjects_in: &[Subject],
    area_threshold: f32,
) -> Result<(Vec<Face>, Vec<Face>)> {
    let clip_plane = clip_in.plane();
    if subjects_in.is_empty() || clip_plane.normal.z.abs() < settings::COLINEAR_THRESHOLD {
        return Ok((Vec::new(), vec![clip_in.clone()]));
    }
    let clip_polygon = clip_in.to_polygon();

    // Subjects by their Z-coordinate midpoint, descending: fixes the order of
    // ties and of the output.
    let mut sorted_subjects = subjects_in.to_vec();
    sorted_subjects.sort_by(|a, b| {
        b.face
            .midpoint()
            .z
            .partial_cmp(&a.face.midpoint().z)
            .unwrap_or(Ordering::Equal)
    });

    let candidates: Vec<Candidate> = sorted_subjects
        .iter()
        .filter(|subj| can_subject_clip(subj.face, clip_in))
        .filter_map(|subj| candidate(*subj, &clip_polygon, &clip_plane, area_threshold))
        .collect();

    // For each pair whose pieces overlap, the nearer subject hides the
    // farther one over the whole overlap; one interior point decides.
    let rects: Vec<Option<Rect<f32>>> =
        candidates.iter().map(|c| c.piece.bounding_rect()).collect();
    let mut nearer: Vec<Vec<usize>> = vec![Vec::new(); candidates.len()];
    for a in 0..candidates.len() {
        for b in a + 1..candidates.len() {
            if !rects_overlap(&rects[a], &rects[b]) {
                continue;
            }
            let overlap = candidates[a].piece.intersection(&candidates[b].piece);
            let Some(poly) = overlap
                .0
                .iter()
                .filter(|p| p.unsigned_area() > area_threshold)
                .max_by(|p, q| p.unsigned_area().total_cmp(&q.unsigned_area()))
            else {
                continue;
            };
            let Some(pt) = poly.interior_point() else {
                continue;
            };
            let za = depth(&candidates[a].face.plane(), pt.x(), pt.y());
            let zb = depth(&candidates[b].face.plane(), pt.x(), pt.y());
            if zb > za + settings::AHEAD_TOLERANCE {
                nearer[a].push(b);
            } else {
                nearer[b].push(a);
            }
        }
    }

    let mut intersections = Vec::new();
    let mut remaining = MultiPolygon::new(vec![clip_polygon]);
    for (c, nearer) in candidates.iter().zip(&nearer) {
        remaining = Simplify::simplify(
            &remaining.difference(&c.ahead),
            settings::VERTEX_MERGE_DISTANCE,
        );
        let mut visible = c.piece.clone();
        for &n in nearer {
            visible = Simplify::simplify(
                &visible.difference(&candidates[n].ahead),
                settings::VERTEX_MERGE_DISTANCE,
            );
        }
        for poly in clean(visible)
            .0
            .into_iter()
            .filter(|p| p.unsigned_area() > area_threshold)
        {
            // try to project the polygon onto the subject plane
            let Ok(face) = poly.project(&c.face.plane()) else {
                continue;
            };
            // the boolean ops do not fix the ring orientation, so give the
            // fragment the normal that points out of its shape
            let Ok(mut face) = oriented_outward(face, c.beam_inside) else {
                continue;
            };
            face.data_mut().shape_id = c.face.data().shape_id;
            face.data_mut().face_id = c.face.data().face_id;
            intersections.push(face);
        }
    }
    let mut remaining = clean(remaining);
    remaining.0.retain(|f| f.unsigned_area() > area_threshold);

    // Project remainders back onto the clip plane. Degenerate slivers (e.g.
    // near-duplicate vertices from the boolean ops) can fail normal
    // computation here; skip them rather than aborting the whole clip - their
    // power is accounted for downstream via the beam's propagation power loss,
    // mirroring how failed intersection projections are skipped above.
    let remaining: Vec<_> = remaining
        .0
        .into_iter()
        .filter_map(|poly| match poly.project(&clip_plane).and_then(|f| oriented_like(f, clip_in)) {
            Ok(face) => Some(face),
            Err(e) => {
                trace!("skipping degenerate remainder in clip: {e:?}");
                None
            }
        })
        .collect();

    Ok((intersections, remaining))
}
