//! Beam region tracking (1.6.0 plan section 5): on closed, outward-wound
//! meshes the region each beam carries equals the region its face normal
//! implies (the face's shape when the beam moves against the normal, the
//! shape's parent otherwise).

use goad::beam::BeamVariant;
use goad::cancel::CancelToken;
use goad::geom::Geom;
use goad::orientation::Euler;
use goad::problem::Problem;
use goad::settings::{load_default_config, DEFAULT_PARTICLE_REFR_INDEX};
use nalgebra::Complex;

fn check_regions(mesh: &str, indices: Vec<Complex<f32>>, euler: Euler) {
    let geom = Geom::load(mesh, indices).unwrap().remove(0);
    let graph = geom.containment_graph.clone();
    let mut problem = Problem::new(geom, Some(load_default_config().unwrap())).unwrap();
    let recording = problem
        .run_with_recording(Some(&euler), &CancelToken::noop())
        .unwrap();

    let mut checked = 0;
    for event in &recording.events {
        let beam = &event.input;
        if beam.variant == BeamVariant::Initial {
            assert_eq!(beam.region, None);
            continue;
        }
        let face = beam.face.data();
        let shape = face.shape_id.unwrap();
        let facing = face.normal.dot(&beam.field.prop());
        if facing.abs() < 1e-3 {
            continue; // grazing: the normal sign does not decide
        }
        let implied = if facing < 0.0 {
            Some(shape)
        } else {
            graph.get_parent(shape)
        };
        assert_eq!(
            beam.region, implied,
            "{mesh}: beam {} on shape {shape}",
            beam.id
        );
        checked += 1;
    }
    assert!(checked > 10, "{mesh}: only {checked} beams checked");
}

#[test]
fn regions_follow_outward_normals_single_shape() {
    check_regions(
        "examples/data/concave1.obj",
        vec![DEFAULT_PARTICLE_REFR_INDEX],
        Euler::new(45.0, 70.0, 10.0),
    );
}

#[test]
fn regions_follow_outward_normals_nested_shapes() {
    check_regions(
        "examples/data/cube_inside_ico.obj",
        vec![DEFAULT_PARTICLE_REFR_INDEX, Complex::new(1.5, 0.0)],
        Euler::new(0.0, 30.0, 20.0),
    );
}

#[test]
fn regions_follow_outward_normals_cavity() {
    check_regions(
        "tests/test_data/topology/cavity_two_objects.obj",
        vec![DEFAULT_PARTICLE_REFR_INDEX, Complex::new(1.0, 0.0)],
        Euler::new(10.0, 40.0, 30.0),
    );
}
