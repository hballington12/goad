//! External diffraction apertures with holes (1.6.0 audit F6): the far field
//! takes simple faces only, so these apertures are split into triangles.

use goad::cancel::CancelToken;
use goad::geom::Geom;
use goad::orientation::Euler;
use goad::problem::Problem;
use goad::result::GOComponent;
use goad::settings::load_default_config;
use nalgebra::Complex;

/// The small cube's shadow is a hole in the large cube's top face. Before the
/// split, that aperture (area 15) was dropped from the far field and the
/// optical theorem lost its Babinet share, 2 x 15: OT C_ext 14.1 instead of
/// 44.1 for a projected area of 16.
#[test]
fn shadowed_face_keeps_its_extinction() {
    let ice = Complex::new(1.31, 0.0);
    let geom = Geom::load("tests/test_data/ext_diff/cube_shadow.obj", vec![ice, ice])
        .unwrap()
        .remove(0);
    let mut problem = Problem::new(geom, Some(load_default_config().unwrap())).unwrap();
    problem
        .run(Some(&Euler::new(0.0, 0.0, 0.0)), &CancelToken::noop())
        .unwrap();
    let projected_area = problem.result.powers.input; // unit intensity
    let ot = problem
        .result
        .params
        .ext_cross_optical_theorem(&GOComponent::Total)
        .unwrap();
    assert!(
        ot > 1.5 * projected_area,
        "OT C_ext {ot} for projected area {projected_area}"
    );
}
