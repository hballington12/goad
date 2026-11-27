//! Winding invariance (1.6.0 plan sections 5, 6, 8): outward, inward, mixed
//! and unwelded copies of a mesh give the same results, as does the `rotated`
//! control (same winding, other first vertex), which shows the noise floor. The copies are made by
//! tests/test_data/winding/make_copies.py. Results differ only by f32 noise of
//! the boolean ops, whose input vertex order changes with the winding.

use goad::cancel::CancelToken;
use goad::geom::Geom;
use goad::orientation::Euler;
use goad::problem::Problem;
use goad::result::GOComponent;
use goad::settings::load_default_config;
use nalgebra::Complex;

const DIR: &str = "tests/test_data/winding";
const VARIANTS: [&str; 4] = ["inward", "mixed", "unwelded", "rotated"];
const EULERS: [(f32, f32, f32); 2] = [(0.0, 30.0, 20.0), (45.0, 70.0, 10.0)];
/// Tolerance on integrated quantities at one orientation. The `rotated`
/// control differs by up to 1.4e-4 on the rough plate.
const INTEGRATED_TOL: f32 = 3e-4;
/// Tolerance on backscatter terms at one orientation. The `rotated` control
/// (same winding, other first vertex) differs by up to 3.4e-2 on the rough
/// plate: thousands of beams near the power threshold make single-orientation
/// backscatter sensitive to f32 noise.
const BACKSCATTER_TOL: f32 = 5e-2;

/// (name, value, tolerance) of the results compared between copies.
fn results(
    mesh: &str,
    indices: &[Complex<f32>],
    euler: (f32, f32, f32),
) -> Vec<(&'static str, f32, f32)> {
    let geom = Geom::load(mesh, indices.to_vec()).unwrap().remove(0);
    let mut problem = Problem::new(geom, Some(load_default_config().unwrap())).unwrap();
    problem
        .run(
            Some(&Euler::new(euler.0, euler.1, euler.2)),
            &CancelToken::noop(),
        )
        .unwrap();
    let p = &problem.result.params;
    let t = GOComponent::Total;
    let powers = &problem.result.powers;
    vec![
        ("ext_cross", p.ext_cross(&t).unwrap(), INTEGRATED_TOL),
        ("scatt_cross", p.scatt_cross(&t).unwrap(), INTEGRATED_TOL),
        // sign of the external diffraction (Babinet) apertures
        (
            "ext_cross_optical_theorem",
            p.ext_cross_optical_theorem(&t).unwrap(),
            INTEGRATED_TOL,
        ),
        ("asymmetry", p.asymmetry(&t).unwrap(), INTEGRATED_TOL),
        ("output/input", powers.output / powers.input, INTEGRATED_TOL),
        (
            "backscatter_cross",
            p.backscatter_cross(&t).unwrap(),
            BACKSCATTER_TOL,
        ),
        (
            "depolarization_ratio",
            p.depolarization_ratio(&t).unwrap(),
            BACKSCATTER_TOL,
        ),
    ]
}

fn check_invariance(name: &str, indices: &[Complex<f32>]) {
    let mut failures = Vec::new();
    for euler in EULERS {
        let reference = results(&format!("{DIR}/{name}_outward.obj"), indices, euler);
        for variant in VARIANTS {
            let other = results(&format!("{DIR}/{name}_{variant}.obj"), indices, euler);
            let worst = reference
                .iter()
                .zip(&other)
                .map(|((k, a, tol), (_, b, _))| {
                    (*k, (a - b).abs() / a.abs().max(b.abs()).max(1e-30), *tol)
                })
                .max_by(|x, y| (x.1 / x.2).total_cmp(&(y.1 / y.2)))
                .unwrap();
            println!(
                "{name} {variant} {euler:?}: worst {} {:.2e}",
                worst.0, worst.1
            );
            for ((k, a, tol), (_, b, _)) in reference.iter().zip(&other) {
                let rel = (a - b).abs() / a.abs().max(b.abs()).max(1e-30);
                if rel > *tol {
                    failures.push(format!(
                        "{name} {variant} {euler:?} {k}: {a} vs {b} (rel {rel:.2e})"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn hex_winding_invariance() {
    check_invariance("hex", &[Complex::new(1.31, 0.0)]);
}

#[test]
fn concave_winding_invariance() {
    check_invariance("concave1", &[Complex::new(1.31, 0.0)]);
}

#[test]
fn nested_shapes_winding_invariance() {
    check_invariance(
        "cube_inside_ico",
        &[Complex::new(1.31, 0.0), Complex::new(1.5, 0.0)],
    );
}

#[test]
fn rough_plate_winding_invariance() {
    check_invariance("rough_plate", &[Complex::new(1.31, 0.0)]);
}
