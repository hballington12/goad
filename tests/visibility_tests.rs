//! Exact visibility (1.6.0 plan section 4) against an independent reference:
//! the projected area of each face that the initial beam meets, from the
//! clip, equals the area found by casting a grid of rays along the beam and
//! taking the first face each ray hits.

use goad::clip::Clipping;
use goad::geom::Geom;
use goad::orientation::Euler;
use goad::problem::Problem;
use goad::settings::load_default_config;
use nalgebra::{Complex, Vector3};

const GRID: usize = 600;

/// Sum over face planes of |clip area - ray area|, as a fraction of the
/// visible area. Coplanar faces form one plane: a fragment is matched to
/// its plane only.
fn visibility_mismatch(mesh: &str, euler: Euler) -> f64 {
    let geom = Geom::load(mesh, vec![Complex::new(1.31, 0.0)])
        .unwrap()
        .remove(0);
    let mut problem = Problem::new(geom, Some(load_default_config().unwrap())).unwrap();
    problem.init();
    problem.orient(&euler).unwrap();
    let mut geom = problem.geom.clone();
    let faces = geom.shapes[0].faces.clone();
    let same_plane = |a: usize, b: usize| {
        let (fa, fb) = (faces[a].data(), faces[b].data());
        fa.normal.cross(&fb.normal).norm() < 1e-3
            && (fb.exterior[0] - fa.exterior[0]).dot(&fa.normal).abs() < 1e-4
    };
    let plane: Vec<usize> = (0..faces.len())
        .map(|k| (0..=k).find(|&j| same_plane(j, k)).unwrap())
        .collect();

    // reference: first face hit by each ray of a grid along -z
    let (lo, hi) = geom.bounds();
    let (dx, dy) = ((hi.x - lo.x) / GRID as f32, (hi.y - lo.y) / GRID as f32);
    let mut rays = vec![0.0f64; faces.len()];
    for i in 0..GRID {
        for j in 0..GRID {
            let (x, y) = (lo.x + (i as f32 + 0.5) * dx, lo.y + (j as f32 + 0.5) * dy);
            let mut nearest: Option<(f32, usize)> = None;
            for (k, face) in faces.iter().enumerate() {
                let pl = face.plane();
                if pl.normal.z.abs() < 1e-6 {
                    continue;
                }
                let v = &face.data().exterior;
                let inside = (0..v.len()).fold(false, |inside, a| {
                    let b = (a + 1) % v.len();
                    let crosses = (v[a].y > y) != (v[b].y > y)
                        && x < v[a].x + (y - v[a].y) / (v[b].y - v[a].y) * (v[b].x - v[a].x);
                    inside ^ crosses
                });
                let z = -(pl.normal.x * x + pl.normal.y * y + pl.offset) / pl.normal.z;
                if inside && nearest.map_or(true, |(nz, _)| z > nz) {
                    nearest = Some((z, k));
                }
            }
            if let Some((_, k)) = nearest {
                rays[plane[k]] += (dx * dy) as f64;
            }
        }
    }

    // the clip of the initial beam
    problem.illuminate().unwrap();
    let mut beam = problem.beam_queue.pop().unwrap().0;
    let prop = Vector3::new(0.0, 0.0, -1.0);
    let mut clipping = Clipping::new_in_region(&mut geom, &mut beam.face, &prop, None);
    clipping.clip(1e-6).unwrap();
    let mut clipped = vec![0.0f64; faces.len()];
    for fragment in &clipping.intersections {
        let d = fragment.data();
        let k = d.face_id.expect("fragments keep their face index");
        clipped[plane[k]] += (d.area.unwrap() * d.normal.z.abs()) as f64;
    }

    let mismatch: f64 = (0..faces.len()).map(|k| (clipped[k] - rays[k]).abs()).sum();
    mismatch / rays.iter().sum::<f64>()
}

/// concave2 at this orientation: the painter's order gave 4.9e-2 of the
/// visible area to faces behind others.
#[test]
fn concave_visibility_matches_ray_cast() {
    let m = visibility_mismatch(
        "examples/data/concave2.obj",
        Euler::new(81.48, 144.51, 132.36),
    );
    assert!(m < 2e-3, "mismatch {m:.2e}");
}

/// The unwelded 8-column aggregate (examples/data/8col.obj): a regression guard;
/// the painter's error here (1.9e-4) is below what this grid resolves.
#[test]
fn aggregate_visibility_matches_ray_cast() {
    let m = visibility_mismatch("examples/data/8col.obj", Euler::new(133.38, 106.47, 251.61));
    assert!(m < 2e-3, "mismatch {m:.2e}");
}
