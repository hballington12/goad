//! Topology checks for loaded geometry.
//!
//! GOAD traces beams through closed surfaces. A shape is valid when its faces
//! form closed surfaces (every edge shared by exactly two faces), no surface
//! crosses another, no surface of a shape lies inside another surface of the
//! same shape (inclusions and cavities are separate shapes), and the
//! containment graph names, for each shape, the innermost shape around it.
//!
//! Vertices are matched by position, so meshes without shared vertex indices
//! (one vertex list per face) pass. All tests run in f64.

use crate::geom::{Geom, Shape};
use nalgebra::{Point3, Vector3};
use std::collections::HashMap;

/// Ray direction for inside tests: no symmetry axis of a typical mesh.
const RAY_DIRECTION: [f64; 3] = [0.5773, 0.5774, 0.5775];

/// Relative tolerance (fraction of the geometry size) for the crossing test.
const CROSSING_TOLERANCE: f64 = 1e-6;

/// Edge and component properties of one shape.
#[derive(Debug, Clone, PartialEq)]
pub struct ShapeTopology {
    /// Edges with one face.
    pub open_edges: usize,
    /// Edges with more than two faces.
    pub nonmanifold_edges: usize,
    /// Edges used twice in the same direction (inconsistent winding).
    pub inconsistent_edges: usize,
    /// Signed volume of each connected component (negative: inward winding).
    pub component_volumes: Vec<f64>,
    /// Components that lie inside another component of the same shape.
    pub nested_components: usize,
}

impl ShapeTopology {
    pub fn is_closed(&self) -> bool {
        self.open_edges == 0 && self.nonmanifold_edges == 0
    }

    /// Winding is consistent across every edge and every component encloses
    /// a positive volume.
    pub fn is_outward_wound(&self) -> bool {
        self.inconsistent_edges == 0 && self.component_volumes.iter().all(|v| *v > 0.0)
    }
}

/// A shape's faces as indices into unique vertex positions.
struct Welded {
    points: Vec<Point3<f64>>,
    faces: Vec<Vec<usize>>,
}

/// Bit pattern of a position; -0.0 and 0.0 map to the same key.
fn position_key(p: &Point3<f32>) -> [u32; 3] {
    [
        (p.x + 0.0).to_bits(),
        (p.y + 0.0).to_bits(),
        (p.z + 0.0).to_bits(),
    ]
}

fn weld(shape: &Shape) -> Welded {
    let mut index: HashMap<[u32; 3], usize> = HashMap::new();
    let mut points = Vec::new();
    let faces = shape
        .faces
        .iter()
        .map(|face| {
            face.data()
                .exterior
                .iter()
                .map(|p| {
                    *index.entry(position_key(p)).or_insert_with(|| {
                        points.push(Point3::new(p.x as f64, p.y as f64, p.z as f64));
                        points.len() - 1
                    })
                })
                .collect()
        })
        .collect();
    Welded { points, faces }
}

fn edges(face: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    face.iter()
        .zip(face.iter().cycle().skip(1))
        .map(|(a, b)| (*a, *b))
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Faces grouped into connected components (faces sharing an edge).
fn components(faces: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first_face: HashMap<(usize, usize), usize> = HashMap::new();
    for (fi, face) in faces.iter().enumerate() {
        for (a, b) in edges(face) {
            match first_face.get(&(a.min(b), a.max(b))) {
                Some(&other) => {
                    let (ra, rb) = (find(&mut parent, fi), find(&mut parent, other));
                    parent[ra] = rb;
                }
                None => {
                    first_face.insert((a.min(b), a.max(b)), fi);
                }
            }
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for fi in 0..faces.len() {
        let root = find(&mut parent, fi);
        groups.entry(root).or_default().push(fi);
    }
    let mut out: Vec<Vec<usize>> = groups.into_values().collect();
    out.sort_by_key(|c| c[0]);
    out
}

/// Fan triangles of the faces in `component`.
fn triangles<'a>(
    welded: &'a Welded,
    component: &'a [usize],
) -> impl Iterator<Item = [Point3<f64>; 3]> + 'a {
    component.iter().flat_map(move |&fi| {
        let f = &welded.faces[fi];
        (1..f.len().saturating_sub(1)).map(move |k| {
            [
                welded.points[f[0]],
                welded.points[f[k]],
                welded.points[f[k + 1]],
            ]
        })
    })
}

fn signed_volume(welded: &Welded, component: &[usize]) -> f64 {
    triangles(welded, component)
        .map(|[a, b, c]| a.coords.dot(&b.coords.cross(&c.coords)))
        .sum::<f64>()
        / 6.0
}

/// Ray parity test: is `point` inside the closed surface made of `tris`?
fn inside(point: &Point3<f64>, tris: &[[Point3<f64>; 3]]) -> bool {
    let dir = Vector3::from(RAY_DIRECTION);
    let mut hits = 0;
    for [a, b, c] in tris {
        let (e1, e2) = (b - a, c - a);
        let h = dir.cross(&e2);
        let det = e1.dot(&h);
        if det.abs() < 1e-30 {
            continue;
        }
        let s = point - a;
        let u = s.dot(&h) / det;
        let q = s.cross(&e1);
        let w = dir.dot(&q) / det;
        let t = e2.dot(&q) / det;
        if u >= 0.0 && w >= 0.0 && u + w <= 1.0 && t > 0.0 {
            hits += 1;
        }
    }
    hits % 2 == 1
}

/// Number of face centroids used to decide whether a surface lies inside another.
const INSIDE_SAMPLES: usize = 5;

/// Centroids of up to INSIDE_SAMPLES faces spread over `component`.
fn sample_points(welded: &Welded, component: &[usize]) -> Vec<Point3<f64>> {
    let step = (component.len() / INSIDE_SAMPLES).max(1);
    component
        .iter()
        .step_by(step)
        .take(INSIDE_SAMPLES)
        .map(|&fi| {
            let f = &welded.faces[fi];
            let sum = f
                .iter()
                .fold(Vector3::zeros(), |acc, &v| acc + welded.points[v].coords);
            Point3::from(sum / f.len() as f64)
        })
        .collect()
}

/// Majority vote of inside tests on sample points. A point on the other
/// surface (touching surfaces) can give either answer, so one point does not decide.
fn mostly_inside(points: &[Point3<f64>], tris: &[[Point3<f64>; 3]]) -> bool {
    2 * points.iter().filter(|p| inside(p, tris)).count() > points.len()
}

/// Edge and component properties of `shape`.
pub fn shape_topology(shape: &Shape) -> ShapeTopology {
    let welded = weld(shape);
    let mut directed: HashMap<(usize, usize), usize> = HashMap::new();
    for face in &welded.faces {
        for e in edges(face) {
            *directed.entry(e).or_default() += 1;
        }
    }
    let mut undirected: HashMap<(usize, usize), usize> = HashMap::new();
    for (&(a, b), &n) in &directed {
        *undirected.entry((a.min(b), a.max(b))).or_default() += n;
    }

    let comps = components(&welded.faces);
    let component_volumes = comps.iter().map(|c| signed_volume(&welded, c)).collect();
    let nested_components = if comps.len() > 1 {
        let tris: Vec<Vec<[Point3<f64>; 3]>> = comps
            .iter()
            .map(|c| triangles(&welded, c).collect())
            .collect();
        comps
            .iter()
            .enumerate()
            .filter(|(i, c)| {
                let points = sample_points(&welded, c);
                (0..comps.len()).any(|j| j != *i && mostly_inside(&points, &tris[j]))
            })
            .count()
    } else {
        0
    };

    ShapeTopology {
        open_edges: undirected.values().filter(|&&n| n == 1).count(),
        nonmanifold_edges: undirected.values().filter(|&&n| n > 2).count(),
        inconsistent_edges: directed.values().filter(|&&n| n > 1).count(),
        component_volumes,
        nested_components,
    }
}

/// A face as a planar polygon, with the position keys of its vertices.
struct Polygon3 {
    shape: usize,
    face: usize,
    points: Vec<Point3<f64>>,
    keys: Vec<[u32; 3]>,
    /// Unit normal (Newell) and the two axes kept for the 2D point-in-polygon test.
    normal: Vector3<f64>,
    axes: (usize, usize),
    min: Point3<f64>,
    max: Point3<f64>,
}

fn geom_polygons(geom: &Geom) -> Vec<Polygon3> {
    let mut out = Vec::new();
    for (si, shape) in geom.shapes.iter().enumerate() {
        for (fi, face) in shape.faces.iter().enumerate() {
            let ext = &face.data().exterior;
            let points: Vec<Point3<f64>> = ext
                .iter()
                .map(|v| Point3::new(v.x as f64, v.y as f64, v.z as f64))
                .collect();
            let o = points[0];
            let newell = points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .fold(Vector3::zeros(), |acc, (a, b)| {
                    acc + (a - o).cross(&(b - o))
                });
            if newell.norm() == 0.0 {
                continue;
            }
            let normal = newell.normalize();
            // drop the axis with the largest normal component
            let drop = normal.iamax();
            let axes = ((drop + 1) % 3, (drop + 2) % 3);
            let min = points.iter().fold(points[0], |m, q| m.inf(q));
            let max = points.iter().fold(points[0], |m, q| m.sup(q));
            out.push(Polygon3 {
                shape: si,
                face: fi,
                keys: ext.iter().map(position_key).collect(),
                points,
                normal,
                axes,
                min,
                max,
            });
        }
    }
    out
}

/// Distance from 2D point x to the segment a-b.
fn segment_distance(x: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 {
        (((x.0 - a.0) * dx + (x.1 - a.1) * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    ((x.0 - a.0 - t * dx).powi(2) + (x.1 - a.1 - t * dy).powi(2)).sqrt()
}

/// Is x (a point in the polygon's plane) inside the polygon, farther than
/// `margin` from its boundary? Even-odd rule in the projection on `axes`.
fn strictly_inside_polygon(x: &Point3<f64>, poly: &Polygon3, margin: f64) -> bool {
    let (i, j) = poly.axes;
    // the projection shrinks lengths by at most |n[drop]|
    let margin = margin * poly.normal[3 - i - j].abs();
    let pt = (x[i], x[j]);
    let ring: Vec<(f64, f64)> = poly.points.iter().map(|p| (p[i], p[j])).collect();
    let mut inside = false;
    for k in 0..ring.len() {
        let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
        if segment_distance(pt, a, b) <= margin {
            return false;
        }
        if (a.1 > pt.1) != (b.1 > pt.1) && pt.0 < a.0 + (pt.1 - a.1) / (b.1 - a.1) * (b.0 - a.0) {
            inside = !inside;
        }
    }
    inside
}

/// Does the segment p-q pass through the interior of `poly`, with both
/// ends clearly on opposite sides of its plane?
fn segment_crosses(p: &Point3<f64>, q: &Point3<f64>, poly: &Polygon3, eps: f64) -> bool {
    let o = poly.points[0];
    let (dp, dq) = ((p - o).dot(&poly.normal), (q - o).dot(&poly.normal));
    if !((dp > eps && dq < -eps) || (dp < -eps && dq > eps)) {
        return false;
    }
    let x = p + (q - p) * (dp / (dp - dq));
    strictly_inside_polygon(&x, poly, eps)
}

fn polygons_cross(a: &Polygon3, b: &Polygon3, eps: f64) -> bool {
    let crosses = |s: &Polygon3, t: &Polygon3| {
        let n = s.points.len();
        (0..n).any(|k| segment_crosses(&s.points[k], &s.points[(k + 1) % n], t, eps))
    };
    crosses(a, b) || crosses(b, a)
}

/// Pairs of faces, as ((shape, face), (shape, face)), whose surfaces cross:
/// an edge of one face passes through the interior of the other.
/// Faces that share a vertex position are neighbours and are not tested.
/// Coplanar contact is not counted as a crossing.
pub fn crossing_faces(geom: &Geom) -> Vec<((usize, usize), (usize, usize))> {
    let mut polys = geom_polygons(geom);
    if polys.is_empty() {
        return Vec::new();
    }
    let lo = polys.iter().fold(polys[0].min, |m, t| m.inf(&t.min));
    let hi = polys.iter().fold(polys[0].max, |m, t| m.sup(&t.max));
    let eps = CROSSING_TOLERANCE * (hi - lo).norm();

    polys.sort_by(|a, b| a.min.x.total_cmp(&b.min.x));
    let mut pairs = Vec::new();
    for i in 0..polys.len() {
        let a = &polys[i];
        for b in polys[i + 1..]
            .iter()
            .take_while(|b| b.min.x <= a.max.x + eps)
        {
            let overlap = (1..3).all(|d| b.min[d] <= a.max[d] + eps && a.min[d] <= b.max[d] + eps);
            if !overlap || a.keys.iter().any(|k| b.keys.contains(k)) {
                continue;
            }
            if polygons_cross(a, b, eps) {
                pairs.push(
                    ((a.shape, a.face), (b.shape, b.face))
                        .min(((b.shape, b.face), (a.shape, a.face))),
                );
            }
        }
    }
    pairs.sort();
    pairs
}

/// The innermost shape around each shape, from inside tests on its surface
/// (None: the shape is in the medium). Assumes closed, non-crossing shapes.
pub fn true_parents(geom: &Geom) -> Vec<Option<usize>> {
    let welded: Vec<Welded> = geom.shapes.iter().map(weld).collect();
    let all_faces: Vec<Vec<usize>> = welded
        .iter()
        .map(|w| (0..w.faces.len()).collect())
        .collect();
    let tris: Vec<Vec<[Point3<f64>; 3]>> = welded
        .iter()
        .zip(&all_faces)
        .map(|(w, f)| triangles(w, f).collect())
        .collect();
    let volumes: Vec<f64> = welded
        .iter()
        .zip(&all_faces)
        .map(|(w, f)| signed_volume(w, f).abs())
        .collect();

    (0..geom.shapes.len())
        .map(|b| {
            let points = sample_points(&welded[b], &all_faces[b]);
            (0..geom.shapes.len())
                .filter(|&a| a != b && mostly_inside(&points, &tris[a]))
                .min_by(|&x, &y| volumes[x].total_cmp(&volumes[y]))
        })
        .collect()
}

/// Warning for geometry whose winding is inconsistent or inward.
pub const WINDING_WARNING: &str =
    "the loaded geometry has inconsistent vertex winding. This does not affect the GOAD computation.";

/// Checks `geom` for physically valid topology. Returns an error that names
/// the shape and the problem, or the list of warnings.
pub fn validate(geom: &Geom) -> anyhow::Result<Vec<String>> {
    let topologies: Vec<ShapeTopology> = geom.shapes.iter().map(shape_topology).collect();

    for (i, t) in topologies.iter().enumerate() {
        if !t.is_closed() {
            anyhow::bail!(
                "shape {i} is not a closed surface: {} edges with one face, {} edges with more than two faces \
                 (a degenerate face skipped on load also leaves edges with one face)",
                t.open_edges,
                t.nonmanifold_edges
            );
        }
    }

    let crossings = crossing_faces(geom);
    if let Some(((sa, fa), (sb, fb))) = crossings.first() {
        anyhow::bail!(
            "surfaces cross: shape {sa} face {fa} and shape {sb} face {fb} ({} crossing face pairs in total)",
            crossings.len()
        );
    }

    for (i, t) in topologies.iter().enumerate() {
        if t.nested_components > 0 {
            anyhow::bail!(
                "shape {i} has {} surfaces inside another surface of the same shape; \
                 put each inclusion or cavity in its own object with its own refractive index",
                t.nested_components
            );
        }
    }

    for (child, parent) in true_parents(geom).into_iter().enumerate() {
        let graph_parent = geom.containment_graph.get_parent(child);
        if graph_parent != parent {
            let name =
                |p: Option<usize>| p.map_or("the medium".to_string(), |i| format!("shape {i}"));
            anyhow::bail!(
                "shape {child} lies inside {}, but the bounding-box containment gives {}",
                name(parent),
                name(graph_parent)
            );
        }
    }

    let mut warnings = Vec::new();
    if topologies.iter().any(|t| !t.is_outward_wound()) {
        warnings.push(WINDING_WARNING.to_string());
    }
    Ok(warnings)
}
