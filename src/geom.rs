use crate::containment::{ContainmentGraph, AABB};
use crate::orientation::*;
use crate::settings::{self, CENTERED_GEOMETRY_TOLERANCE};
use anyhow::Result;
use geo::{Area, TriangulateEarcut};
use geo_types::{Coord, LineString, Polygon};
use log::warn;
use nalgebra::{self as na, Complex, Isometry3, Matrix4, Point3, Vector3, Vector4};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
#[cfg(feature = "stub-gen")]
use pyo3_stub_gen::derive::*;
use std::path::Path;
use tobj::{self, Model};

#[cfg(test)]
mod tests {

    use super::*;
    use crate::settings::DEFAULT_PARTICLE_REFR_INDEX;
    use geo::BooleanOps;
    use geo_types::{Coord, LineString, Polygon};

    /// Test geometries don't care about refractive index — broadcast a default.
    fn ri() -> Vec<Complex<f32>> {
        vec![DEFAULT_PARTICLE_REFR_INDEX]
    }

    #[test]
    fn earcut_xy() {
        // the face of examples/data/plane_xy.obj (an open surface, which load refuses)
        let face = Face::new_simple(
            vec![
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
            ],
            Some(0),
            None,
        )
        .unwrap();
        assert_eq!(face.data().exterior.len(), 4);
        assert_eq!(face.data().exterior[0], Point3::new(1.0, 1.0, 0.0));

        let triangles = Face::earcut(&face);

        assert_eq!(triangles.len(), 2);
        assert_eq!(triangles[0].data().normal, face.data().normal);
    }

    #[test]
    fn earcut_zy() {
        // the face of examples/data/plane_yz.obj (an open surface, which load refuses)
        let face = Face::new_simple(
            vec![
                Point3::new(0.0, 1.0, 1.0),
                Point3::new(0.0, 1.0, -1.0),
                Point3::new(0.0, -1.0, -1.0),
                Point3::new(0.0, -1.0, 1.0),
            ],
            Some(0),
            None,
        )
        .unwrap();
        assert_eq!(face.data().exterior.len(), 4);
        assert_eq!(face.data().exterior[0], Point3::new(0.0, 1.0, 1.0));

        let triangles = Face::earcut(&face);

        assert_eq!(triangles.len(), 2);
        assert_eq!(triangles[0].data().normal, face.data().normal);
    }

    #[test]
    fn rescale_hex() {
        let geoms = Geom::load("./examples/data/hex2.obj", ri()).unwrap();
        let mut geom = geoms[0].clone();
        let x_dim = geom.shapes[0].aabb.as_ref().unwrap().max.x
            - geom.shapes[0].aabb.as_ref().unwrap().min.x;

        geom.shapes[0].rescale(0.5);
        let rescaled_x_dim = geom.shapes[0].aabb.as_ref().unwrap().max.x
            - geom.shapes[0].aabb.as_ref().unwrap().min.x;

        assert!((rescaled_x_dim / x_dim - 0.5).abs() < 1e-6);
    }

    #[test]
    fn test_com() {
        let geoms = Geom::load("./examples/data/hex.obj", ri()).unwrap();
        let geom = geoms[0].clone();
        let com = geom.centre_of_mass();
        println!("{:?}", com);
        assert!(com.coords.norm() < 1e-6);
        assert!(geom.is_centered().is_ok());

        let geoms = Geom::load("./examples/data/multiple2.obj", ri()).unwrap();
        let geom = geoms[0].clone();
        let com = geom.centre_of_mass();
        println!("{:?}", com);
        assert!(com.coords.norm() < 1e-6);
        assert!(geom.is_centered().is_ok());

        let geoms = Geom::load("./examples/data/multiple3.obj", ri()).unwrap();
        let geom = geoms[0].clone();
        let com = geom.centre_of_mass();
        println!("{:?}", com);
        assert!(com.coords.norm() - 5.0 < 1e-6);
        assert!(com.y.abs() - 5.0 < 1e-6);
        assert!(com.z.abs() < 1e-6);
        assert!(geom.is_centered().is_err());

        let mut recentred = geom.clone();
        recentred.recentre();
        let com = recentred.centre_of_mass();
        println!("{:?}", com);
        assert!(com.coords.norm() < 1e-6);
        assert!(recentred.is_centered().is_ok());
    }

    #[test]
    fn load_hex_shape() {
        let shape = &Geom::load("./examples/data/hex.obj", ri()).unwrap()[0].shapes[0];
        assert_eq!(shape.num_faces, 8);
        assert_eq!(shape.num_vertices, 12);
        match &shape.faces[0] {
            Face::Simple(data) => {
                assert_eq!(data.exterior[0].x, -0.0);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }
        match &shape.faces[4] {
            Face::Simple(data) => {
                assert_eq!(data.exterior[0].x, -4.330127);
                assert_eq!(data.exterior[4].z, 5.0);
                assert_eq!(data.num_vertices, 6);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }

        let geoms = Geom::load("./examples/data/hex.obj", ri()).unwrap();
        let geom = geoms[0].clone();
        assert_eq!(geom.num_shapes, 1);
        assert_eq!(geom.shapes[0].num_faces, 8);
        assert_eq!(geom.shapes[0].num_vertices, 12);
        match &geom.shapes[0].faces[0] {
            Face::Simple(data) => {
                assert_eq!(data.exterior[0].x, -0.0);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }
        match &geom.shapes[0].faces[4] {
            Face::Simple(data) => {
                assert_eq!(data.exterior[0].x, -4.330127);
                assert_eq!(data.exterior[4].z, 5.0);
                assert_eq!(data.num_vertices, 6);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }
    }

    #[test]
    fn load_multiple_geom() {
        let geoms = Geom::load("./examples/data/multiple.obj", ri()).unwrap();
        let geom = geoms[0].clone();

        assert_eq!(geom.num_shapes, 2);
        assert_eq!(geom.shapes[0].num_faces, 8);
        assert_eq!(geom.shapes[0].num_vertices, 12);
        match &geom.shapes[0].faces[4] {
            Face::Simple(data) => {
                assert_eq!(data.num_vertices, 6);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }

        assert_eq!(geom.shapes[1].num_faces, 8);
        assert_eq!(geom.shapes[1].num_vertices, 12);
        match &geom.shapes[1].faces[4] {
            Face::Simple(data) => {
                assert_eq!(data.num_vertices, 6);
            }
            Face::Complex { .. } => {
                panic!();
            }
        }
    }

    #[test]
    fn polygon_clip() {
        let shape = &Geom::load("./examples/data/hex2.obj", ri()).unwrap()[0].shapes[0];

        let face1 = &shape.faces[4];
        let face2 = &shape.faces[7];

        let mut exterior = Vec::new();
        match face1 {
            Face::Simple(data) => {
                for vertex in &data.exterior {
                    exterior.push(Coord {
                        x: vertex.x,
                        y: vertex.y,
                    });
                }
            }
            Face::Complex { .. } => {
                panic!();
            }
        }
        exterior.reverse();
        let subject = Polygon::new(LineString(exterior), vec![]);

        let mut exterior = Vec::new();
        match face2 {
            Face::Simple(data) => {
                for vertex in &data.exterior {
                    exterior.push(Coord {
                        x: vertex.x,
                        y: vertex.y,
                    });
                }
            }
            Face::Complex { .. } => {
                panic!();
            }
        }

        let clip = Polygon::new(LineString(exterior), vec![]);

        let result = subject.intersection(&clip);

        assert!(!result.0.is_empty());
    }

    #[test]
    fn shape_within() {
        let geoms = &Geom::load("./examples/data/cubes.obj", ri()).unwrap();
        let geom = geoms[0].clone();

        assert_eq!(geom.num_shapes, 6);
        assert!(geom.shapes[1].is_within(&geom, Some(0)));
        assert!(!geom.shapes[2].is_within(&geom, Some(1)));
        assert!(!geom.shapes[1].is_within(&geom, Some(2)));
        assert!(geom.shapes[3].is_within(&geom, Some(0)));
        assert!(geom.shapes[3].is_within(&geom, Some(1)));
        assert!(!geom.shapes[4].is_within(&geom, Some(0)));
        assert!(geom.shapes[5].is_within(&geom, Some(3)));
    }
}

trait Coord3Extensions {
    fn projected_z(&self, plane: &Plane) -> f32;
}
impl Coord3Extensions for Coord<f32> {
    /// Returns the z-coordinate of a `Coord` projected onto a plane in 3D
    fn projected_z(&self, plane: &Plane) -> f32 {
        -(plane.normal.x * self.x + plane.normal.y * self.y + plane.offset) / plane.normal.z
    }
}

pub trait PolygonExtensions {
    fn project(&self, plane: &Plane) -> Result<Face>;
}

impl PolygonExtensions for Polygon<f32> {
    /// Projects the xy coordinates of a polygon onto a plane in 3D
    ///  the last vertex, which is a duplicate of the first
    fn project(&self, plane: &Plane) -> Result<Face> {
        let area = self.unsigned_area() / plane.normal.z.abs();

        // condition to enforce that all normals point outwards,
        // assuming the initial planes were correctly oriented
        let reverse = if plane.normal.z < 0.0 { true } else { false };

        let project_coords = |coords: &Vec<Coord<f32>>| -> Vec<Point3<f32>> {
            coords
                .iter()
                .take(coords.len() - 1)
                .map(|coord| Point3::new(coord.x, coord.y, coord.projected_z(plane)))
                .collect()
        };

        let mut exterior = project_coords(&self.exterior().0);
        if reverse {
            exterior.reverse()
        }

        if self.interiors().is_empty() {
            let mut face = Face::new_simple(exterior, None, None)?;
            face.set_area(area);
            Ok(face)
        } else {
            let mut interiors: Vec<_> = self
                .interiors()
                .iter()
                .rev()
                .map(|interior| project_coords(&interior.0))
                .collect();
            if reverse {
                interiors.iter_mut().for_each(|interior| interior.reverse());
            }
            let mut face = Face::new_complex(exterior, interiors, None)?;
            face.set_area(area);
            Ok(face)
        }
    }
}

trait Point3Extensions {
    fn transform(&mut self, model_view: &Matrix4<f32>) -> Result<()>;
    fn to_xy(&self) -> Coord<f32>;
}

impl Point3Extensions for Point3<f32> {
    /// Transforms a Point3 type to another coordinate system.
    fn transform(&mut self, model_view: &Matrix4<f32>) -> Result<()> {
        let vertex4 = Vector4::new(self.x, self.y, self.z, 1.0);
        let projected_vertex = model_view * vertex4;
        self.x = projected_vertex.x;
        self.y = projected_vertex.y;
        self.z = projected_vertex.z;

        Ok(())
    }

    fn to_xy(&self) -> Coord<f32> {
        Coord {
            x: self.x,
            y: self.y,
        }
    }
}

/// Represents a plane, defined by a normal and an offset value.
/// Each component of the normal corresponds to a, b, c, respectively.
/// The offset value corresponds to d.
/// The plane is then defined by `ax + by + cz + d = 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct Plane {
    pub normal: Vector3<f32>,
    pub offset: f32,
}

/// World → view transform that aligns `prop` with the -z axis. This is the
/// same convention used by the near-field clipping algorithm: after the
/// transform is applied to a scene, anything moving along `prop` in the
/// world is moving along -z in the transformed frame, which makes 2D
/// polygon clipping in xy straightforward.
pub fn look_along(prop: Vector3<f32>) -> Matrix4<f32> {
    let model = Isometry3::new(Vector3::zeros(), na::zero());
    let origin = Point3::origin();
    let target = Point3::new(prop.x, prop.y, prop.z);
    let up: Vector3<f32> = if prop.cross(&Vector3::y()).norm() < settings::COLINEAR_THRESHOLD {
        Vector3::x()
    } else {
        Vector3::y()
    };
    let view = Isometry3::look_at_rh(&origin, &target, &up);
    (view * model).to_homogeneous()
}

/// Represents a closed line of exterior points of a polygon 3D.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceData {
    pub exterior: Vec<Point3<f32>>,           // List of exterior vertices
    pub exterior_indices: Option<Vec<usize>>, // List of exterior vertex indices
    pub normal: Vector3<f32>,                 // Normal vector of the facet
    pub midpoint: Point3<f32>,                // Midpoint
    pub num_vertices: usize,                  // Number of vertices
    pub area: Option<f32>,                    // Unsigned area
    pub shape_id: Option<usize>,              // An optional parent shape id number
    /// Index of the mesh face within its shape; fragments of a face keep it,
    /// so a beam on a fragment does not meet the face it sits on.
    pub face_id: Option<usize>,
}

impl FaceData {
    pub fn new(
        vertices: Vec<Point3<f32>>,
        shape_id: Option<usize>,
        indices: Option<Vec<usize>>,
    ) -> Result<Self> {
        let vertices = vertices.clone();
        let num_vertices = vertices.len();

        let mut face = Self {
            exterior: vertices,
            exterior_indices: indices,
            num_vertices,
            normal: Vector3::zeros(),
            midpoint: Point3::origin(),
            area: None, // compute as needed
            shape_id,
            face_id: None,
        };

        face.set_midpoint();
        face.set_normal()?; // midpoint should be set first
        face.compute_area();

        Ok(face)
    }

    /// Compute the normal vector for the face.
    ///
    /// Newell's method: the sum of v_i x v_(i+1) over all edges is twice the
    /// vector area of the polygon, so its direction follows the winding for any
    /// simple planar polygon, convex or not.
    pub fn set_normal(&mut self) -> Result<()> {
        let vertices = &self.exterior;

        if vertices.len() < 3 {
            return Err(anyhow::anyhow!(
                "Not enough vertices to compute the normal."
            ));
        }

        // centre on a vertex to keep the sum well conditioned
        let origin = vertices[0];
        let mut normal = Vector3::zeros();
        for (a, b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
            normal += (a - origin).cross(&(b - origin));
        }

        if normal.magnitude() == 0.0 {
            return Err(anyhow::anyhow!(
                "Degenerate face detected; the polygon has zero vector area: {:?}",
                self
            ));
        }

        self.normal = normal.normalize();
        Ok(())
    }

    /// Compute the midpoint of the facet.
    pub fn set_midpoint(&mut self) {
        let vertices = &self.exterior;
        let len = vertices.len() as f32;
        // let mut mid = vertices.iter().copied();
        let mut sum: Point3<f32> = vertices
            .iter()
            .fold(Point3::origin(), |acc, point| acc + point.coords);

        sum /= len;

        self.midpoint = sum;
    }

    /// Computes the plane containing the face.
    /// The components of the normal are a, b, and c, and the offset is d,
    /// such that ax + by + cz + d = 0
    pub fn plane(&self) -> Plane {
        Plane {
            normal: self.normal,
            offset: -self.normal.dot(&self.exterior[0].coords),
        }
    }

    /// Compute the face area by projecting vertices along the face normal
    /// onto a local 2D basis.
    pub fn compute_area(&mut self) {
        let ref_vec = if self.normal.x.abs() < 0.9 {
            Vector3::x()
        } else {
            Vector3::y()
        };
        let u = self.normal.cross(&ref_vec).normalize();
        let v = self.normal.cross(&u);

        let coords: Vec<Coord<f32>> = self
            .exterior
            .iter()
            .map(|p| Coord {
                x: p.coords.dot(&u),
                y: p.coords.dot(&v),
            })
            .collect();

        let polygon = Polygon::new(LineString(coords), vec![]);
        self.area = Some(polygon.unsigned_area());
    }

    /// Computes the z-distance from one facet to another.
    /// This is defined as the dot product of the position vector between
    ///     their centroids and a given projection vector.
    #[allow(dead_code)]
    fn z_distance(&self, other: &FaceData, proj: &Vector3<f32>) -> f32 {
        let vec = &other.midpoint - &self.midpoint;
        vec.dot(&proj)
    }

    /// Returns a new FaceData with reversed vertex order and flipped normal.
    pub fn flipped(&self) -> Result<Self> {
        // let mut reversed_verts = self.exterior.clone();
        let vertices = self.exterior.clone();
        // reversed_verts.reverse();
        let reversed_indices = self.exterior_indices.as_ref().map(|indices| {
            let mut rev = indices.clone();
            rev.reverse();
            rev
        });
        // let indices = self.exterior_indices.clone();
        let mut flipped = FaceData::new(vertices, self.shape_id, reversed_indices)?;
        // also manually flip the normal
        flipped.normal = -self.normal;
        flipped.area = self.area;
        flipped.face_id = self.face_id;
        Ok(flipped)
    }

    /// Returns the minimum value of the vertices in a `FaceData` along the
    /// specified dimension.
    pub fn vert_min(&self, dim: usize) -> Result<f32> {
        if dim > 2 {
            return Err(anyhow::anyhow!("Dimension must be 0, 1, or 2"));
        }

        let min = self
            .exterior
            .iter()
            .map(|v| v[dim])
            .collect::<Vec<f32>>()
            .into_iter()
            .reduce(f32::min);

        match min {
            Some(val) => Ok(val),
            None => Err(anyhow::anyhow!("No vertices found")), // Handle the case where vertices is empty
        }
    }

    /// Returns the maximum value of the vertices in a `FaceData` along the
    /// specified dimension.
    pub fn vert_max(&self, dim: usize) -> Result<f32> {
        if dim > 2 {
            return Err(anyhow::anyhow!("Dimension must be 0, 1, or 2"));
        }

        let min = self
            .exterior
            .iter()
            .map(|v| v[dim])
            .collect::<Vec<f32>>()
            .into_iter()
            .reduce(f32::max);

        match min {
            Some(val) => Ok(val),
            None => Err(anyhow::anyhow!("No vertices found")), // Handle the case where vertices is empty
        }
    }

    /// Computes the maximum z-distance to the vertices of another.
    /// This is defined as the lowest vertex in the subject to the highest
    /// vertex in the other.
    /// This is used to determine if any part of the other is visible along
    /// the projection direction, in which case the result is positive
    pub fn z_max(&self, other: &FaceData, proj: &Vector3<f32>) -> f32 {
        let lowest = self
            .exterior
            .iter()
            .map(|v| v.coords.dot(&proj))
            .collect::<Vec<f32>>()
            .into_iter()
            .reduce(f32::min)
            .unwrap();

        let highest = other
            .exterior
            .iter()
            .map(|v| v.coords.dot(&proj))
            .collect::<Vec<f32>>()
            .into_iter()
            .reduce(f32::max)
            .unwrap();

        highest - lowest
    }
    /// Determines if all vertices of a Face are in front of the plane
    /// of another Face.
    pub fn is_in_front_of(&self, face: &FaceData) -> bool {
        let origin = face.exterior[0]; // choose point in plane of face
        for point in &self.exterior {
            let vector = point - origin;
            if vector.dot(&face.normal) > 0.05 {
                // if point is not above the plane
                return false;
            }
        }
        true
    }

    /// Transforms a Face in place using a `nalgebra` matrix transformation.
    pub fn transform(&mut self, model_view: &Matrix4<f32>) -> Result<()> {
        for point in &mut self.exterior {
            point.transform(model_view)?;
        }
        self.set_midpoint();
        self.set_normal()
    }

    /// Determine if a Face intersects itself using the exterior vertices.
    pub fn self_intersects(&self) -> bool {
        let vertices = &self.exterior;
        let n = vertices.len();

        // Need at least 4 vertices for self-intersection
        if n < 4 {
            return false;
        }

        // Check each pair of non-adjacent edges for intersection
        for i in 0..n {
            let i_next = (i + 1) % n;
            let edge1_start = &vertices[i];
            let edge1_end = &vertices[i_next];

            // Start j at i+2 to avoid adjacent edges
            for j in (i + 2)..n {
                // Skip if this would create adjacent edges
                if j == n - 1 && i == 0 {
                    continue;
                }

                let j_next = (j + 1) % n;
                // Also skip if edges would be adjacent
                if j_next == i {
                    continue;
                }

                let edge2_start = &vertices[j];
                let edge2_end = &vertices[j_next];

                // Check if these two edges intersect in 3D
                if Self::segments_intersect_3d(edge1_start, edge1_end, edge2_start, edge2_end) {
                    return true;
                }
            }
        }

        false
    }

    // Helper function to check if two line segments intersect in 3D
    fn segments_intersect_3d(
        p1: &Point3<f32>,
        p2: &Point3<f32>,
        p3: &Point3<f32>,
        p4: &Point3<f32>,
    ) -> bool {
        // Convert points to vectors for calculations
        let p13 = p3 - p1;
        let p43 = p3 - p4;
        let p21 = p1 - p2;

        // Check if lines are parallel
        let d1343 = p13.x * p43.x + p13.y * p43.y + p13.z * p43.z;
        let d4321 = p43.x * p21.x + p43.y * p21.y + p43.z * p21.z;
        let d1321 = p13.x * p21.x + p13.y * p21.y + p13.z * p21.z;
        let d4343 = p43.x * p43.x + p43.y * p43.y + p43.z * p43.z;
        let d2121 = p21.x * p21.x + p21.y * p21.y + p21.z * p21.z;

        let denom = d2121 * d4343 - d4321 * d4321;

        // If denominator is close to 0, lines are parallel
        if denom.abs() < settings::COLINEAR_THRESHOLD {
            return false;
        }

        let numer = d1343 * d4321 - d1321 * d4343;

        let mua = numer / denom;
        let mub = (d1343 + d4321 * mua) / d4343;

        // Check if intersection point is within both line segments
        if mua >= 0.0 && mua <= 1.0 && mub >= 0.0 && mub <= 1.0 {
            // Calculate intersection point
            let pa = Point3::new(
                p1.x + mua * (p2.x - p1.x),
                p1.y + mua * (p2.y - p1.y),
                p1.z + mua * (p2.z - p1.z),
            );

            let pb = Point3::new(
                p3.x + mub * (p4.x - p3.x),
                p3.y + mub * (p4.y - p3.y),
                p3.z + mub * (p4.z - p3.z),
            );

            // Check if intersection points are close enough
            let dist = (pa - pb).norm();
            return dist < settings::VEC_LENGTH_THRESHOLD;
        }

        false
    }

    /// Determine if a Face is convex by projecting it onto a suitable 2D plane
    /// and checking the convexity of the resulting polygon.
    pub fn is_convex(&self) -> bool {
        let vertices = &self.exterior;
        let n = vertices.len();

        // Need at least 3 vertices for a valid polygon
        if n < 3 {
            return true; // Technically, a line or point is trivially convex
        }

        // Find the best projection plane based on the face normal
        let abs_normal = Vector3::new(
            self.normal.x.abs(),
            self.normal.y.abs(),
            self.normal.z.abs(),
        );

        // We'll project the face onto the plane where the normal has the largest component
        let (i1, i2) = if abs_normal.x >= abs_normal.y && abs_normal.x >= abs_normal.z {
            // Project onto YZ plane
            (1, 2) // Use Y and Z coordinates
        } else if abs_normal.y >= abs_normal.x && abs_normal.y >= abs_normal.z {
            // Project onto XZ plane
            (0, 2) // Use X and Z coordinates
        } else {
            // Project onto XY plane
            (0, 1) // Use X and Y coordinates
        };

        // Check convexity using the cross product method
        // A polygon is convex if all cross products of consecutive edges have the same sign
        let mut sign = 0; // 0 = uninitialized, 1 = positive, -1 = negative

        for i in 0..n {
            let p1 = &vertices[i];
            let p2 = &vertices[(i + 1) % n];
            let p3 = &vertices[(i + 2) % n];

            // Form 2D vectors for two consecutive edges
            let v1 = [p2[i1] - p1[i1], p2[i2] - p1[i2]];
            let v2 = [p3[i1] - p2[i1], p3[i2] - p2[i2]];

            // Compute the 2D cross product
            let cross = v1[0] * v2[1] - v1[1] * v2[0];

            // If cross product is close to zero, these points are collinear
            if cross.abs() < settings::COLINEAR_THRESHOLD {
                continue;
            }

            // Initialize sign with first non-zero cross product
            if sign == 0 {
                sign = if cross > 0.0 { 1 } else { -1 };
            } else if (cross > 0.0 && sign < 0) || (cross < 0.0 && sign > 0) {
                // If sign changes, the polygon is not convex
                return false;
            }
        }

        // If we reach here, the polygon is convex
        true
    }
}

/// An enum for 2 different types of polygon in 3D.
/// `Face::Simple` represents a polygon with only exterior vertices.
/// `Face::Complex` represents a polygon that may also contain interior vertices (holes).
#[derive(Debug, Clone, PartialEq)]
pub enum Face {
    Simple(FaceData),
    Complex {
        data: FaceData,
        interiors: Vec<Vec<Point3<f32>>>,
    },
}

impl Face {
    pub fn new_simple(
        exterior: Vec<Point3<f32>>,
        parent_id: Option<usize>,
        indices: Option<Vec<usize>>,
    ) -> Result<Self> {
        Ok(Face::Simple(FaceData::new(exterior, parent_id, indices)?))
    }

    /// Get a reference to the exterior vertices of the face
    pub fn exterior_ref(&self) -> &[Point3<f32>] {
        match self {
            Face::Simple(data) => &data.exterior,
            Face::Complex { data, .. } => &data.exterior,
        }
    }

    pub fn new_complex(
        exterior: Vec<Point3<f32>>,
        interiors: Vec<Vec<Point3<f32>>>,
        parent_id: Option<usize>,
    ) -> Result<Self> {
        Ok(Face::Complex {
            data: FaceData::new(exterior, parent_id, None)?,
            interiors,
        })
    }

    /// Transform a `Face` to another coordinate system.
    pub fn transform(&mut self, model_view: &Matrix4<f32>) -> Result<()> {
        match self {
            Face::Simple(data) => data.transform(model_view),
            Face::Complex { data, interiors } => {
                data.transform(model_view)?;

                for interior in interiors {
                    for point in interior {
                        point.transform(model_view)?;
                    }
                }
                Ok(())
            }
        }
    }

    pub fn midpoint(&self) -> Point3<f32> {
        match self {
            Face::Simple(data) => data.midpoint,
            Face::Complex { data, .. } => data.midpoint,
        }
    }

    /// Returns a new Face with reversed vertex order and flipped normal.
    pub fn flipped(&self) -> Result<Self> {
        match self {
            Face::Simple(data) => Ok(Face::Simple(data.flipped()?)),
            Face::Complex { data, interiors } => Ok(Face::Complex {
                data: data.flipped()?,
                interiors: interiors.clone(),
            }),
        }
    }

    pub fn to_polygon(&self) -> Polygon<f32> {
        match self {
            Face::Simple(data) => {
                let mut exterior = Vec::new();
                for vertex in &data.exterior {
                    exterior.push(vertex.to_xy());
                }
                // exterior.reverse();
                Polygon::new(LineString(exterior), vec![])
            }
            Face::Complex { data, interiors } => {
                let mut exterior = Vec::new();
                for vertex in &data.exterior {
                    exterior.push(vertex.to_xy());
                }
                // exterior.reverse();
                let mut holes = Vec::new();
                for interior in interiors {
                    let mut hole = Vec::new();
                    for vertex in interior {
                        hole.push(vertex.to_xy());
                    }
                    holes.push(LineString(hole));
                }
                Polygon::new(LineString(exterior), holes)
            }
        }
    }

    pub fn plane(&self) -> Plane {
        match self {
            Face::Simple(data) => data.plane(),
            Face::Complex { data, .. } => data.plane(),
        }
    }

    /// Setter for the area of a `Face`.
    pub fn set_area(&mut self, area: f32) {
        match self {
            Face::Simple(data) => data.area = Some(area),
            Face::Complex { data, .. } => data.area = Some(area),
        }
    }

    /// Compute and store the face area by projecting vertices along the face
    /// normal onto a local 2D basis.
    pub fn compute_area(&mut self) {
        match self {
            Face::Simple(data) => data.compute_area(),
            Face::Complex { data, .. } => data.compute_area(),
        }
    }

    // /// Creates a `Face` struct from a `Polygon`
    // fn from_polygon(polygon: &Polygon<f32>) -> Result<Self> {
    //     // do the exterior
    //     let mut exterior = Vec::new();
    //     for coord in polygon
    //         .exterior()
    //         .0
    //         .iter()
    //         .take(polygon.exterior().0.len() - 1)
    //     {
    //         exterior.push(Point3::new(coord.x, coord.y, 0.0));
    //     }

    //     if polygon.interiors().is_empty() {
    //         let mut face = Face::new_simple(exterior, None)?;
    //         if let Face::Simple(ref mut data) = face {
    //             data.area = Some(polygon.unsigned_area());
    //         }
    //         Ok(face)
    //     } else {
    //         let mut interiors = Vec::new();
    //         for interior in polygon.interiors() {
    //             let mut vertices = Vec::new();
    //             for coord in interior.0.iter().take(interior.0.len() - 1) {
    //                 vertices.push(Point3::new(coord.x, coord.y, 0.0));
    //             }
    //             interiors.push(vertices);
    //         }
    //         let mut face = Face::new_complex(exterior, interiors, None)?;
    //         if let Face::Complex { ref mut data, .. } = face {
    //             data.area = Some(polygon.unsigned_area());
    //         }
    //         Ok(face)
    //     }
    // }

    pub fn data(&self) -> &FaceData {
        match self {
            Face::Simple(data) => data,
            Face::Complex { data, .. } => data,
        }
    }

    pub fn data_mut(&mut self) -> &mut FaceData {
        match self {
            Face::Simple(data) => data,
            Face::Complex { data, .. } => data,
        }
    }

    pub fn earcut(face: &Face) -> Vec<Face> {
        let mut face = face.clone();
        // use nalgebra to get transform to xy plane
        let model = Isometry3::new(Vector3::zeros(), na::zero()); // do some sort of projection - set to nothing
        let origin = Point3::origin(); // camera location

        let target = Point3::new(
            face.data().normal.x,
            face.data().normal.y,
            face.data().normal.z,
        ); // projection direction, defines negative z-axis in new coords

        let up: Vector3<f32> =
            if face.data().normal.cross(&Vector3::y()).norm() < settings::COLINEAR_THRESHOLD {
                Vector3::x()
            } else {
                Vector3::y()
            };

        let view = Isometry3::look_at_rh(&origin, &target, &up);

        let transform = (view * model).to_homogeneous(); // transform to clipping system
        let itransform = transform.try_inverse().unwrap(); // inverse transform

        face.transform(&transform).unwrap();
        let poly = face.to_polygon();
        let triangles = poly.earcut_triangles();
        let outputs = triangles
            .iter()
            .filter_map(|tri| {
                let poly = tri.to_polygon();

                let mut face = match poly.project(&face.plane()) {
                    Ok(face) => face,
                    Err(_) => return None,
                };
                face.data_mut().exterior.reverse();

                if let Err(_) = face.transform(&itransform) {
                    return None;
                }

                Some(face)
            })
            .collect();

        outputs
    }
}

/// Represents a 3D surface mesh.
#[cfg_attr(feature = "stub-gen", gen_stub_pyclass)]
#[pyclass(module = "goad._goad")]
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    pub vertices: Vec<Point3<f32>>, // List of all vertices in the mesh
    pub num_vertices: usize,        // Number of vertices in the mesh
    pub faces: Vec<Face>,           // List of all facets in the mesh
    pub num_faces: usize,           // Number of facets in the mesh
    pub refr_index: Complex<f32>,   // Refractive index of this shape
    pub id: Option<usize>,          // an id number
    pub parent_id: Option<usize>,   // An optional parent shape index, which encompasses this one
    pub aabb: Option<AABB>,         // axis-aligned bounding box
}

impl Shape {
    pub fn new(id: Option<usize>, parent_id: Option<usize>, refr_index: Complex<f32>) -> Self {
        Self {
            vertices: Vec::new(),
            num_vertices: 0,
            faces: Vec::new(),
            num_faces: 0,
            refr_index,
            id,
            parent_id,
            aabb: None,
        }
    }

    fn from_model(model: Model, id: Option<usize>, refr_index: Complex<f32>) -> Result<Shape> {
        let mesh = &model.mesh;

        let vertices = mesh
            .positions
            .chunks_exact(3)
            .map(|v| Point3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect::<Vec<_>>();

        let mut shape = Shape::new(id, None, refr_index); // parent is resolved later when containment graph is constructed
        shape.num_vertices = vertices.len();
        shape.vertices = vertices;

        let face_arities = if mesh.face_arities.is_empty() {
            vec![3; mesh.indices.len() / 3]
        } else {
            mesh.face_arities.clone()
        };

        let mut next_face = 0;
        for arity in face_arities {
            let end = next_face + arity as usize;
            let face_indices = &mesh.indices[next_face..end];

            // Convert face indices to usize
            let usize_indices: Vec<usize> = face_indices.iter().map(|&i| i as usize).collect();

            let face_vertices: Vec<_> = usize_indices.iter().map(|&i| shape.vertices[i]).collect();
            match Face::new_simple(face_vertices, id, Some(usize_indices)) {
                Ok(mut face) => {
                    face.data_mut().face_id = Some(shape.faces.len());
                    shape.add_face(face)
                }
                Err(err) => log::warn!("skipping face (possibly degenerate) with error: {}", err),
            }

            next_face = end;
        }

        shape.set_aabb();

        Ok(shape)
    }

    pub fn set_aabb(&mut self) {
        let (min, max) = self.vertices.iter().fold(
            ([f32::INFINITY; 3], [-f32::INFINITY; 3]),
            |(min_acc, max_acc), v| {
                (
                    [
                        min_acc[0].min(v[0]),
                        min_acc[1].min(v[1]),
                        min_acc[2].min(v[2]),
                    ],
                    [
                        max_acc[0].max(v[0]),
                        max_acc[1].max(v[1]),
                        max_acc[2].max(v[2]),
                    ],
                )
            },
        );

        let min = Point3::from(min);
        let max = Point3::from(max);

        self.aabb = Some(AABB { min, max });
    }

    pub fn rescale(&mut self, scale: f32) {
        for vertex in &mut self.vertices {
            vertex.coords *= scale;
        }
        for face in self.faces.iter_mut() {
            for vertex in face.data_mut().exterior.iter_mut() {
                vertex.coords *= scale;
            }
        }
        self.set_aabb(); // recompute axis-aligned bounding box
    }

    /// Adds a vertex to the mesh.
    pub fn add_vertex(&mut self, vertex: Point3<f32>) {
        self.vertices.push(vertex);
        self.num_vertices += 1;
    }

    /// Adds a facet to the mesh from a set of vertex indices.
    pub fn add_face(&mut self, face: Face) {
        self.faces.push(face);
        self.num_faces += 1;
    }

    pub fn transform(&mut self, transform: &Matrix4<f32>) -> Result<()> {
        for face in &mut self.faces {
            // Iterate mutably
            face.transform(transform)?; // Call the in-place project method
        }
        Ok(())
    }

    /// Determines if the axis-aligned bounding box of this shape contains
    /// that of another.
    pub fn contains(&self, other: &Shape) -> bool {
        match (&self.aabb, &other.aabb) {
            (Some(a), Some(b)) => (0..3).all(|i| b.min[i] > a.min[i] && a.max[i] > b.max[i]),
            (_, _) => false,
        }
    }

    /// determines if a shape in a geometry is inside another. Returns `true`
    /// if the two shapes have the same id.
    pub fn is_within(&self, geom: &Geom, other_id: Option<usize>) -> bool {
        if other_id.is_none() {
            return false;
        } else if other_id.unwrap() == self.id.unwrap() {
            return true;
        }

        // traverse up the parents:
        let mut current = self.id; // get current shape id
        while current.is_some() {
            // while current shape id exists
            let parent_id = geom.containment_graph.get_parent(current.unwrap()); // try to get parent id
            if parent_id == other_id {
                // if parent id matches
                return true; // other must contain this shape
            }

            current = parent_id; // else, move up and try again
        }
        false
    }
}

/// Python bindings for the `Shape` struct.
#[cfg_attr(feature = "stub-gen", gen_stub_pymethods)]
#[pymethods]
impl Shape {
    #[new]
    fn py_new(
        vertices: Vec<(f32, f32, f32)>,
        face_indices: Vec<Vec<usize>>,
        id: usize,
        refr_index: Complex<f32>,
    ) -> PyResult<Self> {
        let vertices = vertices
            .into_iter()
            .map(|(x, y, z)| Point3::new(x, y, z))
            .collect::<Vec<_>>();

        let mut shape = Shape::new(Some(id), None, refr_index);
        shape.num_vertices = vertices.len();
        shape.vertices = vertices;

        const BODGE_SHAPE_ID: usize = 0;

        for indices in face_indices {
            let face_vertices: Vec<_> = indices.into_iter().map(|i| shape.vertices[i]).collect();
            let mut face = Face::new_simple(face_vertices, Some(BODGE_SHAPE_ID), None)
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
            face.data_mut().face_id = Some(shape.faces.len());
            shape.add_face(face);
        }

        shape.set_aabb();

        Ok(shape)
    }

    /// Refractive index of this shape as a Python complex number.
    #[getter]
    fn get_refr_index(&self) -> Complex<f32> {
        self.refr_index
    }

    #[setter]
    fn set_refr_index(&mut self, value: Complex<f32>) {
        self.refr_index = value;
    }

    /// Shape id, if assigned.
    #[getter]
    fn get_id(&self) -> Option<usize> {
        self.id
    }

    fn __repr__(&self) -> String {
        let id = self
            .id
            .map(|i| i.to_string())
            .unwrap_or_else(|| "?".to_string());
        format!(
            "Shape(id={}, n={:.4}{:+.4}i, faces={}, vertices={})",
            id, self.refr_index.re, self.refr_index.im, self.num_faces, self.num_vertices
        )
    }
}

#[cfg_attr(feature = "stub-gen", gen_stub_pyclass)]
#[pyclass(module = "goad._goad")]
#[derive(Debug, Clone, PartialEq)]
pub struct Geom {
    pub shapes: Vec<Shape>,
    pub containment_graph: ContainmentGraph,
    pub num_shapes: usize,
    /// Warnings from the topology checks on load (`topology::validate`).
    pub load_warnings: Vec<String>,
}

impl Geom {
    pub fn load(filename: &str, refr_indices: Vec<Complex<f32>>) -> Result<Vec<Self>> {
        let path = Path::new(filename);
        let resolved_path = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir()?.join(path)
        };

        let mut geoms = vec![];

        if resolved_path.is_dir() {
            // Load all .obj files from directory, collecting failures
            let mut failed_files: Vec<(String, String)> = vec![];

            for entry in std::fs::read_dir(&resolved_path)? {
                let entry = entry?;
                if entry.path().extension() == Some(std::ffi::OsStr::new("obj")) {
                    let path_str = entry.path().display().to_string();
                    match load_geom(&path_str, refr_indices.clone()) {
                        Ok(geom) => geoms.push(geom),
                        Err(e) => failed_files.push((path_str, e.to_string())),
                    }
                }
            }

            // Refuse the directory if any file fails: skipping files silently
            // changes the ensemble (log warnings do not reach Python users).
            if !failed_files.is_empty() {
                return Err(anyhow::anyhow!(
                    "{}/{} geometry files failed to load:\n{}",
                    failed_files.len(),
                    failed_files.len() + geoms.len(),
                    failed_files
                        .iter()
                        .map(|(f, e)| format!("  {}: {}", f, e))
                        .collect::<Vec<_>>()
                        .join("\n")
                ));
            }
        } else if resolved_path.is_file() {
            // Load single file
            geoms.push(load_geom(
                &resolved_path.display().to_string(),
                refr_indices,
            )?);
        } else {
            return Err(anyhow::anyhow!(
                "Path is neither a file nor directory: {}",
                filename
            ));
        }

        Ok(geoms)
    }

    /// Loads one file that holds an open surface, such as a flat diffraction
    /// screen, without the topology checks. Only for tests of the diffraction
    /// and optical theorem code: beam tracing needs closed surfaces, so
    /// particles go through `Geom::load`.
    pub fn load_screen(filename: &str, refr_indices: Vec<Complex<f32>>) -> Result<Self> {
        build_geom(&filename.to_string(), refr_indices)
    }

    fn shapes_from_models(
        models: Vec<Model>,
        refr_indices: Vec<Complex<f32>>,
    ) -> Result<Vec<Shape>> {
        let resolved = resolve_refr_indices(refr_indices, models.len())?;
        models
            .into_iter()
            .zip(resolved)
            .enumerate()
            .map(|(i, (model, refr_index))| Shape::from_model(model, Some(i), refr_index))
            .collect()
    }

    pub fn transform(&mut self, transform: &Matrix4<f32>) -> Result<()> {
        for shape in &mut self.shapes {
            shape.transform(transform)?;
        }
        Ok(())
    }

    /// Mean over shapes of the mean of each shape's distinct vertex positions
    /// (summed in f64). Distinct positions make the centre the same for a
    /// mesh with shared vertices and one with a vertex list per face.
    pub fn centre_of_mass(&self) -> Point3<f32> {
        let mut centre = Vector3::<f64>::zeros();

        for shape in &self.shapes {
            let mut seen = std::collections::HashSet::new();
            let mut sum = Vector3::<f64>::zeros();
            for v in &shape.vertices {
                if seen.insert([(v.x + 0.0).to_bits(), (v.y + 0.0).to_bits(), (v.z + 0.0).to_bits()]) {
                    sum += Vector3::new(v.x as f64, v.y as f64, v.z as f64);
                }
            }
            centre += sum / seen.len() as f64;
        }

        let c = centre / self.num_shapes as f64;
        Point3::new(c.x as f32, c.y as f32, c.z as f32)
    }

    /// Returns the refractive outside a shape
    pub fn n_out(&self, shape_id: usize, medium_refr_index: Complex<f32>) -> Complex<f32> {
        self.containment_graph
            .get_parent(shape_id)
            .map_or(medium_refr_index, |parent_id| {
                self.shapes[parent_id].refr_index
            })
    }

    pub fn bounds(&self) -> (Point3<f32>, Point3<f32>) {
        let (min, max) = self.shapes.iter().fold(
            ([f32::INFINITY; 3], [-f32::INFINITY; 3]),
            |(min_acc, max_acc), shape| {
                let aabb = shape.aabb.as_ref().unwrap();
                (
                    [
                        min_acc[0].min(aabb.min[0]),
                        min_acc[1].min(aabb.min[1]),
                        min_acc[2].min(aabb.min[2]),
                    ],
                    [
                        max_acc[0].max(aabb.max[0]),
                        max_acc[1].max(aabb.max[1]),
                        max_acc[2].max(aabb.max[2]),
                    ],
                )
            },
        );

        (Point3::from(min), Point3::from(max))
    }

    /// Computes the scale factor that would be used to rescale the geometry
    /// so that the largest dimension is 1.0
    pub fn compute_scale_factor(&self) -> f32 {
        let bounds = self.bounds();
        let max_dim = bounds.1.iter().fold(0.0, |acc: f32, &x| acc.max(x));
        1.0 / max_dim
    }

    /// Validates the geometry to ensure all faces will work correctly after scaling
    fn validate(&self) -> Result<()> {
        // Compute the scale factor that will be applied
        let scale_factor = self.compute_scale_factor();

        // Validate each shape and face
        for (shape_idx, shape) in self.shapes.iter().enumerate() {
            for (face_idx, face) in shape.faces.iter().enumerate() {
                let vertices = face.exterior_ref();

                // Check that we have at least one valid vertex pair after scaling
                validate_vertex_pair_exists(vertices, scale_factor)
                    .map_err(|e| anyhow::anyhow!("Shape {} Face {}: {}", shape_idx, face_idx, e))?;

                // Check planarity for faces with >3 vertices
                if vertices.len() > 3 {
                    validate_planarity(vertices).map_err(|e| {
                        anyhow::anyhow!("Shape {} Face {}: {}", shape_idx, face_idx, e)
                    })?;
                }
            }
        }

        Ok(())
    }

    /// Returns the maximum dimension of the geometry: the largest pairwise
    /// distance between any two vertices across all shapes. Rotation
    /// invariant, and matches the intuitive "particle size" a user can
    /// quote without processing the mesh, e.g. tip-to-tip length.
    pub fn max_dimension(&self) -> f32 {
        let verts: Vec<&Point3<f32>> = self
            .shapes
            .iter()
            .flat_map(|shape| shape.vertices.iter())
            .collect();

        let mut max_sq = 0.0_f32;
        for i in 0..verts.len() {
            for j in (i + 1)..verts.len() {
                max_sq = max_sq.max((verts[j] - verts[i]).norm_squared());
            }
        }
        max_sq.sqrt()
    }

    /// Rescales the geometry. If `scale_in` is `Some(s)`, uses `s` directly;
    /// if `None`, computes the factor that maps the largest dimension to 1
    /// and writes it back through `scale_in` so the caller can record it.
    pub fn rescale(&mut self, scale_in: &mut Option<f32>) {
        let scale = scale_in.unwrap_or_else(|| self.compute_scale_factor());

        for shape in self.shapes.iter_mut() {
            shape.rescale(scale);
        }

        *scale_in = Some(scale);
    }

    /// Recentres the geometry so that the centre of mass is at the origin.
    /// This is done by translating all vertices in each shape and all copies of
    /// these vertices in the faces.
    pub fn recentre(&mut self) {
        let com = self.centre_of_mass();

        for shape in self.shapes.iter_mut() {
            for vertex in shape.vertices.iter_mut() {
                vertex.coords -= com.coords;
            }

            for face in shape.faces.iter_mut() {
                match face {
                    Face::Simple(data) => {
                        for vertex in data.exterior.iter_mut() {
                            vertex.coords -= com.coords;
                        }
                    }
                    Face::Complex { data, interiors } => {
                        for vertex in data.exterior.iter_mut() {
                            vertex.coords -= com.coords;
                        }

                        for interior in interiors.iter_mut() {
                            for vertex in interior.iter_mut() {
                                vertex.coords -= com.coords;
                            }
                        }
                    }
                }
            }
        }
    }

    pub fn is_centered(&self) -> Result<f32> {
        let val = self.centre_of_mass().coords.norm();
        if val < CENTERED_GEOMETRY_TOLERANCE {
            Ok(val)
        } else {
            Err(anyhow::anyhow!("Geometry is not centered: {}", val))
        }
    }

    /// Rotates the geometry by the Euler angles alpha, beta, and gamma (in degrees)
    /// Uses Mishchenko's Euler rotation matrix convention.
    pub fn euler_rotate(&mut self, euler: &Euler, convention: EulerConvention) -> Result<()> {
        if let Err(err) = self.is_centered() {
            log::warn!(
                "Geometry is not centered. Rotation may not be accurate. offset: {}",
                err
            );
        }

        let rotation = euler.rotation_matrix(convention);

        for shape in self.shapes.iter_mut() {
            for vertex in shape.vertices.iter_mut() {
                vertex.coords = rotation * vertex.coords;
            }

            for face in shape.faces.iter_mut() {
                match face {
                    Face::Simple(data) => {
                        data.midpoint = rotation * data.midpoint;
                        data.normal = rotation * data.normal;
                        for vertex in data.exterior.iter_mut() {
                            vertex.coords = rotation * vertex.coords;
                        }
                    }

                    Face::Complex { data, interiors } => {
                        for vertex in data.exterior.iter_mut() {
                            vertex.coords = rotation * vertex.coords;
                        }

                        for interior in interiors.iter_mut() {
                            for vertex in interior.iter_mut() {
                                vertex.coords = rotation * vertex.coords;
                            }
                        }
                    }
                }
            }
            shape.set_aabb();
        }

        Ok(())
    }

    /// Writes the geometry to a file in OBJ format.
    ///
    /// This function writes all shapes in the geometry to an OBJ file.
    /// It writes vertices, normals, and face indices for each shape.
    /// Note that Complex faces with interior holes are not supported and will cause a panic.
    pub fn write_obj<P: AsRef<Path>>(&self, filename: P) -> Result<()> {
        use std::fs::File;
        use std::io::{BufWriter, Write};

        let file = File::create(filename)?;
        let mut writer = BufWriter::new(file);

        writeln!(writer, "# OBJ file generated by GOAD")?;
        writeln!(writer, "# Total shapes: {}", self.num_shapes)?;

        for shape_idx in 0..self.num_shapes {
            let vertex_offset = 1; // OBJ indices start at 1
            let normal_offset = 1;
            let shape = &self.shapes[shape_idx];

            writeln!(writer, "g shape_{}", shape_idx)?;
            writeln!(writer, "# Shape ID: {:?}", shape.id)?;
            writeln!(
                writer,
                "# Refractive index: {} + {}i",
                shape.refr_index.re, shape.refr_index.im
            )?;

            // Write vertices
            for vertex in &shape.vertices {
                writeln!(writer, "v {} {} {}", vertex.x, vertex.y, vertex.z)?;
            }

            // Write normals from faces
            let mut normals = Vec::new();
            for face in &shape.faces {
                let normal = match face {
                    Face::Simple(data) => &data.normal,
                    Face::Complex { .. } => {
                        panic!("Complex faces with interior holes are not supported in OBJ export")
                    }
                };

                normals.push(normal);
                writeln!(writer, "vn {} {} {}", normal.x, normal.y, normal.z)?;
            }

            // Write faces (using vertex indices and normal indices)
            for (face_idx, face) in shape.faces.iter().enumerate() {
                match face {
                    Face::Simple(data) => {
                        write!(writer, "f")?;

                        // If we have explicit indices in the face data, use those
                        if let Some(indices) = &data.exterior_indices {
                            for &idx in indices {
                                write!(
                                    writer,
                                    " {}//{}",
                                    idx + vertex_offset,
                                    face_idx + normal_offset
                                )?;
                            }
                        } else {
                            // Otherwise find vertex indices by matching vertices
                            for vertex in &data.exterior {
                                // Find the index of this vertex in the shape's vertices
                                if let Some(idx) = shape.vertices.iter().position(|v| v == vertex) {
                                    write!(
                                        writer,
                                        " {}//{}",
                                        idx + vertex_offset,
                                        face_idx + normal_offset
                                    )?;
                                } else {
                                    return Err(anyhow::anyhow!(
                                        "Vertex not found in shape vertices"
                                    ));
                                }
                            }
                        }
                        writeln!(writer)?;
                    }
                    Face::Complex { .. } => {
                        panic!("Complex faces with interior holes are not supported in OBJ export");
                    }
                }
            }
        }

        Ok(())
    }

    /// Returns the shape indices directly contained by `parent_id` according
    /// to the containment graph (i.e. shapes whose immediate parent is
    /// `parent_id`).
    pub fn children_of(&self, parent_id: usize) -> Vec<usize> {
        (0..self.num_shapes)
            .filter(|&i| self.containment_graph.get_parent(i) == Some(parent_id))
            .collect()
    }

    /// Returns the shape indices with no parent in the containment graph.
    pub fn roots(&self) -> Vec<usize> {
        (0..self.num_shapes)
            .filter(|&i| self.containment_graph.get_parent(i).is_none())
            .collect()
    }

    /// Render the containment graph as an indented tree using box-drawing
    /// characters. The top line shows `medium`, then each root shape and
    /// (recursively) its contents.
    pub fn containment_tree_string(&self, medium: Complex<f32>) -> String {
        fn fmt_n(n: Complex<f32>) -> String {
            let sign = if n.im >= 0.0 { '+' } else { '-' };
            format!("{:.4} {} {:.4}i", n.re, sign, n.im.abs())
        }

        fn walk(out: &mut String, geom: &Geom, idx: usize, prefix: &str, is_last: bool) {
            let connector = if is_last { "└── " } else { "├── " };
            let n = geom.shapes[idx].refr_index;
            out.push_str(&format!(
                "{}{}shape {} : {}\n",
                prefix,
                connector,
                idx,
                fmt_n(n)
            ));
            let next_prefix = format!("{}{}", prefix, if is_last { "    " } else { "│   " });
            let kids = geom.children_of(idx);
            let last_kid = kids.len().saturating_sub(1);
            for (i, &kid) in kids.iter().enumerate() {
                walk(out, geom, kid, &next_prefix, i == last_kid);
            }
        }

        let mut out = format!("medium : {}\n", fmt_n(medium));
        let roots = self.roots();
        let last_root = roots.len().saturating_sub(1);
        for (i, &root) in roots.iter().enumerate() {
            walk(&mut out, self, root, "", i == last_root);
        }
        out
    }

    pub fn vector_scale(&mut self, scale: &Vec<f32>) {
        if scale.len() != 3 {
            panic!("Scale vector must have length 3");
        }

        let scale_vec = Vector3::new(scale[0], scale[1], scale[2]);

        for shape in self.shapes.iter_mut() {
            for vertex in shape.vertices.iter_mut() {
                vertex.coords.component_mul_assign(&scale_vec);
            }

            for face in shape.faces.iter_mut() {
                match face {
                    Face::Simple(data) => {
                        data.midpoint.coords.component_mul_assign(&scale_vec);
                        data.normal.component_mul_assign(&scale_vec);
                        data.normal.normalize_mut(); // Re-normalize after scaling

                        for vertex in data.exterior.iter_mut() {
                            vertex.coords.component_mul_assign(&scale_vec);
                        }
                    }

                    Face::Complex { data, interiors } => {
                        data.midpoint.coords.component_mul_assign(&scale_vec);
                        data.normal.component_mul_assign(&scale_vec);
                        data.normal.normalize_mut(); // Re-normalize after scaling

                        for vertex in data.exterior.iter_mut() {
                            vertex.coords.component_mul_assign(&scale_vec);
                        }

                        for interior in interiors.iter_mut() {
                            for vertex in interior.iter_mut() {
                                vertex.coords.component_mul_assign(&scale_vec);
                            }
                        }
                    }
                }
            }
            shape.set_aabb();
        }
    }
}

/// Resolves a user-supplied refractive-index list against a target shape count.
///
/// - Length equal to `num_shapes`: returned as-is, one entry per shape.
/// - Length 1: broadcast to all shapes (convenient for single-material geoms).
/// - Anything else: error.
pub fn resolve_refr_indices(
    refr_indices: Vec<Complex<f32>>,
    num_shapes: usize,
) -> Result<Vec<Complex<f32>>> {
    match refr_indices.len() {
        n if n == num_shapes => Ok(refr_indices),
        1 => Ok(vec![refr_indices[0]; num_shapes]),
        n => Err(anyhow::anyhow!(
            "refractive-index list length {} does not match {} shape(s); pass either one value (broadcast) or one per shape",
            n,
            num_shapes
        )),
    }
}

/// Load a single geometry and check its topology (`topology::validate`).
pub fn load_geom(
    resolved_filename: &String,
    refr_indices: Vec<Complex<f32>>,
) -> Result<Geom, anyhow::Error> {
    let mut geom = build_geom(resolved_filename, refr_indices)?;
    geom.load_warnings = crate::topology::validate(&geom)
        .map_err(|e| anyhow::anyhow!("invalid geometry in '{}': {}", resolved_filename, e))?;
    for warning in &geom.load_warnings {
        warn!("'{}': {}", resolved_filename, warning);
    }
    Ok(geom)
}

/// Read a geometry file into shapes and their containment graph, with the
/// face checks (`Geom::validate`) but without the topology checks.
fn build_geom(
    resolved_filename: &String,
    refr_indices: Vec<Complex<f32>>,
) -> Result<Geom, anyhow::Error> {
    let (models, _) = tobj::load_obj(&resolved_filename, &tobj::LoadOptions::default())
        .map_err(|e| anyhow::anyhow!("Failed to load OBJ file '{}': {}", resolved_filename, e))?;
    if models.is_empty() {
        return Err(anyhow::anyhow!("No models found in OBJ file"));
    }
    let shapes = Geom::shapes_from_models(models, refr_indices)?;
    let mut containment_graph = ContainmentGraph::new(shapes.len());
    let shapes_with_ids: Vec<_> = shapes
        .iter()
        .filter_map(|shape| {
            shape
                .id
                .map(|id| (id, shape))
                .or_else(|| panic!("Shape cannot be added to containment graph without an id"))
        })
        .collect();
    for (id_a, a) in &shapes_with_ids {
        for (id_b, b) in &shapes_with_ids {
            if id_a != id_b && a.contains(b) {
                containment_graph.set_parent(*id_b, *id_a);
            }
        }
    }
    let geom = Geom {
        num_shapes: shapes.len(),
        shapes,
        containment_graph,
        load_warnings: Vec::new(),
    };
    geom.validate()?;
    Ok(geom)
}

/// Python bindings for the `Geom` struct.
#[cfg_attr(feature = "stub-gen", gen_stub_pymethods)]
#[pymethods]
impl Geom {
    #[new]
    fn py_new(shapes: Vec<Shape>) -> Self {
        let num_shapes = shapes.len();
        let mut containment_graph = ContainmentGraph::new(num_shapes);

        // Ensure all shapes have valid IDs upfront
        let shapes_with_ids: Vec<_> = shapes
            .iter()
            .filter_map(|shape| {
                shape
                    .id
                    .map(|id| (id, shape))
                    .or_else(|| panic!("Shape cannot be added to containment graph without an id"))
            })
            .collect();

        // Iterate over distinct pairs of shapes
        for (id_a, a) in &shapes_with_ids {
            for (id_b, b) in &shapes_with_ids {
                if id_a != id_b && a.contains(b) {
                    containment_graph.set_parent(*id_b, *id_a);
                }
            }
        }

        Self {
            shapes,
            containment_graph,
            num_shapes,
            load_warnings: Vec::new(),
        }
    }

    /// Getter for the vertices of the first shape
    #[getter]
    fn get_first_shape_vertices(&self) -> Vec<(f32, f32, f32)> {
        self.shapes[0]
            .vertices
            .iter()
            .map(|v| (v.x, v.y, v.z))
            .collect()
    }

    /// Load geometry from an OBJ file (or a directory of OBJ files), assigning
    /// each shape a refractive index from `refr_indices`.
    ///
    /// `refr_indices` must either have one entry per shape in the loaded
    /// geometry, or a single entry that is broadcast to every shape.
    #[staticmethod]
    #[pyo3(name = "from_file")]
    fn py_from_file(
        py: Python<'_>,
        filename: &str,
        refr_indices: Vec<Complex<f32>>,
    ) -> PyResult<Vec<Self>> {
        let geoms = Geom::load(&filename.to_string(), refr_indices)
            .map_err(|err| PyErr::new::<PyRuntimeError, _>(err.to_string()))?;
        // log::warn does not reach Python users, so raise the load warnings there
        let category = py.get_type::<pyo3::exceptions::PyUserWarning>();
        let mut seen = std::collections::HashSet::new();
        for warning in geoms.iter().flat_map(|g| &g.load_warnings) {
            if seen.insert(warning) {
                let message = std::ffi::CString::new(format!("goad: {warning}"))
                    .expect("warning text has no NUL bytes");
                PyErr::warn(py, &category, &message, 1)?;
            }
        }
        Ok(geoms)
    }

    /// Number of shapes in the geometry.
    #[getter]
    fn get_num_shapes(&self) -> usize {
        self.num_shapes
    }

    /// All shapes (cloned). Mutating an element of this list does NOT update
    /// the parent Geom — use `set_refr_index(idx, n)` for that.
    #[getter]
    fn get_shapes(&self) -> Vec<Shape> {
        self.shapes.clone()
    }

    /// Refractive index of shape `idx` as a Python complex.
    #[pyo3(name = "refr_index")]
    fn py_refr_index(&self, idx: usize) -> PyResult<Complex<f32>> {
        self.shapes.get(idx).map(|s| s.refr_index).ok_or_else(|| {
            PyErr::new::<PyRuntimeError, _>(format!(
                "shape index {} out of range (num_shapes = {})",
                idx, self.num_shapes
            ))
        })
    }

    /// Set the refractive index of shape `idx` from a Python complex.
    #[pyo3(name = "set_refr_index")]
    fn py_set_refr_index(&mut self, idx: usize, value: Complex<f32>) -> PyResult<()> {
        let n = self.num_shapes;
        let shape = self.shapes.get_mut(idx).ok_or_else(|| {
            PyErr::new::<PyRuntimeError, _>(format!(
                "shape index {} out of range (num_shapes = {})",
                idx, n
            ))
        })?;
        shape.refr_index = value;
        Ok(())
    }

    /// Parent shape index for `shape_id` in the containment graph, if any.
    #[pyo3(name = "parent_of")]
    fn py_parent_of(&self, shape_id: usize) -> Option<usize> {
        self.containment_graph.get_parent(shape_id)
    }

    /// Shape indices directly contained by `parent_id`.
    #[pyo3(name = "children_of")]
    fn py_children_of(&self, parent_id: usize) -> Vec<usize> {
        self.children_of(parent_id)
    }

    /// Shape indices with no parent.
    #[pyo3(name = "roots")]
    fn py_roots(&self) -> Vec<usize> {
        self.roots()
    }

    /// Render the containment graph as an indented tree. `medium` defaults to
    /// vacuum (1+0j).
    #[pyo3(name = "containment_tree", signature = (medium = None))]
    fn py_containment_tree(&self, medium: Option<Complex<f32>>) -> String {
        let medium = medium.unwrap_or(Complex { re: 1.0, im: 0.0 });
        self.containment_tree_string(medium)
    }

    fn __repr__(&self) -> String {
        self.containment_tree_string(Complex { re: 1.0, im: 0.0 })
    }
}

/// Calculates, rather inaccurately, the center of mass of a set of vertices.
/// This is done by averaging the coordinates of all vertices.
/// This is not a true center of mass calculation, but it is sufficient for
/// most purposes in this application.
pub fn calculate_center_of_mass(verts: &[Point3<f32>]) -> Point3<f32> {
    Point3::from(
        verts
            .iter()
            .map(|vert| vert.coords)
            .fold(Vector3::zeros(), |acc, coords| acc + coords)
            / verts.len() as f32,
    )
}

pub fn negative_translate(
    verts: &[Point3<f32>],
    center_of_mass: &Point3<f32>,
) -> Vec<Vector3<f32>> {
    verts
        .iter()
        .map(|point| point.coords - center_of_mass.coords)
        .collect()
}

/// Validates that a face has at least one pair of vertices with sufficient separation after scaling
fn validate_vertex_pair_exists(vertices: &[Point3<f32>], scale_factor: f32) -> Result<()> {
    let min_original_distance = settings::VEC_LENGTH_THRESHOLD / scale_factor;

    for i in 0..vertices.len() {
        for j in (i + 1)..vertices.len() {
            if (vertices[j] - vertices[i]).magnitude() > min_original_distance {
                return Ok(());
            }
        }
    }

    Err(anyhow::anyhow!(
        "No vertex pair will have distance > {} after scaling by {} (minimum required: {})",
        settings::VEC_LENGTH_THRESHOLD,
        scale_factor,
        min_original_distance
    ))
}

/// Validates that all vertices of a face lie on the same plane (within tolerance)
fn validate_planarity(vertices: &[Point3<f32>]) -> Result<()> {
    let midpoint = vertices
        .iter()
        .fold(Point3::origin(), |acc, v| acc + v.coords)
        / vertices.len() as f32;

    // Find first valid vertex pair (we know one exists from previous validation)
    let mut v1 = None;
    let mut v2 = None;
    for i in 0..vertices.len() {
        for j in (i + 1)..vertices.len() {
            // Using a very small threshold just to avoid degenerate cases
            if (vertices[j] - vertices[i]).magnitude() > 1e-6 {
                v1 = Some(vertices[i]);
                v2 = Some(vertices[j]);
                break;
            }
        }
        if v1.is_some() {
            break;
        }
    }

    let v1 = v1.unwrap();
    let v2 = v2.unwrap();

    let u = v2 - v1;
    let v = midpoint - v1;
    let normal = u.cross(&v).normalize();

    // Check all vertices are on the same plane
    for (i, &vertex) in vertices.iter().enumerate() {
        let distance = (vertex - v1).dot(&normal).abs();

        if distance > settings::COLINEAR_THRESHOLD {
            return Err(anyhow::anyhow!(
                "Non-planar face: vertex {} deviates {} from plane (threshold: {})",
                i,
                distance,
                settings::COLINEAR_THRESHOLD
            ));
        }
    }

    Ok(())
}
