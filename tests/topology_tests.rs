//! Load checks of geometry topology (src/topology.rs): closed surfaces,
//! crossings, nested surfaces in one shape, containment, winding warning.

use goad::geom::Geom;
use goad::settings::DEFAULT_PARTICLE_REFR_INDEX;
use goad::topology::WINDING_WARNING;

const DIR: &str = "tests/test_data/topology";

fn load(name: &str) -> anyhow::Result<Vec<Geom>> {
    Geom::load(&format!("{DIR}/{name}"), vec![DEFAULT_PARTICLE_REFR_INDEX])
}

fn load_error(name: &str) -> String {
    match load(name) {
        Ok(_) => panic!("{name} loaded, but it should be refused"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn valid_cube_loads_without_warnings() {
    let geoms = load("cube.obj").unwrap();
    assert!(geoms[0].load_warnings.is_empty());
}

#[test]
fn open_mesh_is_refused() {
    let e = load_error("cube_open.obj");
    assert!(e.contains("shape 0 is not a closed surface"), "{e}");
}

#[test]
fn crossing_surfaces_in_one_object_are_refused() {
    let e = load_error("crossing_one_object.obj");
    assert!(e.contains("surfaces cross"), "{e}");
}

#[test]
fn crossing_shapes_are_refused() {
    let e = load_error("crossing_two_objects.obj");
    assert!(e.contains("surfaces cross: shape 0"), "{e}");
}

#[test]
fn cavity_in_one_object_is_refused() {
    let e = load_error("cavity_one_object.obj");
    assert!(
        e.contains("inside another surface of the same shape"),
        "{e}"
    );
}

#[test]
fn cavity_as_own_object_loads() {
    let geoms = load("cavity_two_objects.obj").unwrap();
    assert_eq!(geoms[0].containment_graph.get_parent(1), Some(0));
    assert!(geoms[0].load_warnings.is_empty());
}

#[test]
fn wrong_bounding_box_parent_is_refused() {
    let e = load_error("nested_order.obj");
    assert!(
        e.contains("shape 2 lies inside shape 0, but the bounding-box containment gives shape 1"),
        "{e}"
    );
}

#[test]
fn touching_shapes_load() {
    let geoms = load("touching_two_objects.obj").unwrap();
    assert_eq!(geoms[0].containment_graph.get_parent(0), None);
    assert_eq!(geoms[0].containment_graph.get_parent(1), None);
}

#[test]
fn mixed_winding_loads_with_warning() {
    let geoms = load("cube_mixed_winding.obj").unwrap();
    assert_eq!(geoms[0].load_warnings, vec![WINDING_WARNING.to_string()]);
}

#[test]
fn inward_winding_loads_with_warning() {
    let geoms = load("cube_inward.obj").unwrap();
    assert_eq!(geoms[0].load_warnings, vec![WINDING_WARNING.to_string()]);
}

#[test]
fn unwelded_mesh_loads() {
    // examples/data/8col.obj has one vertex list per face (no shared indices)
    let geoms = Geom::load("examples/data/8col.obj", vec![DEFAULT_PARTICLE_REFR_INDEX]).unwrap();
    assert!(geoms[0].load_warnings.is_empty());
}

#[test]
fn closed_example_meshes_load() {
    // every example mesh except the open single planes, which are diffraction screens
    let open = [
        "plane_xy.obj",
        "plane_yz.obj",
        "plane_xy_rect.obj",
        "plane_xy_rect_split.obj",
    ];
    let mut failures = Vec::new();
    for entry in std::fs::read_dir("examples/data").unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if path.extension().is_some_and(|e| e == "obj") && !open.contains(&name.as_str()) {
            if let Err(e) = Geom::load(path.to_str().unwrap(), vec![DEFAULT_PARTICLE_REFR_INDEX]) {
                failures.push(format!("{name}: {e}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn directory_with_an_invalid_file_is_refused() {
    let e = Geom::load(
        "tests/test_data/topology_dir",
        vec![DEFAULT_PARTICLE_REFR_INDEX],
    )
    .err()
    .expect("directory with an open mesh should be refused")
    .to_string();
    assert!(e.contains("1/2 geometry files failed to load"), "{e}");
    assert!(e.contains("cube_open.obj"), "{e}");
}

#[test]
fn cavity_object_takes_its_own_index() {
    // an air pocket is its own object, with the index of air
    let n_ice = DEFAULT_PARTICLE_REFR_INDEX;
    let n_air = nalgebra::Complex::new(1.0, 0.0);
    let geoms = Geom::load(&format!("{DIR}/cavity_two_objects.obj"), vec![n_ice, n_air]).unwrap();
    assert_eq!(geoms[0].shapes[1].refr_index, n_air);
    assert_eq!(geoms[0].n_out(1, n_air), n_ice);
}
