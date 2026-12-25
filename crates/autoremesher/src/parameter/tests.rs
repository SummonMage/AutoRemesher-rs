use super::*;

#[test]
fn planar_cover_preserves_original_uvs_and_counts_shared_edges_once() {
    let mesh = TriMesh {
        vertices: vec![Vec3::ZERO, Vec3::X, Vec3::X + Vec3::Y, Vec3::Y],
        triangles: vec![[0, 1, 2], [0, 2, 3]],
    };
    let surface = Surface::new(&mesh);
    assert_eq!(scaling::curvature(&surface, 1.0), vec![1.0; 2]);
    assert!((surface.average_edge_length() - (4.0 + 2.0_f64.sqrt()) / 5.0).abs() < 1e-14);
    let result = parameterize(&mesh, &Options::default(), &mut |_, _| {}).unwrap();
    assert_eq!(result.original_uvs, result.uvs);
    let [a, b] = result.uvs.as_slice() else {
        panic!("expected two triangles")
    };
    assert!(a[0].distance(b[0]) < 1e-8);
    assert!(a[2].distance(b[1]) < 1e-8);
    assert!((a[1].distance(a[0]) - 1.0).abs() < 1e-8);
}

#[test]
fn flat_irregular_faces_have_no_curvature() {
    // The area factor 49 exposes a one-ulp difference between division
    // and multiplying by a rounded reciprocal before taking acos.
    let mesh = TriMesh {
        vertices: vec![Vec3::ZERO, 7.0 * Vec3::X, 7.0 * Vec3::Y, -Vec3::X],
        triangles: vec![[0, 1, 2], [0, 2, 3]],
    };
    assert_eq!(scaling::curvature(&Surface::new(&mesh), 1.0), vec![1.0; 2]);
}
