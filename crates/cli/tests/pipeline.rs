use autoremesher::{Error, Options, TriMesh, Vec3, remesh};

fn fixture(name: &str) -> TriMesh {
    autoremesher_obj::load(format!(
        "{}/../../fixtures/{name}.obj",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

// The release comparison also checks geometry, topology and valence. These
// compact signatures protect the numerical pipeline without needing C++.
#[test]
fn reference_signatures() {
    let options = Options {
        target_quads: 128,
        workers: 1,
        ..Options::default()
    };
    for (fixture_name, quads, triangles) in [
        ("grid", 116, 4),
        ("dense_patch", 127, 2),
        ("cube", 104, 2),
        ("sphere", 96, 0),
        ("shells", 122, 0),
        ("torus", 80, 0),
        ("point_touch", 172, 0),
    ] {
        let out = remesh(&fixture(fixture_name), &options, &mut ()).unwrap();
        assert!(
            out.islands.iter().all(|i| i.error.is_none()),
            "{fixture_name}"
        );
        let count = |n| out.mesh.faces.iter().filter(|f| f.len() == n).count();
        assert_eq!((count(4), count(3)), (quads, triangles), "{fixture_name}");
        assert_eq!(out.mesh.faces.len(), quads + triangles);
        if fixture_name == "dense_patch" {
            assert_eq!(
                (out.stats.decimated_before, out.stats.decimated_after),
                (4608, 1024)
            );
        }
    }
}

#[test]
fn serial_and_parallel_merge_in_the_same_order() {
    let mesh = fixture("shells");
    let mut options = Options {
        target_quads: 128,
        workers: 1,
        ..Options::default()
    };
    let a = remesh(&mesh, &options, &mut ()).unwrap();
    assert_eq!(a.islands.len(), 2);
    assert!(
        a.islands
            .iter()
            .all(|i| i.preview.is_none() && i.error.is_none())
    );
    options.workers = 4;
    options.previews = true;
    let mut last = 0.;
    let caller = std::thread::current().id();
    let b = remesh(&mesh, &options, &mut |p: f64, _: &str| {
        assert_eq!(std::thread::current().id(), caller);
        assert!((last..=1.).contains(&p));
        last = p;
    })
    .unwrap();
    assert_eq!(last, 1.);
    assert_eq!(a.mesh.faces, b.mesh.faces);
    assert_eq!(a.mesh.vertices, b.mesh.vertices);
    for island in b.islands {
        let preview = island.preview.unwrap();
        for (&v, &p) in island
            .source_vertices
            .iter()
            .zip(&preview.decimated.vertices)
        {
            assert_eq!(mesh.vertices[v], p);
        }
        assert_eq!(
            island.source_triangles.len(),
            preview.decimated.triangles.len()
        );
        for face in &b.mesh.faces[island.faces] {
            assert!(face.iter().all(|v| island.vertices.contains(v)));
        }
        let iso = &preview.isotropic;
        assert_eq!(preview.param.uvs.len(), iso.triangles.len());
        assert_eq!(preview.param.original_uvs.len(), iso.triangles.len());
        assert!(preview.param.uvs.iter().flatten().all(|v| v.is_finite()));
        assert!(
            preview
                .param
                .singular
                .iter()
                .all(|&v| v < iso.vertices.len())
        );
        assert!(!preview.connections.is_empty());
        assert!(
            preview
                .connections
                .iter()
                .all(|(a, b, k)| a.is_finite() && b.is_finite() && *k <= 2)
        );
    }
}

#[test]
fn direct_api_rejects_invalid_data_before_work() {
    let mut mesh = fixture("grid");
    let mut opts = Options {
        target_quads: usize::MAX,
        ..Options::default()
    };
    assert!(matches!(
        remesh(&mesh, &opts, &mut ()),
        Err(Error::Options(_))
    ));
    opts.target_quads = 128;
    opts.anisotropy = f64::NAN;
    assert!(opts.validate().is_err());
    opts.anisotropy = 1.;
    mesh.triangles[0][0] = mesh.vertices.len();
    assert!(matches!(remesh(&mesh, &opts, &mut ()), Err(Error::Mesh(_))));
    assert!(TriMesh::default().area().is_err());
    assert!(fixture("non_manifold").area().is_ok());
    assert!(matches!(
        remesh(&fixture("non_manifold"), &opts, &mut ()),
        Err(Error::Mesh(_))
    ));
}

#[test]
fn partial_failure_retains_the_good_component() {
    let opts = Options {
        target_quads: 512,
        workers: 2,
        ..Options::default()
    };
    let mut mesh = fixture("sphere");
    let i = mesh.vertices.len();
    mesh.vertices
        .extend([Vec3::ZERO, Vec3::X * 1e-6, Vec3::Y * 1e-6]);
    mesh.triangles.push([i, i + 1, i + 2]);
    let result = remesh(&mesh, &opts, &mut ()).unwrap();
    assert!(result.islands[0].error.is_none());
    assert!(result.islands[1].error.is_some());
    result.mesh.validate().unwrap();

    let safe = autoremesher::remesh_preserving(&mesh, &opts, &mut ()).unwrap();
    assert!(safe.islands[0].error.is_none());
    let tiny = &safe.islands[1];
    assert!(tiny.error.is_some());
    assert_eq!(
        safe.mesh.vertices[tiny.vertices.clone()],
        mesh.vertices[i..]
    );
    assert_eq!(tiny.faces.len(), 1);
    assert_eq!(
        safe.mesh.faces[tiny.faces.start],
        tiny.vertices.clone().collect::<Vec<_>>()
    );
    safe.mesh.validate().unwrap();
}
