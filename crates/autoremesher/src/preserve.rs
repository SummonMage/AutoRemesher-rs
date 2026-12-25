use crate::{Island, PolyMesh, TriMesh, topology};
use std::collections::HashMap;

// Count boundary loops rather than boundary edges: resampling changes the
// number of segments on a rim, but should never cut another rim into it.
fn signature(mesh: &TriMesh) -> Option<(usize, isize)> {
    let mut edges = HashMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if edges.remove(&(v, u)).is_none() {
                edges.insert((u, v), ());
            }
        }
    }
    let faces = mesh.triangles.len();
    let edge_count = (3 * faces + edges.len()) / 2;
    let mut next = HashMap::new();
    for (a, b) in edges.into_keys() {
        if next.insert(a, b).is_some() {
            return None;
        }
    }
    let mut loops = 0;
    while let Some(&start) = next.keys().next() {
        let mut v = start;
        loop {
            v = next.remove(&v)?;
            if v == start {
                break;
            }
        }
        loops += 1;
    }
    let chi = (mesh.vertices.len() + faces) as isize - edge_count as isize;
    Some((loops, chi))
}

fn intact(source: &TriMesh, poly: &PolyMesh) -> bool {
    if poly.validate().is_err() {
        return false;
    }
    let mut candidate = TriMesh {
        vertices: poly.vertices.clone(),
        triangles: Vec::new(),
    };
    for face in &poly.faces {
        for pair in face[1..].windows(2) {
            candidate.triangles.push([face[0], pair[0], pair[1]]);
        }
    }
    let (Ok(before), Ok(after)) = (source.area(), candidate.area()) else {
        return false;
    };
    if !(0.95..=1.05).contains(&(after / before))
        || !matches!(topology::components(&candidate), Ok(parts) if parts.len() == 1)
    {
        return false;
    }
    signature(source).is_some_and(|s| signature(&candidate) == Some(s))
}

pub(crate) fn check_island(mesh: &TriMesh, island: &mut Island, poly: &mut PolyMesh) {
    // Work.surface has already been resampled. Recover the pre-solve positions
    // and shared indices instead of trying to stitch scraps onto the result.
    let source = topology::compact(mesh, &island.source_triangles);
    if island.error.is_none() && intact(&source, poly) {
        return;
    }
    island
        .error
        .get_or_insert_with(|| "Extraction changed island area or topology".into());
    poly.vertices = source.vertices;
    poly.faces = source.triangles.into_iter().map(|t| t.to_vec()).collect();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Vec3;

    #[test]
    fn tiny_opening_in_closed_shell_is_not_hidden_by_total_area() {
        let source = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z * 100.],
            triangles: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        };
        let mut poly = PolyMesh {
            vertices: source.vertices.clone(),
            faces: source.triangles.iter().map(|t| t.to_vec()).collect(),
        };
        assert!(intact(&source, &poly));
        poly.faces.remove(0);
        assert!(!intact(&source, &poly));
    }

    #[test]
    fn equal_area_crack_restores_shared_indices_but_good_quad_survives() {
        let source = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::X + Vec3::Y, Vec3::Y],
            triangles: vec![[0, 1, 2], [0, 2, 3]],
        };
        let mut island = Island {
            source_triangles: vec![0, 1],
            ..Island::default()
        };
        let mut poly = PolyMesh {
            vertices: source.vertices.clone(),
            faces: vec![vec![0, 1, 2, 3]],
        };
        check_island(&source, &mut island, &mut poly);
        assert!(island.error.is_none());
        assert_eq!(poly.faces.len(), 1);
        poly.vertices.extend([Vec3::ZERO, Vec3::X + Vec3::Y]);
        poly.faces = vec![vec![0, 1, 2], vec![4, 5, 3]];
        check_island(&source, &mut island, &mut poly);
        assert!(island.error.is_some());
        assert_eq!(poly.vertices, source.vertices);
        assert_eq!(poly.faces, source.triangles);
    }
}
