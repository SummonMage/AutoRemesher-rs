use crate::{Error, PolyMesh, TriMesh};

/// Recombine adjacent triangles without resampling the surface. Splitting
/// each quad along 0–2 recovers the original oriented triangles exactly.
pub fn recombine(mesh: TriMesh) -> Result<PolyMesh, Error> {
    mesh.area()?;
    let TriMesh {
        vertices,
        triangles,
    } = mesh;
    let edge = |i: usize| {
        let t = triangles[i / 3];
        [t[i % 3], t[(i + 1) % 3], t[(i + 2) % 3]]
    };
    let key = |i| {
        let [a, b, _] = edge(i);
        (a.min(b), a.max(b))
    };
    let mut edges: Vec<_> = (0..triangles.len() * 3).collect();
    edges.sort_unstable_by_key(|&i| (key(i), i));
    let mut candidates = Vec::new();
    for group in edges.chunk_by(|&i, &j| key(i) == key(j)) {
        let &[i, j] = group else { continue };
        let [c, a, b] = edge(i);
        let [x, y, d] = edge(j);
        if (x, y) != (a, c) || b == d {
            continue;
        }
        let p = [a, b, c, d].map(|v| vertices[v]);
        let side = [0, 1, 2, 3].map(|k| (p[(k + 1) % 4] - p[k]).normalize());
        let n = side[0].cross(side[1]).normalize();
        let m = side[2].cross(side[3]).normalize();
        let alignment = n.dot(m);
        if alignment < 0.985 {
            continue;
        }
        // Prefer square corners; negative turns indicate a concave polygon.
        let quality = (0..4)
            .map(|k| side[k].cross(side[(k + 1) % 4]).dot(n))
            .fold(1.0_f64, f64::min);
        if quality > 0.35 {
            candidates.push((quality * alignment, i, j));
        }
    }
    drop(edges);
    candidates.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut used = vec![false; triangles.len()];
    let mut faces = Vec::new();
    for (_, i, j) in candidates {
        if !used[i / 3] && !used[j / 3] {
            let [c, a, b] = edge(i);
            faces.push(vec![a, b, c, edge(j)[2]]);
            used[i / 3] = true;
            used[j / 3] = true;
        }
    }
    for (t, taken) in triangles.into_iter().zip(used) {
        if !taken {
            faces.push(t.to_vec());
        }
    }
    Ok(PolyMesh { vertices, faces })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Vec3;

    #[test]
    fn pairs_only_flat_manifold_neighbors_with_opposite_winding() {
        let run = |triangles| {
            recombine(TriMesh {
                vertices: vec![Vec3::ZERO, Vec3::X, Vec3::X + Vec3::Y, Vec3::Y, Vec3::Z],
                triangles,
            })
            .unwrap()
            .faces
        };
        assert_eq!(run(vec![[0, 1, 2], [0, 2, 3]]), vec![[0, 1, 2, 3]]);
        for input in [
            vec![[0, 1, 2], [0, 3, 2]],
            vec![[0, 1, 2], [0, 2, 4]],
            vec![[0, 1, 2], [0, 2, 3], [0, 2, 4]],
        ] {
            assert_eq!(run(input.clone()), input);
        }
    }
}
