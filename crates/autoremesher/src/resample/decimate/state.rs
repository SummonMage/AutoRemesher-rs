//! Position-only specialization of meshoptimizer's regularized simplifier.
//! Welding removes attribute seams, leaving manifold, border and locked vertices.
use super::{Kind, NONE, State, collapse, quadric};
use crate::{TriMesh, Vec3, topology::compact};
use std::collections::HashMap;

fn classify(mesh: &TriMesh, sharp: f64) -> (Vec<Kind>, Vec<usize>, Vec<usize>, Vec<bool>) {
    let size = mesh.vertices.len();
    let mut next = vec![NONE; size];
    let mut prev = next.clone();
    let mut priority = vec![false; size];
    let mut directed = HashMap::with_capacity(mesh.triangles.len() * 3);
    for face in &mesh.triangles {
        let [a, b, c] = face.map(|v| mesh.vertices[v]);
        let n = (b - a).cross(c - a).normalize_or_zero();
        for k in 0..3 {
            let (i, j) = (face[k], face[(k + 1) % 3]);
            directed.insert((i, j), n);
        }
    }
    for (&(i, j), &normal) in &directed {
        if let Some(&other) = directed.get(&(j, i)) {
            if sharp > 0. && normal.dot(other).clamp(-1., 1.).acos() >= sharp.to_radians() {
                priority[i] = true;
                priority[j] = true;
            }
        } else {
            next[i] = if next[i] == NONE { j } else { i };
            prev[j] = if prev[j] == NONE { i } else { j };
        }
    }
    let kind = (0..size)
        .map(|v| {
            if next[v] == NONE && prev[v] == NONE {
                Kind::Manifold
            } else if next[v] == v || prev[v] == v || next[v] == prev[v] {
                Kind::Locked
            } else {
                Kind::Border
            }
        })
        .collect();
    (kind, next, prev, priority)
}

fn remap_loop(links: &mut [usize], map: &[usize]) {
    for v in 0..links.len() {
        let l = links[v];
        if l != NONE {
            links[v] = if map[l] != v {
                map[l]
            } else if links[l] == NONE {
                NONE
            } else {
                map[links[l]]
            };
        }
    }
}

pub(super) fn simplify(
    mut mesh: TriMesh,
    center: Vec3,
    target: usize,
    sharp: f64,
) -> Option<TriMesh> {
    let count = mesh.triangles.len();
    let mut p: Vec<_> = mesh
        .vertices
        .iter()
        .map(|&v| (v - center).as_vec3())
        .collect();
    let low = p.iter().copied().reduce(glam::Vec3::min)?;
    let high = p.iter().copied().reduce(glam::Vec3::max)?;
    let scale = 1. / (high - low).max_element();
    if !scale.is_finite() {
        return None;
    }
    for v in &mut p {
        *v = (*v - low) * scale;
    }
    let (kind, next, prev, priority) = classify(&mesh, sharp);
    let border: Vec<_> = kind.iter().map(|&k| k == Kind::Border).collect();
    let triangles = std::mem::take(&mut mesh.triangles);
    let q = quadric::make(&p, &triangles, &priority, &border, &next, &prev);
    let mut s = State {
        original: std::mem::take(&mut mesh.vertices),
        p,
        kind,
        next,
        prev,
        triangles,
        q,
        result_error: 0.,
    };
    while s.triangles.len() > target {
        let goal = s.triangles.len() - target;
        let Some(map) = collapse::step(&mut s, goal) else {
            break;
        };
        for (v, &to) in map.iter().enumerate() {
            if v != to {
                let q = s.q[v];
                s.q[to].add(q);
            }
        }
        remap_loop(&mut s.next, &map);
        remap_loop(&mut s.prev, &map);
        let before = s.triangles.len();
        s.triangles.retain_mut(|face| {
            *face = face.map(|v| map[v]);
            super::distinct(*face)
        });
        if s.triangles.len() == before {
            break;
        }
    }
    if s.triangles.is_empty() || s.triangles.len() >= count {
        return None;
    }
    mesh.vertices = s.original;
    mesh.triangles = s.triangles;
    let faces: Vec<_> = (0..mesh.triangles.len()).collect();
    Some(compact(&mesh, &faces))
}
