//! Regularized, position-only decimation. Adapted from meshoptimizer, MIT,
//! Copyright (c) 2016-2026 Arseny Kapoulkine. See LICENSE.
use crate::{TriMesh, Triangle, Vec3};
use std::collections::HashMap;

mod collapse;
mod quadric;
mod state;

const NONE: usize = usize::MAX;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Manifold,
    Border,
    Locked,
}
struct State {
    original: Vec<Vec3>,
    p: Vec<glam::Vec3>,
    triangles: Vec<Triangle>,
    next: Vec<usize>,
    prev: Vec<usize>,
    kind: Vec<Kind>,
    q: Vec<quadric::Quadric>,
    result_error: f32,
}

fn distinct([a, b, c]: Triangle) -> bool {
    a != b && b != c && c != a
}

pub(super) fn reduce(mesh: &TriMesh, target: usize, sharp: f64) -> Option<TriMesh> {
    if mesh.triangles.len() <= 4 {
        return None;
    }
    let min = mesh
        .vertices
        .iter()
        .copied()
        .fold(Vec3::INFINITY, Vec3::min);
    let max = mesh
        .vertices
        .iter()
        .copied()
        .fold(Vec3::NEG_INFINITY, Vec3::max);
    let center = (min + max) * 0.5;
    let mut indices = HashMap::new();
    let mut remap = vec![NONE; mesh.vertices.len()];
    for &i in mesh.triangles.iter().flatten() {
        if remap[i] != NONE {
            continue;
        }
        let p = (mesh.vertices[i] - center).as_vec3();
        if !p.is_finite() {
            return None;
        }
        let index = indices.len();
        remap[i] = *indices
            .entry(p.to_array().map(f32::to_bits))
            .or_insert(index);
    }
    // Weld in index order but restore the last representative in original
    // vertex order. Never replace output coordinates by the rounded positions.
    let mut vertices = vec![Vec3::ZERO; indices.len()];
    for (&index, &v) in remap.iter().zip(&mesh.vertices) {
        if index != NONE {
            vertices[index] = v;
        }
    }
    let triangles = mesh
        .triangles
        .iter()
        .map(|f| f.map(|i| remap[i]))
        .filter(|&f| distinct(f))
        .collect();
    state::simplify(
        TriMesh {
            vertices,
            triangles,
        },
        center,
        target,
        sharp,
    )
}
