// Adapted from AutoRemesher/quadextractor.cpp.
// Copyright (c) 2026 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

use crate::{PolyMesh, TriMesh, Vec3, cleanup::smooth_around_vertices};
use std::collections::{BTreeMap, BTreeSet, HashSet};

type Edge = (usize, usize);

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

fn directed(face: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
}

fn repeated(face: &[usize]) -> bool {
    face.iter().enumerate().any(|(i, v)| face[..i].contains(v))
}

// Each round visits edges in index order, changing only disjoint patches so
// that the snapshot remains valid for all subsequent candidates.
struct Topology {
    edges: BTreeMap<Edge, Vec<usize>>,
    faces: Vec<Vec<usize>>,
    neighbors: Vec<Vec<usize>>,
    border: Vec<bool>,
}

impl Topology {
    fn new(mesh: &PolyMesh) -> Self {
        let n = mesh.vertices.len();
        let mut edges = BTreeMap::<Edge, Vec<usize>>::new();
        let mut faces = vec![Vec::new(); n];
        let mut neighbors = vec![Vec::new(); n];
        let mut border = vec![false; n];
        for (index, face) in mesh.faces.iter().enumerate() {
            for (a, b) in directed(face) {
                edges.entry(edge(a, b)).or_default().push(index);
                faces[a].push(index);
            }
        }
        for (&(a, b), incident) in &edges {
            neighbors[a].push(b);
            if a != b {
                neighbors[b].push(a);
            }
            if incident.len() != 2 {
                border[a] = true;
                border[b] = true;
            }
        }
        Self {
            edges,
            faces,
            neighbors,
            border,
        }
    }

    fn degree(&self, v: usize) -> usize {
        self.neighbors[v].len()
    }

    fn fan(&self, mesh: &PolyMesh, v: usize) -> Option<Vec<usize>> {
        let incident = &self.faces[v];
        let start = *incident.first()?;
        let mut current = start;
        let mut fan = Vec::with_capacity(incident.len());
        for _ in incident {
            fan.push(current);
            let (_, next) = directed(&mesh.faces[current]).find(|&(a, _)| a == v)?;
            let &[a, b] = self.edges.get(&edge(v, next))?.as_slice() else {
                return None;
            };
            current = if a == current { b } else { a };
            if current == start {
                return (fan.len() == incident.len() && fan.len() == self.degree(v)).then_some(fan);
            }
        }
        None
    }
}

fn normal(vertices: &[Vec3], face: &[usize]) -> Vec3 {
    let origin = vertices[face[0]];
    face[1..]
        .windows(2)
        .map(|p| (vertices[p[0]] - origin).cross(vertices[p[1]] - origin))
        .sum()
}

fn unit(v: Vec3) -> Vec3 {
    let length = v.length();
    if length <= f64::EPSILON {
        Vec3::ZERO
    } else {
        v / length
    }
}

fn corner_score(vertices: &[Vec3], quad: &[usize]) -> f64 {
    let mut total = 0.;
    for i in 0..4 {
        let center = vertices[quad[i]];
        let left = unit(vertices[quad[(i + 3) % 4]] - center);
        let right = unit(vertices[quad[(i + 1) % 4]] - center);
        total += left.dot(right).abs();
    }
    -total / 4.
}

struct Patch<const N: usize> {
    boundary: [usize; N],
    buried: Vec<Edge>,
    normal: Vec3,
}

impl<const N: usize> Patch<N> {
    fn trace(
        mesh: &PolyMesh,
        faces: &[usize],
        start: Option<usize>,
        expected: usize,
    ) -> Option<Self> {
        let edges: BTreeSet<_> = faces
            .iter()
            .flat_map(|&f| directed(&mesh.faces[f]))
            .collect();
        let mut next = BTreeMap::new();
        let mut buried = Vec::new();
        for &(a, b) in &edges {
            if edges.contains(&(b, a)) {
                if a < b {
                    buried.push((a, b));
                }
            } else if next.insert(a, b).is_some() {
                return None;
            }
        }
        if next.len() != N || buried.len() != expected {
            return None;
        }
        let mut boundary = [0; N];
        let mut walk = start.unwrap_or(*next.keys().next()?);
        for v in &mut boundary {
            *v = walk;
            walk = next.remove(&walk)?;
        }
        if walk != boundary[0] {
            return None;
        }
        let normal = faces
            .iter()
            .map(|&f| normal(&mesh.vertices, &mesh.faces[f]))
            .sum();
        Some(Self {
            boundary,
            buried,
            normal,
        })
    }

    fn old_score(&self, topo: &Topology) -> usize {
        self.boundary
            .iter()
            .map(|&v| topo.degree(v).abs_diff(4))
            .sum()
    }

    fn new_score(&self, topo: &Topology, connected: impl Fn(usize) -> bool) -> Option<usize> {
        let mut score = 0;
        for (i, &v) in self.boundary.iter().enumerate() {
            let lost = self
                .buried
                .iter()
                .filter(|&&(a, b)| a == v || b == v)
                .count();
            let degree = topo.degree(v) - lost + usize::from(connected(i));
            if degree < 3 {
                return None;
            }
            score += degree.abs_diff(4);
        }
        Some(score)
    }
}

struct Split {
    run: [usize; 4],
    octagon: [usize; 8],
    quads: [Vec<usize>; 4],
    position: Vec3,
    score: usize,
}

pub(crate) fn split_high_valence_triangle_fans(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut seeds = HashSet::new();
    loop {
        let topo = Topology::new(mesh);
        let mut touched = HashSet::new();
        for v in 0..topo.neighbors.len() {
            if topo.degree(v) < 5 || topo.border[v] || touched.contains(&v) {
                continue;
            }
            let Some(fan) = topo.fan(mesh, v) else {
                continue;
            };
            let mut best: Option<Split> = None;
            for start in 0..fan.len() {
                let run = std::array::from_fn(|i| fan[(start + i) % fan.len()]);
                let size = mesh.faces[run[0]].len();
                if !matches!(size, 3 | 4)
                    || run.iter().enumerate().any(|(i, &f)| {
                        let face = &mesh.faces[f];
                        face.len() != (if i % 2 == 0 { size } else { 7 - size }) || repeated(face)
                    })
                {
                    continue;
                }
                let Some(patch) = Patch::<8>::trace(mesh, &run, Some(v), 3) else {
                    continue;
                };
                let octagon = patch.boundary;
                let opposite = octagon[4];
                if patch.buried.iter().any(|&(a, b)| a != v && b != v)
                    || !patch.buried.contains(&edge(v, opposite))
                    || octagon.iter().any(|x| touched.contains(x))
                {
                    continue;
                }
                let Some(score) = patch.new_score(&topo, |i| i % 2 == 0) else {
                    continue;
                };
                // Eliminating two triangles pays for up to two extra valence defects.
                if score > patch.old_score(&topo) + 2
                    || best.as_ref().is_some_and(|s| score >= s.score)
                {
                    continue;
                }
                let position = (mesh.vertices[v] + mesh.vertices[opposite]) * 0.5;
                let added = mesh.vertices.len();
                let quads = std::array::from_fn(|i| {
                    vec![
                        octagon[2 * i],
                        octagon[2 * i + 1],
                        octagon[(2 * i + 2) % 8],
                        added,
                    ]
                });
                mesh.vertices.push(position);
                let shaped = quads
                    .iter()
                    .all(|q| patch.normal.dot(normal(&mesh.vertices, q)) > 0.);
                mesh.vertices.pop();
                if shaped {
                    best = Some(Split {
                        run,
                        octagon,
                        quads,
                        position,
                        score,
                    });
                }
            }
            if let Some(split) = best {
                seeds.insert(mesh.vertices.len());
                mesh.vertices.push(split.position);
                for (f, q) in split.run.into_iter().zip(split.quads) {
                    mesh.faces[f] = q;
                }
                touched.extend(split.octagon);
            }
        }
        if touched.is_empty() {
            break;
        }
        seeds.extend(touched);
    }
    if !seeds.is_empty() {
        smooth_around_vertices(mesh, &seeds, 5, source);
    }
}

fn bisect(hex: &[usize; 6], start: usize) -> [Vec<usize>; 2] {
    [start, start + 3].map(|i| (0..4).map(|j| hex[(i + j) % 6]).collect())
}

fn collapse_quads(
    mesh: &PolyMesh,
    topo: &Topology,
    patch: &Patch<6>,
    pair: Edge,
) -> Option<[Vec<usize>; 2]> {
    let hex = &patch.boundary;
    let vertices = &mesh.vertices;
    // Both removed vertices have valence three.
    let old_score = patch.old_score(topo) + 2;
    let flow_at = |i: usize, direction: Vec3| {
        let v = hex[i];
        let skip = [hex[(i + 1) % 6], hex[(i + 5) % 6], pair.0, pair.1];
        topo.neighbors[v]
            .iter()
            .filter(|n| !skip.contains(n))
            .map(|&n| unit(vertices[v] - vertices[n]).dot(direction).max(-1.))
            .reduce(f64::max)
            .unwrap_or(0.)
    };
    let mut best_score = usize::MAX;
    let mut best_flow = 0.;
    let mut best = None;
    for i in 0..3 {
        let j = i + 3;
        if topo.neighbors[hex[i]].contains(&hex[j]) {
            continue;
        }
        let Some(score) = patch.new_score(topo, |k| k == i || k == j) else {
            continue;
        };
        if score > old_score || score > best_score {
            continue;
        }
        let quads = bisect(hex, i);
        if quads
            .iter()
            .any(|q| patch.normal.dot(normal(vertices, q)) <= 0.)
        {
            continue;
        }
        let direction = unit(vertices[hex[j]] - vertices[hex[i]]);
        let mut flow = flow_at(i, direction) + flow_at(j, -direction);
        for q in &quads {
            flow += corner_score(vertices, q);
        }
        if score == best_score && flow <= best_flow {
            continue;
        }
        best_score = score;
        best_flow = flow;
        best = Some(quads);
    }
    best
}

pub(crate) fn collapse_three_valence_edge_pairs(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut seeds = HashSet::new();
    loop {
        let topo = Topology::new(mesh);
        let mut touched = HashSet::new();
        let mut removed = HashSet::new();
        let mut added = Vec::new();
        for (&(a, b), incident) in &topo.edges {
            if incident.len() != 2
                || [a, b]
                    .iter()
                    .any(|&v| topo.degree(v) != 3 || topo.faces[v].len() != 3)
            {
                continue;
            }
            let mut faces = topo.faces[a].clone();
            faces.extend_from_slice(&topo.faces[b]);
            faces.sort_unstable();
            faces.dedup();
            if faces.len() != 4
                || faces.iter().any(|&i| {
                    let face = &mesh.faces[i];
                    face.len() != 4
                        || repeated(face)
                        || face.iter().any(|v| topo.border[*v] || touched.contains(v))
                })
            {
                continue;
            }
            let Some(patch) = Patch::<6>::trace(mesh, &faces, None, 5) else {
                continue;
            };
            let Some(quads) = collapse_quads(mesh, &topo, &patch, (a, b)) else {
                continue;
            };
            for f in faces {
                removed.insert(f);
                touched.extend(mesh.faces[f].iter().copied());
            }
            added.extend(quads);
            seeds.extend(patch.boundary);
        }
        if added.is_empty() {
            break;
        }
        let mut index = 0;
        mesh.faces.retain(|_| {
            index += 1;
            !removed.contains(&(index - 1))
        });
        mesh.faces.extend(added);
    }
    if seeds.is_empty() {
        return;
    }
    // First-use order matters to subsequent passes' edge ordering.
    let mut remap = vec![None; mesh.vertices.len()];
    let mut vertices = Vec::new();
    for v in mesh.faces.iter_mut().flatten() {
        *v = *remap[*v].get_or_insert_with(|| {
            vertices.push(mesh.vertices[*v]);
            vertices.len() - 1
        });
    }
    mesh.vertices = vertices;
    let compacted = seeds.into_iter().filter_map(|v| remap[v]).collect();
    smooth_around_vertices(mesh, &compacted, 5, source);
}

// Only quads can match a proposed face. Canonicalize both windings.
fn canonical(face: &[usize]) -> [usize; 4] {
    let mut best = [usize::MAX; 4];
    for start in 0..4 {
        for step in [1, 3] {
            best = best.min(std::array::from_fn(|i| face[(start + i * step) % 4]));
        }
    }
    best
}

pub(crate) fn switch_high_valence_edges(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut seeds = HashSet::new();
    loop {
        let topo = Topology::new(mesh);
        let mut existing: HashSet<_> = mesh
            .faces
            .iter()
            .filter(|f| f.len() == 4)
            .map(|f| canonical(f))
            .collect();
        let mut touched = HashSet::new();
        for (&(a, b), incident) in &topo.edges {
            let &[mut first, mut second] = incident.as_slice() else {
                continue;
            };
            if topo.degree(a) <= 4
                || topo.degree(b) <= 4
                || topo.border[a]
                || topo.border[b]
                || mesh.faces[first].len() != 4
                || mesh.faces[second].len() != 4
            {
                continue;
            }
            let entry = |f: usize, e| directed(&mesh.faces[f]).position(|p| p == e);
            if entry(first, (a, b)).is_none() {
                std::mem::swap(&mut first, &mut second);
            }
            let (Some(i), Some(j)) = (entry(first, (a, b)), entry(second, (b, a))) else {
                continue;
            };
            let left = &mesh.faces[first];
            let right = &mesh.faces[second];
            let hex = [
                b,
                left[(i + 2) % 4],
                left[(i + 3) % 4],
                a,
                right[(j + 2) % 4],
                right[(j + 3) % 4],
            ];
            if repeated(&hex) || hex.iter().any(|v| touched.contains(v)) {
                continue;
            }
            let old_normal = normal(&mesh.vertices, left) + normal(&mesh.vertices, right);
            let mut best_gain = 0;
            let mut best_shape = 0.;
            let mut best = None;
            for start in 1..=2 {
                let (x, y) = (hex[start], hex[start + 3]);
                if topo.border[x] || topo.border[y] || topo.neighbors[x].contains(&y) {
                    continue;
                }
                // Removing a-b always improves the score by two. Adding x-y
                // recovers another point per underfull end, otherwise costs one.
                let gain = 2 * [x, y].iter().filter(|&&v| topo.degree(v) < 4).count();
                if gain == 0 || gain < best_gain {
                    continue;
                }
                let quads = bisect(&hex, start);
                if quads.iter().any(|q| {
                    old_normal.dot(normal(&mesh.vertices, q)) <= 0.
                        || existing.contains(&canonical(q))
                }) {
                    continue;
                }
                let shape = corner_score(&mesh.vertices, &quads[0])
                    + corner_score(&mesh.vertices, &quads[1]);
                if gain == best_gain && shape <= best_shape {
                    continue;
                }
                best_gain = gain;
                best_shape = shape;
                best = Some(quads);
            }
            if let Some(quads) = best {
                existing.remove(&canonical(left));
                existing.remove(&canonical(right));
                existing.extend(quads.iter().map(|q| canonical(q)));
                [mesh.faces[first], mesh.faces[second]] = quads;
                touched.extend(hex);
            }
        }
        if touched.is_empty() {
            break;
        }
        seeds.extend(touched);
    }
    if !seeds.is_empty() {
        smooth_around_vertices(mesh, &seeds, 5, source);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn capped_ring(mut vertices: Vec<Vec3>, count: usize, mut faces: Vec<Vec<usize>>) -> PolyMesh {
        let start = vertices.len();
        let apex = start + count;
        for i in 0..count {
            let angle = std::f64::consts::TAU * i as f64 / count as f64;
            vertices.push(Vec3::new(angle.cos(), angle.sin(), 0.));
            faces.push(vec![start + (i + 1) % count, start + i, apex]);
        }
        vertices.push(-Vec3::Z);
        PolyMesh { vertices, faces }
    }

    fn surface(mesh: &PolyMesh) -> TriMesh {
        TriMesh {
            vertices: mesh.vertices.clone(),
            triangles: mesh
                .faces
                .iter()
                .flat_map(|f| f[1..].windows(2).map(|p| [f[0], p[0], p[1]]))
                .collect(),
        }
    }

    fn closed(mesh: &PolyMesh) {
        assert!(mesh.vertices.iter().all(|v| v.is_finite()));
        let topo = Topology::new(mesh);
        assert!(topo.border.iter().all(|&v| !v));
        for (&(a, b), f) in &topo.edges {
            assert_ne!(
                directed(&mesh.faces[f[0]]).any(|e| e == (a, b)),
                directed(&mesh.faces[f[1]]).any(|e| e == (a, b))
            );
        }
    }

    #[test]
    fn split_alternating_fan_inserts_four_valent_center() {
        let mut mesh = capped_ring(
            vec![Vec3::ZERO],
            8,
            vec![
                vec![0, 1, 2],
                vec![0, 2, 3, 4],
                vec![0, 4, 5],
                vec![0, 5, 6, 7],
                vec![0, 7, 8],
                vec![0, 8, 1],
            ],
        );
        let source = surface(&mesh);
        split_high_valence_triangle_fans(&mut mesh, &source);
        assert_eq!(mesh.vertices.len(), 11);
        assert_eq!(
            mesh.faces
                .iter()
                .filter(|f| f.len() == 4 && f.contains(&10))
                .count(),
            4
        );
        assert_eq!(Topology::new(&mesh).degree(0), 4);
        closed(&mesh);
    }

    #[test]
    fn collapse_replaces_four_quads_then_compacts_vertices() {
        let mut mesh = capped_ring(
            vec![Vec3::new(-0.2, 0.3, 0.), Vec3::new(0.2, -0.3, 0.)],
            6,
            vec![
                vec![0, 1, 2, 3],
                vec![1, 0, 5, 6],
                vec![0, 3, 4, 5],
                vec![1, 6, 7, 2],
            ],
        );
        let source = surface(&mesh);
        collapse_three_valence_edge_pairs(&mut mesh, &source);
        assert_eq!(mesh.vertices.len(), 7);
        assert_eq!(mesh.faces.len(), 8);
        assert_eq!(mesh.faces[0], [0, 1, 2]);
        assert!(mesh.faces[6..].iter().all(|f| f.len() == 4));
        closed(&mesh);
    }

    #[test]
    fn switch_reduces_excess_degree_at_both_ends() {
        let mut mesh = capped_ring(vec![], 6, vec![vec![0, 1, 2, 3], vec![3, 4, 5, 0]]);
        // Subdivide two cap triangles to raise degrees at 0,1,3,4.
        for i in [2, 5] {
            let [a, b, c] = mesh.faces[i][..] else {
                unreachable!()
            };
            let v = mesh.vertices.len();
            mesh.vertices
                .push((mesh.vertices[a] + mesh.vertices[b] + mesh.vertices[c]) / 3.);
            mesh.faces[i] = vec![a, b, v];
            mesh.faces.extend([vec![b, c, v], vec![c, a, v]]);
        }
        let source = surface(&mesh);
        switch_high_valence_edges(&mut mesh, &source);
        let topo = Topology::new(&mesh);
        assert!(!topo.edges.contains_key(&(0, 3)));
        assert!(topo.edges.contains_key(&(2, 5)));
        assert!((0..6).all(|v| topo.degree(v) == 4));
        closed(&mesh);
    }
}
