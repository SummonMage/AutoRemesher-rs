//! Cycle extraction and boundary repair, adapted from quadextractor.cpp.
// Copyright (c) 2026 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

use crate::{
    Error, PolyMesh, Progress, TriMesh, Vec3,
    trace::{Graph, test_point_in_triangle},
};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

mod order;
pub(crate) mod projection;
pub(crate) use projection::smooth_and_project;

type Edge = (usize, usize);
struct Links {
    adjacent: Vec<order::Neighbors>,
    order: Vec<usize>,
}

impl std::ops::Deref for Links {
    type Target = [order::Neighbors];
    fn deref(&self) -> &Self::Target {
        &self.adjacent
    }
}

impl std::ops::DerefMut for Links {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.adjacent
    }
}

fn edges(face: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
}

fn unit(v: Vec3) -> Vec3 {
    let length = v.length();
    if length <= f64::EPSILON {
        Vec3::ZERO
    } else {
        v / length
    }
}

fn normal([a, b, c]: [Vec3; 3]) -> Vec3 {
    unit((b - a).cross(c - a))
}

fn collapse(links: &mut Links, points: &mut [Vec3], (a, b): Edge) {
    if !links[a].remove(&b) {
        return;
    }
    links[b].remove(&a);
    points[b] = (points[b] + points[a]) * 0.5;
    for v in std::mem::take(&mut links[a].keys) {
        links[v].remove(&a);
        links[v].insert(b);
        links[b].insert(v);
    }
}

fn simplify(links: &mut Links) {
    // Only bypass nonadjacent degree-two vertices in any one pass.
    loop {
        let mut pending = Vec::new();
        let mut marked = vec![false; links.len()];
        for &v in &links.order {
            let adjacent = &links[v];
            if adjacent.len() == 2 && !adjacent.iter().any(|&i| marked[i]) {
                pending.push(v);
                marked[v] = true;
            }
        }
        if pending.is_empty() {
            break;
        }
        for v in order::traversal(pending) {
            let (a, b) = (links[v][0], links[v][1]);
            links[v].keys.clear();
            links[a].remove(&v);
            links[b].remove(&v);
            links[a].insert(b);
            links[b].insert(a);
        }
    }
}

fn prepare(points: &mut [Vec3], connections: BTreeSet<Edge>) -> Links {
    let mut links = Links {
        adjacent: vec![order::Neighbors::default(); points.len()],
        order: Vec::new(),
    };
    for (a, b) in connections {
        if a != b {
            for v in [a, b] {
                if links[v].is_empty() {
                    links.order.push(v);
                }
            }
            links[a].insert(b);
            links[b].insert(a);
        }
    }
    links.order = order::traversal(links.order);
    // A traced grid edge can span many source triangles. Bypass those samples
    // before measuring grid edges or looking for short face cycles.
    simplify(&mut links);
    let mut lengths = BTreeMap::new();
    let mut total = 0.;
    for &a in &links.order {
        for &b in links[a].iter() {
            if !lengths.contains_key(&(b, a)) {
                let d = points[a].distance(points[b]);
                lengths.insert((a, b), d);
                total += d;
            }
        }
    }
    let cutoff = total / lengths.len().max(1) as f64 * 0.01;
    let mut changed = false;
    for (edge, length) in lengths {
        if length <= cutoff {
            collapse(&mut links, points, edge);
            changed = true;
        }
    }
    if changed {
        simplify(&mut links);
    }

    // Snapshot triangles; a previous collapse can invalidate an overlapping one.
    let mut triangles = Vec::new();
    for (a, neighbors) in links.iter().enumerate() {
        for &b in neighbors.iter().filter(|&&b| b > a) {
            for &c in links[b].iter().filter(|&&c| c > b) {
                if neighbors.contains(&c) {
                    triangles.push([a, b, c]);
                }
            }
        }
    }
    triangles.sort_unstable();
    for triangle in triangles {
        if edges(&triangle).all(|(a, b)| links[a].contains(&b)) {
            let length = |&(a, b): &Edge| points[a].distance(points[b]);
            let shortest = edges(&triangle)
                .min_by(|a, b| length(a).total_cmp(&length(b)))
                .unwrap();
            collapse(&mut links, points, shortest);
        }
    }
    let ends: Vec<_> = links
        .iter()
        .enumerate()
        .filter_map(|(i, n)| (n.len() == 1).then_some(i))
        .collect();
    if !ends.is_empty() {
        for mut i in ends {
            while links[i].len() == 1 {
                let j = links[i].keys.pop().unwrap();
                links[j].remove(&i);
                i = j;
            }
        }
        simplify(&mut links);
    }
    links
}

fn corners(face: &[usize]) -> impl Iterator<Item = (usize, usize, usize)> + '_ {
    edges(face).enumerate().map(|(i, (a, b))| {
        let c = face[(i + 2) % face.len()];
        (a.min(c), b, a.max(c))
    })
}

#[derive(Default)]
struct Faces {
    rings: Vec<Vec<usize>>,
    half: BTreeSet<Edge>,
    used: HashSet<(usize, usize, usize)>,
}

impl Faces {
    fn add(&mut self, ring: Vec<usize>) {
        self.half.extend(edges(&ring));
        self.rings.push(ring);
    }

    fn accept(&mut self, ring: &[usize], points: &[Vec3], normals: &[Vec3]) {
        if corners(ring).any(|c| self.used.contains(&c)) {
            return;
        }
        let center = ring.iter().map(|&v| points[v]).sum::<Vec3>() / ring.len() as f64;
        let n = edges(ring)
            .map(|(a, b)| normal([points[a], points[b], center]))
            .sum::<Vec3>();
        let original = ring.iter().map(|&v| normals[v]).sum::<Vec3>();
        let dot = unit(n).dot(unit(original));
        if dot.abs() <= 0.259 {
            return;
        }
        let mut face = ring.to_vec();
        if dot < 0. {
            face.reverse();
        }
        if edges(&face).any(|edge| self.half.contains(&edge)) {
            return;
        }
        self.used.extend(corners(&face));
        self.add(face);
    }

    // The triangle round only checks the first third-hop neighbor. In
    // longer rounds a triangle closure is skipped rather than ending the loop.
    fn walk(
        &mut self,
        path: &mut Vec<usize>,
        size: usize,
        links: &Links,
        points: &[Vec3],
        normals: &[Vec3],
    ) {
        let a = *path.last().unwrap();
        for &b in links[a].iter() {
            if size == 3 && path.len() == 3 && b != path[0] {
                break;
            }
            if size > 3 && path.len() == 3 && b == path[0] {
                continue;
            }
            if path.len() >= 3 && b == path[0] {
                if size == path.len() {
                    self.accept(path, points, normals);
                }
                break;
            }
            if path.len() == size
                || path.contains(&b)
                || (self.half.contains(&(a, b)) && self.half.contains(&(b, a)))
            {
                continue;
            }
            path.push(b);
            self.walk(path, size, links, points, normals);
            path.pop();
        }
    }

    fn extract(links: &Links, points: &[Vec3], normals: &[Vec3]) -> Self {
        let mut faces = Self::default();
        let mut path = Vec::with_capacity(7);
        for size in [4, 5, 6, 7, 3] {
            for &start in &links.order {
                if links[start].is_empty() {
                    continue;
                }
                path.push(start);
                faces.walk(&mut path, size, links, points, normals);
                path.pop();
            }
        }
        faces
    }
}

fn boundaries(half: &BTreeSet<Edge>) -> Vec<Vec<usize>> {
    let mut next = BTreeMap::new();
    for &(a, b) in half {
        if !half.contains(&(b, a)) {
            next.entry(a).and_modify(|to| *to = None).or_insert(Some(b));
        }
    }
    let mut loops = Vec::new();
    for start in order::traversal(next.keys().copied().collect()) {
        let mut ring = Vec::new();
        let mut v = start;
        while let Some(to) = next.remove(&v) {
            ring.push(v);
            let Some(to) = to else { break };
            v = to;
        }
        if v == start && ring.len() >= 3 {
            loops.push(ring);
        }
    }
    loops
}

impl Faces {
    fn fill(&mut self, points: &[Vec3]) {
        for mut ring in boundaries(&self.half) {
            if ring.len() > 65 {
                continue;
            }
            // Retry stalled ears without the positive-score requirement.
            // Do not re-emit an already completed four-vertex cap.
            for strict in [true, false] {
                while ring.len() > 4 && self.clip(&mut ring, points, strict) {}
                if ring.len() <= 4 {
                    if ring.len() >= 3 {
                        ring.reverse();
                        self.add(ring);
                    }
                    break;
                }
            }
        }
    }

    fn clip(&mut self, ring: &mut Vec<usize>, points: &[Vec3], strict: bool) -> bool {
        let n = ring.len();
        let candidate = |i: usize| {
            [
                ring[(i + 2) % n],
                ring[(i + 1) % n],
                ring[i],
                ring[(i + n - 1) % n],
            ]
        };
        let mut scores: Vec<_> = (0..n)
            .map(|i| {
                let [k, j, i0, h] = candidate(i).map(|v| points[v]);
                (i, unit(h - i0).dot(unit(k - j)))
            })
            .collect();
        scores.sort_by(|a, b| a.1.total_cmp(&b.1));
        for (i, score) in scores.into_iter().rev() {
            if strict && score <= 0. {
                break;
            }
            let face = candidate(i);
            if edges(&face).any(|e| self.half.contains(&e)) {
                continue;
            }
            let rest: Vec<_> = ring.iter().copied().filter(|v| !face.contains(v)).collect();
            let [a, b, c, d] = face;
            if test_point_in_triangle(points, [a, b, c], &rest)
                || test_point_in_triangle(points, [c, d, a], &rest)
            {
                continue;
            }
            self.add(face.to_vec());
            let j = (i + 1) % n;
            ring.remove(i.max(j));
            ring.remove(i.min(j));
            return true;
        }
        false
    }

    fn remove_isolated(&mut self) -> bool {
        let mut owner = HashMap::new();
        for (i, ring) in self.rings.iter().enumerate() {
            for edge in edges(ring) {
                owner.insert(edge, i);
            }
        }
        let mut seen = vec![false; self.rings.len()];
        let mut keep = Vec::new();
        for start in 0..self.rings.len() {
            if seen[start] {
                continue;
            }
            let mut component = Vec::new();
            let mut queue = VecDeque::from([start]);
            while let Some(i) = queue.pop_front() {
                if std::mem::replace(&mut seen[i], true) {
                    continue;
                }
                for (a, b) in edges(&self.rings[i]) {
                    if let Some(&other) = owner.get(&(b, a)) {
                        queue.push_back(other);
                    }
                }
                component.push(i);
            }
            if component.len() > keep.len() {
                keep = component;
            }
        }
        if keep.is_empty() {
            return false;
        }
        self.rings = keep
            .into_iter()
            .map(|i| std::mem::take(&mut self.rings[i]))
            .collect();
        true
    }

    fn remove_non_manifold(&mut self, count: usize) -> bool {
        let half: HashSet<_> = self.rings.iter().flat_map(|ring| edges(ring)).collect();
        let mut open = vec![0; count];
        for &(a, b) in &half {
            if !half.contains(&(b, a)) {
                open[a] += 1;
                open[b] += 1;
            }
        }
        let before = self.rings.len();
        self.rings.retain(|ring| ring.iter().all(|&v| open[v] <= 2));
        before != self.rings.len()
    }

    fn finish(mut self, points: &[Vec3]) -> PolyMesh {
        let mut changed = self.remove_isolated();
        while self.remove_non_manifold(points.len()) {
            changed = true;
            self.remove_isolated();
        }
        if changed {
            self.half = self.rings.iter().flat_map(|ring| edges(ring)).collect();
            self.fill(points);
        }
        let mut remap = vec![usize::MAX; points.len()];
        for &v in self.rings.iter().flatten() {
            remap[v] = 0;
        }
        let mut vertices = Vec::new();
        for (i, index) in remap.iter_mut().enumerate() {
            if *index != usize::MAX {
                *index = vertices.len();
                vertices.push(points[i]);
            }
        }
        for v in self.rings.iter_mut().flatten() {
            *v = remap[*v];
        }
        PolyMesh {
            vertices,
            faces: self.rings,
        }
    }
}

pub(crate) fn assemble(
    mesh: &TriMesh,
    graph: Graph,
    progress: &mut Progress<'_>,
) -> Result<PolyMesh, Error> {
    progress(0.21, "Extracting edges");
    let Graph {
        mut points,
        sources,
        edges,
    } = graph;
    if points.len() != sources.len()
        || sources.iter().any(|&v| v >= mesh.triangles.len())
        || edges.iter().any(|&(a, b)| a.max(b) >= points.len())
    {
        return Err(Error::Stage("Invalid traced graph indices".into()));
    }
    let links = prepare(&mut points, edges);
    progress(0.25, "Extracting mesh");
    let normals: Vec<_> = sources
        .iter()
        .map(|&t| normal(mesh.triangles[t].map(|v| mesh.vertices[v])))
        .collect();
    let mut faces = Faces::extract(&links, &points, &normals);
    progress(0.29, "Fixing holes");
    faces.fill(&points);
    progress(0.30, "Removing non-manifold faces");
    let mut result = faces.finish(&points);
    progress(0.31, "Smoothing and projecting");
    smooth_and_project(&mut result, mesh, 5, None);
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn four_edge_boundary_gets_one_cap_not_two() {
        let points = [Vec3::ZERO, Vec3::X, Vec3::X + Vec3::Y, Vec3::Y, Vec3::Z];
        let mut faces = Faces::default();
        for i in 0..4 {
            faces.add(vec![i, (i + 1) % 4, 4]);
        }
        faces.fill(&points);
        assert_eq!(faces.rings.len(), 5);
        assert_eq!(faces.rings[4].len(), 4);
        assert!(boundaries(&faces.half).is_empty());
    }

    #[test]
    fn subdivided_cube_without_short_edges_extracts_a_closed_shell() {
        // Midpoints represent crossings of source triangles. Without initial
        // simplification every face has eight edges, beyond the search limit.
        let mut points = Vec::new();
        let mut connections = BTreeSet::new();
        for i in 0..8 {
            points.push(Vec3::new(
                (i & 1) as f64,
                ((i >> 1) & 1) as f64,
                ((i >> 2) & 1) as f64,
            ));
        }
        for i in 0..8 {
            for axis in [1, 2, 4] {
                let j = i | axis;
                if i != j {
                    let mid = points.len();
                    points.push((points[i] + points[j]) * 0.5);
                    connections.extend([(i, mid), (mid, j)]);
                }
            }
        }
        let links = prepare(&mut points, connections);
        let normals: Vec<_> = points.iter().map(|p| unit(*p - Vec3::splat(0.5))).collect();
        let faces = Faces::extract(&links, &points, &normals);
        assert_eq!(faces.rings.len(), 6);
        assert!(faces.rings.iter().all(|ring| ring.len() == 4));
        assert_eq!(faces.half.len(), 24);
        assert!(
            faces
                .half
                .iter()
                .all(|&(a, b)| faces.half.contains(&(b, a)))
        );
    }
}
