//! Integer isolines and singular-line repair, adapted from quadextractor.cpp.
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

use crate::{Error, Param, Preview, Progress, TriMesh, Vec2, Vec3, topology::PositionKey};
use std::collections::{BTreeMap, BTreeSet, HashSet};

type Edge = (usize, usize);
const MAX_WALK: usize = 32;

#[derive(Default)]
pub(crate) struct Graph {
    pub points: Vec<Vec3>,
    pub sources: Vec<usize>,
    pub edges: BTreeSet<Edge>,
}

#[derive(Clone, Copy)]
struct Info {
    triangle: usize,
    line: Option<(usize, i32)>,
}

// Graph edges preserve direction. Metadata and branch counts are undirected.
#[derive(Default)]
struct Tracer {
    graph: Graph,
    indices: BTreeMap<PositionKey, usize>,
    info: BTreeMap<Edge, Info>,
    added: BTreeSet<Edge>,
}

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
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

fn tangent(v: Vec3, n: Vec3) -> Vec3 {
    v - n * v.dot(n)
}

#[derive(Clone, Copy)]
struct Point {
    position: Vec3,
    uv: Vec2,
}

impl Point {
    fn interpolate(self, other: Self, t: f64) -> Self {
        Self {
            position: self.position * (1. - t) + other.position * t,
            uv: self.uv * (1. - t) + other.uv * t,
        }
    }
}

type Lines = BTreeMap<i32, Vec<[Point; 2]>>;

fn isolines(corners: &[Point; 3], axis: usize) -> Lines {
    let mut lines = Lines::new();
    let mut hits = BTreeMap::<i32, Vec<Point>>::new();
    for j in 0..3 {
        let (a, b) = (corners[j], corners[(j + 1) % 3]);
        let (u, v) = (a.uv[axis], b.uv[axis]);
        let distance = (u - v).abs();
        let collapsed = (u.trunc() - u).abs() <= f64::EPSILON && distance <= f64::EPSILON;
        if collapsed {
            lines.entry(u as i32).or_default().push([a, b]);
        }
        // Truncation toward zero alone would miss a crossing at zero.
        if u as i32 == v as i32 && (u > 0.) == (v > 0.) {
            continue;
        }
        let (low, high) = if u < v { (a, b) } else { (b, a) };
        for level in low.uv[axis] as i32..=high.uv[axis] as i32 {
            let t = (f64::from(level) - low.uv[axis]) / distance;
            if !(0.0..=1.0).contains(&t)
                || (collapsed && (t <= f64::EPSILON || (1. - t) <= f64::EPSILON))
            {
                continue;
            }
            hits.entry(level)
                .or_default()
                .push(low.interpolate(high, t));
        }
    }
    for (level, points) in hits {
        let segments = lines.entry(level).or_default();
        for (i, &p) in points.iter().enumerate() {
            segments.push([p, points[(i + 1) % points.len()]]);
        }
    }
    lines
}

fn subdivide(target: [Point; 2], splits: &Lines, axis: usize) -> Vec<[Point; 2]> {
    let mut segments = vec![target];
    for cutters in splits.values() {
        let cut = cutters[0][0].uv[axis];
        for i in (0..segments.len()).rev() {
            let [a, b] = segments[i];
            let distance = (a.uv[axis] - b.uv[axis]).abs();
            if distance <= f64::EPSILON {
                continue;
            }
            let (low, high, end) = if a.uv[axis] < b.uv[axis] {
                (a, b, 1)
            } else {
                (b, a, 0)
            };
            if cut < low.uv[axis] || cut > high.uv[axis] {
                continue;
            }
            let mid = low.interpolate(high, (cut - low.uv[axis]) / distance);
            segments[i][end] = mid;
            segments.push([mid, high]);
        }
    }
    segments
}

impl Tracer {
    fn point(&mut self, p: Vec3, triangle: usize) -> usize {
        *self.indices.entry(PositionKey::new(p)).or_insert_with(|| {
            let index = self.graph.points.len();
            self.graph.points.push(p);
            self.graph.sources.push(triangle);
            index
        })
    }

    fn extract(&mut self, corners: [Point; 3], triangle: usize) {
        let lines = [isolines(&corners, 0), isolines(&corners, 1)];
        for axis in 0..2 {
            for (&level, targets) in &lines[axis] {
                let info = Info {
                    triangle,
                    line: Some((axis, level)),
                };
                for &target in targets {
                    for [a, b] in subdivide(target, &lines[1 - axis], 1 - axis) {
                        // GCC evaluates the reference addConnection arguments right to left.
                        let to = self.point(b.position, triangle);
                        let from = self.point(a.position, triangle);
                        if from != to {
                            self.graph.edges.insert((from, to));
                            self.info.entry(edge(from, to)).or_insert(info);
                        }
                    }
                }
            }
        }
    }

    fn preview(&self, param: &Param, preview: &mut Preview) {
        let changed = |index: usize| {
            let t = self.graph.sources[index];
            param.original_uvs.len() == param.uvs.len() && param.original_uvs[t] != param.uvs[t]
        };
        preview.connections = self
            .graph
            .edges
            .iter()
            .map(|&(a, b)| {
                let flag = if self.added.contains(&edge(a, b)) {
                    2
                } else {
                    u8::from(changed(a) || changed(b))
                };
                (self.graph.points[a], self.graph.points[b], flag)
            })
            .collect();
    }
}

pub(crate) fn trace(
    mesh: &TriMesh,
    param: &Param,
    preview: Option<&mut Preview>,
    progress: &mut Progress<'_>,
) -> Result<Graph, Error> {
    progress(0., "Extracting connections");
    if mesh.triangles.len() != param.uvs.len() {
        return Err(Error::Stage("Expected one UV triple per triangle".into()));
    }
    let mut tracer = Tracer::default();
    for (triangle, indices) in mesh.triangles.iter().enumerate() {
        let uvs = param.uvs[triangle];
        if uvs
            .iter()
            .any(|uv| !uv.is_finite() || uv.abs().max_element() > f64::from(i32::MAX))
        {
            return Err(Error::Stage(format!("Invalid UVs for triangle {triangle}")));
        }
        let corners = std::array::from_fn(|i| Point {
            position: mesh.vertices[indices[i]],
            uv: uvs[i],
        });
        tracer.extract(corners, triangle);
    }
    progress(0.07, "Holding singular lines");
    if !param.singular.is_empty() {
        tracer.hold(mesh, &param.singular);
    }
    if let Some(preview) = preview {
        tracer.preview(param, preview);
    }
    Ok(tracer.graph)
}

type Branches = Vec<BTreeSet<usize>>;

struct Crossing {
    position: Vec3,
    edge: Edge,
    normal: Vec3,
}

struct Walk<'a> {
    local: BTreeMap<Edge, Info>,
    normals: &'a [Vec3],
    points: &'a [Vec3],
    branches: &'a Branches,
    behind: [usize; 2],
    average: f64,
}

impl Walk<'_> {
    fn ahead(&self, position: Vec3, direction: Vec3) -> Option<usize> {
        let mut limit = 12. * self.average;
        let threshold = (std::f64::consts::PI * 30. / 180.).cos();
        let mut node = None;
        for &(a, b) in self.local.keys() {
            for i in [a, b] {
                if self.behind.contains(&i) || self.branches[i].len() <= 2 {
                    continue;
                }
                let offset = self.points[i] - position;
                let distance = offset.length();
                if distance > f64::EPSILON
                    && distance < limit
                    && (offset / distance).dot(direction) >= threshold
                {
                    node = Some(i);
                    limit = distance;
                }
            }
        }
        node
    }

    fn crossing(
        &self,
        position: Vec3,
        direction: Vec3,
        mut limit: f64,
        node: Option<usize>,
    ) -> Option<Crossing> {
        let tolerance = self.average * 0.5;
        let mut result = None;
        for (&(a, b), info) in &self.local {
            if [a, b]
                .iter()
                .any(|i| self.behind.contains(i) || Some(*i) == node)
            {
                continue;
            }
            let v = self.points[b] - self.points[a];
            if direction.dot(unit(v)).abs() > 0.9 {
                continue;
            }
            let offset = self.points[a] - position;
            let dot = direction.dot(v);
            let denominator = v.dot(v) - dot * dot;
            let t = if denominator.abs() <= f64::EPSILON {
                0.
            } else {
                ((dot * direction.dot(offset) - v.dot(offset)) / denominator).clamp(0., 1.)
            };
            let point = self.points[a] + v * t;
            let distance = (point - position).dot(direction);
            if distance <= tolerance || distance >= limit {
                continue;
            }
            let normal = self.normals[info.triangle];
            let miss = point - (position + direction * distance);
            if tangent(miss, normal).length() <= tolerance {
                result = Some(Crossing {
                    position: point,
                    edge: (a, b),
                    normal,
                });
                limit = distance;
            }
        }
        result
    }

    fn follow(&self, mut position: Vec3, mut direction: Vec3) -> Option<(Vec<Crossing>, usize)> {
        let mut path = Vec::new();
        let mut node = None;
        for _ in 0..MAX_WALK {
            node = node.or_else(|| self.ahead(position, direction));
            let mut limit = f64::MAX;
            if let Some(i) = node {
                let offset = self.points[i] - position;
                limit = offset.length();
                direction = unit(offset);
            }
            let Some(crossing) = self.crossing(position, direction, limit, node) else {
                break;
            };
            position = crossing.position;
            let flattened = tangent(direction, crossing.normal);
            if flattened.abs().max_element() > f64::EPSILON {
                direction = unit(flattened);
            }
            path.push(crossing);
        }
        node.map(|i| (path, i))
    }
}

impl Tracer {
    fn split(&mut self, branches: &mut Branches, crossing: Crossing) -> Option<usize> {
        let (a, b) = crossing.edge;
        let info = *self.info.get(&crossing.edge)?;
        let i = self.point(crossing.position, info.triangle);
        if i < branches.len() {
            return Some(i);
        }
        self.info.remove(&crossing.edge);
        branches.push(BTreeSet::from([a, b]));
        for (from, to) in [(a, b), (b, a)] {
            self.graph.edges.remove(&(from, to));
            self.graph.edges.insert((from, i));
            self.info.insert(edge(from, i), info);
            branches[from].remove(&to);
            branches[from].insert(i);
        }
        Some(i)
    }

    fn connect(&mut self, branches: &mut Branches, a: usize, b: usize) {
        if a == b || self.info.contains_key(&edge(a, b)) {
            return;
        }
        self.graph.edges.insert((a, b));
        self.info.insert(
            edge(a, b),
            Info {
                triangle: self.graph.sources[b],
                line: None,
            },
        );
        self.added.insert(edge(a, b));
        branches[a].insert(b);
        branches[b].insert(a);
    }

    fn tail(&self, branches: &Branches, mut previous: usize, mut current: usize) -> Vec3 {
        let line = self.info[&edge(previous, current)].line;
        for _ in 0..MAX_WALK {
            if branches[current].len() > 2 {
                break;
            }
            let Some(&next) = branches[current].iter().find(|&&n| {
                n != previous && (line.is_none() || self.info[&edge(current, n)].line == line)
            }) else {
                break;
            };
            previous = current;
            current = next;
        }
        self.graph.points[current]
    }

    fn hold(&mut self, mesh: &TriMesh, singular: &[usize]) {
        let mut branches = vec![BTreeSet::new(); self.graph.points.len()];
        for &(a, b) in self.info.keys() {
            branches[a].insert(b);
            branches[b].insert(a);
        }
        let mut around = vec![Vec::new(); mesh.vertices.len()];
        let mut normals = Vec::new();
        for (t, triangle) in mesh.triangles.iter().enumerate() {
            for &i in triangle {
                around[i].push(t);
            }
            normals.push(normal(triangle.map(|i| mesh.vertices[i])));
        }
        for &vertex in singular {
            let Some(&position) = mesh.vertices.get(vertex) else {
                continue;
            };
            let Some(&start) = self.indices.get(&PositionKey::new(position)) else {
                continue;
            };
            if branches[start].len() != 1 {
                continue;
            }
            let from = *branches[start].first().unwrap();
            let mut neighborhood = HashSet::new();
            let mut ring = vec![vertex];
            for _ in 0..10 {
                let mut next = Vec::new();
                for v in ring {
                    for &t in &around[v] {
                        if neighborhood.insert(t) {
                            next.extend(mesh.triangles[t]);
                        }
                    }
                }
                ring = next;
            }
            let mut local = BTreeMap::new();
            let mut total = 0.;
            for &(a, b) in &self.graph.edges {
                let key = edge(a, b);
                let info = self.info[&key];
                if neighborhood.contains(&info.triangle) && local.insert(key, info).is_none() {
                    total += (self.graph.points[a] - self.graph.points[b]).length();
                }
            }
            let average = total / local.len() as f64;
            if local.len() < 3 || average <= f64::EPSILON {
                continue;
            }
            let n = unit(around[vertex].iter().map(|&i| normals[i]).sum());
            let direction = unit(tangent(position - self.tail(&branches, start, from), n));
            if n == Vec3::ZERO || direction == Vec3::ZERO {
                continue;
            }
            let walk = Walk {
                local,
                normals: &normals,
                points: &self.graph.points,
                branches: &branches,
                behind: [start, from],
                average,
            };
            // Commit the splits only after finding a node to terminate the walk.
            let Some((path, node)) = walk.follow(position, direction) else {
                continue;
            };
            let mut previous = start;
            for crossing in path {
                if let Some(i) = self.split(&mut branches, crossing) {
                    self.connect(&mut branches, previous, i);
                    previous = i;
                }
            }
            self.connect(&mut branches, previous, node);
        }
    }
}

pub(crate) fn test_point_in_triangle(
    points: &[Vec3],
    triangle: [usize; 3],
    test_points: &[usize],
) -> bool {
    let corners = triangle.map(|i| points[i]);
    let origin = (corners[0] + corners[1] + corners[2]) / 3.;
    let x = unit(corners[0] - origin);
    let y = normal(corners).cross(x);
    let project = |p: Vec3| Vec2::new((p - origin).dot(x), (p - origin).dot(y));
    let [a, b, c] = corners.map(project);
    let (v0, v1) = (c - a, b - a);
    let (d00, d01, d11) = (v0.dot(v0), v0.dot(v1), v1.dot(v1));
    let inv = 1. / (d00 * d11 - d01 * d01);
    test_points.iter().any(|&i| {
        let v2 = project(points[i]) - a;
        let (d02, d12) = (v0.dot(v2), v1.dot(v2));
        let alpha = (d11 * d02 - d01 * d12) * inv;
        let beta = (d00 * d12 - d01 * d02) * inv;
        // Keep the reference's inclusive test even for a degenerate projection.
        !(alpha < 0. || beta < 0. || 1. - (alpha + beta) < 0.)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_crossings_are_split_and_shared() {
        let mesh = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            triangles: vec![[0, 1, 2]; 2],
        };
        let mut param = Param {
            uvs: vec![
                [
                    Vec2::splat(-0.25),
                    Vec2::new(0.75, -0.25),
                    Vec2::new(-0.25, 0.75)
                ];
                2
            ],
            ..Default::default()
        };
        param.original_uvs = param.uvs.clone();
        param.original_uvs[1][0].x += 0.01;
        let mut preview = Preview::default();
        let mut reports = Vec::new();
        let graph = trace(&mesh, &param, Some(&mut preview), &mut |f, name| {
            reports.push((f, name.to_string()))
        })
        .unwrap();
        assert_eq!(
            reports,
            [
                (0., "Extracting connections".into()),
                (0.07, "Holding singular lines".into())
            ]
        );
        assert_eq!(graph.sources, [0; 5]);
        let center = Vec3::new(0.25, 0.25, 0.);
        assert_eq!(graph.points[0], center);
        assert_eq!(
            graph.edges,
            BTreeSet::from([(1, 0), (0, 1), (0, 2), (0, 3), (3, 0), (0, 4)])
        );
        assert_eq!(preview.connections.len(), graph.edges.len());
        for (&(a, b), &(p, q, flag)) in graph.edges.iter().zip(&preview.connections) {
            assert_eq!((graph.points[a], graph.points[b], 0), (p, q, flag));
        }
    }

    #[test]
    fn integer_edge_without_other_crossings_is_kept() {
        let mesh = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            triangles: vec![[0, 1, 2]],
        };
        let param = Param {
            uvs: vec![[Vec2::new(0., 0.2), Vec2::new(0., 0.3), Vec2::new(-0.2, 0.4)]],
            ..Default::default()
        };
        let graph = trace(&mesh, &param, None, &mut |_, _| {}).unwrap();
        assert_eq!(graph.points, [Vec3::X, Vec3::ZERO]);
        assert_eq!(graph.edges, BTreeSet::from([(1, 0)]));
    }

    #[test]
    fn singular_walk_splits_bidirectional_crossing_and_flags_only_new_path() {
        let mesh = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            triangles: vec![[0, 1, 2]],
        };
        let mut tracer = Tracer::default();
        for (x, y) in [
            (0., 0.),
            (-1., 0.),
            (1., -0.5),
            (1., 0.5),
            (2., 0.),
            (2., 1.),
            (2., -1.),
            (3., 0.),
        ] {
            tracer.point(Vec3::new(x, y, 0.), 0);
        }
        for (a, b) in [(1, 0), (2, 3), (3, 2), (4, 5), (4, 6), (4, 7)] {
            tracer.graph.edges.insert((a, b));
            tracer.info.insert(
                edge(a, b),
                Info {
                    triangle: 0,
                    line: Some((1, 0)),
                },
            );
        }
        tracer.hold(&mesh, &[0]);
        assert_eq!(tracer.graph.points[8], Vec3::X);
        assert_eq!(
            tracer.graph.edges,
            BTreeSet::from([
                (1, 0),
                (2, 8),
                (3, 8),
                (4, 5),
                (4, 6),
                (4, 7),
                (0, 8),
                (8, 4)
            ])
        );
        let mut preview = Preview::default();
        let param = Param {
            uvs: vec![[Vec2::X; 3]],
            original_uvs: vec![[Vec2::Y; 3]],
            ..Default::default()
        };
        tracer.preview(&param, &mut preview);
        let flags: Vec<_> = preview.connections.iter().map(|c| c.2).collect();
        assert_eq!(flags, [2, 1, 1, 1, 1, 1, 1, 2]);
    }

    #[test]
    fn triangle_test_projects_onto_face_plane() {
        let points = [Vec3::ZERO, Vec3::X, Vec3::Z, Vec3::ONE, Vec3::splat(0.25)];
        assert!(!test_point_in_triangle(&points, [0, 1, 2], &[3]));
        assert!(test_point_in_triangle(&points, [0, 1, 2], &[3, 4]));
    }
}
