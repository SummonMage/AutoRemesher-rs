/*
 *  Copyright (c) 2026 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
 *
 *  Permission is hereby granted, free of charge, to any person obtaining a copy
 *  of this software and associated documentation files (the "Software"), to deal
 *  in the Software without restriction, including without limitation the rights
 *  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *  copies of the Software, and to permit persons to whom the Software is
 *  furnished to do so, subject to the following conditions:
 *  The above copyright notice and this permission notice shall be included in all
 *  copies or substantial portions of the Software.
 *  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *  SOFTWARE.
 */
//! Polygon rewrites from AutoRemesher's quadextractor.cpp.
use crate::{PolyMesh, Progress, TriMesh, Vec3, cleanup::smooth_around_vertices};
use std::collections::{BTreeMap, HashMap, HashSet};

type Edge = (usize, usize);
type Incidence = BTreeMap<Edge, Vec<usize>>;

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

fn edges(face: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    face.iter()
        .zip(face.iter().cycle().skip(1))
        .map(|(&a, &b)| edge(a, b))
}

fn incidence(mesh: &PolyMesh) -> Incidence {
    let mut result = Incidence::new();
    for (i, face) in mesh.faces.iter().enumerate() {
        for e in edges(face) {
            result.entry(e).or_default().push(i);
        }
    }
    result
}

fn neighbors(mesh: &PolyMesh) -> Vec<HashSet<usize>> {
    let mut result = vec![HashSet::new(); mesh.vertices.len()];
    for (a, b) in mesh.faces.iter().flat_map(|f| edges(f)) {
        result[a].insert(b);
        result[b].insert(a);
    }
    result
}

fn distinct(face: &[usize]) -> bool {
    face.iter().enumerate().all(|(i, v)| !face[..i].contains(v))
}

fn unit(v: Vec3) -> Vec3 {
    let length = v.length();
    if length <= f64::EPSILON {
        Vec3::ZERO
    } else {
        v / length
    }
}

fn corner_score(vertices: &[Vec3], face: &[usize]) -> f64 {
    let n = face.len();
    let mut total = 0.;
    for (i, &v) in face.iter().enumerate() {
        let left = unit(vertices[face[(i + n - 1) % n]] - vertices[v]);
        let right = unit(vertices[face[(i + 1) % n]] - vertices[v]);
        total += left.dot(right).abs();
    }
    -total / n as f64
}

fn split_faces(mesh: &mut PolyMesh, n: usize) {
    if mesh.vertices.is_empty() || !mesh.faces.iter().any(|f| f.len() == n) {
        return;
    }
    let mut adjacent = neighbors(mesh);
    let vertices = &mesh.vertices;
    let mut result = Vec::with_capacity(mesh.faces.len());
    for face in std::mem::take(&mut mesh.faces) {
        if face.len() != n || !distinct(&face) {
            result.push(face);
            continue;
        }
        // A hexagon has only three distinct opposite pairs. For a heptagon
        // every starting corner cuts off a different quad.
        let mut best = None;
        for i in 0..if n == 6 { 3 } else { 7 } {
            let at = |offset: usize| face[(i + offset) % n];
            let (a, b) = (at(0), at(3));
            if adjacent[a].contains(&b) {
                continue;
            }
            let flow = |v: usize, direction: Vec3, excluded: [usize; 3]| {
                adjacent[v]
                    .iter()
                    .filter(|other| !excluded.contains(other))
                    .map(|&other| unit(vertices[v] - vertices[other]).dot(direction))
                    .reduce(f64::max)
                    .unwrap_or(0.)
                    .max(-1.)
            };
            let direction = unit(vertices[b] - vertices[a]);
            let mut score =
                flow(a, direction, [at(n - 1), at(1), b]) + flow(b, -direction, [at(2), at(4), a]);
            let ring: [usize; 8] = std::array::from_fn(at);
            score += corner_score(vertices, &ring[..4]);
            score += corner_score(vertices, &ring[3..=n]);
            if best.as_ref().is_none_or(|(s, _)| score > *s) {
                best = Some((score, ring));
            }
        }
        if let Some((_, ring)) = best {
            adjacent[ring[0]].insert(ring[3]);
            adjacent[ring[3]].insert(ring[0]);
            result.push(ring[..4].to_vec());
            result.push(ring[3..=n].to_vec());
        } else {
            result.push(face);
        }
    }
    mesh.faces = result;
}

pub(crate) fn split_six_edge_faces(mesh: &mut PolyMesh) {
    split_faces(mesh, 6);
}

pub(crate) fn split_seven_edge_faces(mesh: &mut PolyMesh) {
    split_faces(mesh, 7);
}

struct Route {
    rungs: Vec<Edge>,
    dissolved: Vec<usize>,
    sink: Option<usize>,
}

// Cross each quad by its opposite edge. The entire ladder must collapse
// simultaneously, without any vertex participating in two rungs.
fn walk_route(
    mesh: &PolyMesh,
    incident: &Incidence,
    start: usize,
    mut rung: Edge,
) -> Option<Route> {
    let mut route = Route {
        rungs: Vec::new(),
        dissolved: vec![start],
        sink: None,
    };
    let mut seen = HashSet::new();
    let mut current = start;
    while route.rungs.len() < 20 {
        if !seen.insert(rung.0) || !seen.insert(rung.1) {
            return None;
        }
        route.rungs.push(rung);
        let next = match incident.get(&rung)?.as_slice() {
            [_] => return Some(route),
            &[a, b] => {
                if a == current {
                    b
                } else {
                    a
                }
            }
            _ => return None,
        };
        if route.dissolved.contains(&next) {
            return None;
        }
        let face = &mesh.faces[next];
        if face.len() != 4 {
            route.sink = Some(next);
            return Some(route);
        }
        let entry = edges(face).position(|e| e == rung)?;
        route.dissolved.push(next);
        current = next;
        rung = edge(face[(entry + 2) % 4], face[(entry + 3) % 4]);
    }
    None
}

fn normal(face: &[usize], position: impl Fn(usize) -> Vec3) -> Vec3 {
    let Some((&first, rest)) = face.split_first() else {
        return Vec3::ZERO;
    };
    let origin = position(first);
    rest.windows(2)
        .map(|p| (position(p[0]) - origin).cross(position(p[1]) - origin))
        .sum()
}

// Called only for distinct vertices: the minimum corner is unique, and
// the smaller of its neighbors determines the canonical winding.
fn canonical(face: &[usize]) -> Vec<usize> {
    let start = face.iter().enumerate().min_by_key(|&(_, v)| v).unwrap().0;
    let mut result = face.to_vec();
    result.rotate_left(start);
    if result[1] > result[result.len() - 1] {
        result[1..].reverse();
    }
    result
}

// Both passes move surviving endpoints to midpoints. Validate the proposed
// faces and all affected edge counts before committing any coordinates.
fn collapse(
    mesh: &mut PolyMesh,
    rungs: &[Edge],
    strip: Option<&Route>,
    moved: &mut HashSet<usize>,
) -> bool {
    let mut mapping = HashMap::new();
    let mut positions = HashMap::new();
    for &(a, b) in rungs {
        mapping.insert(b, a);
        positions.insert(a, (mesh.vertices[a] + mesh.vertices[b]) * 0.5);
    }
    let mut rewritten = Vec::with_capacity(mesh.faces.len());
    let mut unique = HashSet::new();
    let mut counts = HashMap::new();
    for (i, face) in mesh.faces.iter().enumerate() {
        let mut candidate = Vec::with_capacity(face.len());
        let mut touched = false;
        for &v in face {
            let vertex = mapping.get(&v).copied().unwrap_or(v);
            touched |= positions.contains_key(&vertex);
            if candidate.last() != Some(&vertex) {
                candidate.push(vertex);
            }
        }
        if candidate.len() > 1 && candidate.first() == candidate.last() {
            candidate.pop();
        }
        if let Some(route) = strip {
            let sink = route.sink == Some(i);
            if route.dissolved.contains(&i) || (sink && face.len() == 3) {
                if candidate.len() >= 3 {
                    return false;
                }
                continue;
            }
            if candidate.len() + usize::from(sink) != face.len() || !distinct(&candidate) {
                return false;
            }
        } else if touched
            && (candidate.len() < 3
                || (face.len() >= 4 && candidate.len() < 4)
                || !distinct(&candidate))
        {
            return false;
        }
        if touched {
            let before = normal(face, |v| mesh.vertices[v]);
            let after = normal(&candidate, |v| {
                positions.get(&v).copied().unwrap_or(mesh.vertices[v])
            });
            // A duplicate must also contain a moved vertex, hence be touched.
            if before.dot(after) <= 0. || !unique.insert(canonical(&candidate)) {
                return false;
            }
            for (a, b) in edges(&candidate) {
                if positions.contains_key(&a) || positions.contains_key(&b) {
                    let count = counts.entry((a, b)).or_insert(0);
                    *count += 1;
                    if *count > 2 {
                        return false;
                    }
                }
            }
        }
        rewritten.push(candidate);
    }
    for (v, p) in positions {
        mesh.vertices[v] = p;
        moved.insert(v);
    }
    mesh.faces = rewritten;
    true
}

fn compact_and_smooth(mesh: &mut PolyMesh, moved: HashSet<usize>, source: &TriMesh) {
    if moved.is_empty() {
        return;
    }
    let mut indices = vec![None; mesh.vertices.len()];
    let mut vertices = Vec::new();
    for v in mesh.faces.iter_mut().flatten() {
        *v = *indices[*v].get_or_insert_with(|| {
            vertices.push(mesh.vertices[*v]);
            vertices.len() - 1
        });
    }
    mesh.vertices = vertices;
    let seeds = moved.into_iter().filter_map(|v| indices[v]).collect();
    smooth_around_vertices(mesh, &seeds, 5, source);
}

pub(crate) fn cleanup_triangles(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() {
        return;
    }
    let mut rejected = HashSet::new();
    let mut moved = HashSet::new();
    while mesh.faces.iter().any(|f| f.len() == 3) {
        let incident = incidence(mesh);
        let mut best: Option<Route> = None;
        for (i, face) in mesh.faces.iter().enumerate() {
            if face.len() != 3 || !distinct(face) {
                continue;
            }
            for e in edges(face) {
                if rejected.contains(&e) {
                    continue;
                }
                if let Some(route) = walk_route(mesh, &incident, i, e)
                    && best
                        .as_ref()
                        .is_none_or(|b| route.rungs.len() < b.rungs.len())
                {
                    best = Some(route);
                }
            }
        }
        let Some(route) = best else { break };
        if !collapse(mesh, &route.rungs, Some(&route), &mut moved) {
            rejected.insert(route.rungs[0]);
        }
    }
    compact_and_smooth(mesh, moved, source);
}

pub(crate) fn merge_shared_five_edge_faces(
    mesh: &mut PolyMesh,
    progress: &mut Progress<'_>,
    source: &TriMesh,
) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let ceiling = (mesh.faces.iter().filter(|f| f.len() == 5).count() / 2).max(1);
    let mut rejected = HashSet::new();
    let mut moved = HashSet::new();
    let mut merges = 0;
    loop {
        progress(
            (merges as f64 / ceiling as f64).min(0.99),
            "Merging shared five edge faces",
        );
        let adjacent = neighbors(mesh);
        // Match std::map iteration: try the lexicographically first eligible edge.
        let shared = incidence(mesh)
            .into_iter()
            .find(|&(e @ (a, b), ref incident)| {
                incident.len() == 2
                    && !rejected.contains(&e)
                    && incident.iter().all(|&i| {
                        let f = &mesh.faces[i];
                        f.len() == 5 && distinct(f)
                    })
                    && adjacent[a]
                        .union(&adjacent[b])
                        .filter(|&&v| v != a && v != b)
                        .count()
                        <= 6
            });
        let Some((e, _)) = shared else { break };
        if collapse(mesh, &[e], None, &mut moved) {
            merges += 1;
        } else {
            rejected.insert(e);
        }
    }
    compact_and_smooth(mesh, moved, source);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn patch(faces: Vec<Vec<usize>>) -> PolyMesh {
        let vertices = [
            (0., -1.),
            (0., 1.),
            (-1., 1.),
            (-2., 0.),
            (-1., -1.),
            (1., -1.),
            (2., 0.),
            (1., 1.),
        ]
        .map(|(x, y)| Vec3::new(x, y, 0.))
        .to_vec();
        PolyMesh { vertices, faces }
    }

    fn source() -> TriMesh {
        TriMesh {
            vertices: patch(vec![]).vertices,
            triangles: vec![[2, 3, 4], [2, 4, 5], [5, 6, 7], [7, 2, 5]],
        }
    }

    #[test]
    fn hexagon_prefers_square_corners_and_preserves_winding() {
        let mut mesh = patch(vec![vec![2, 4, 0, 5, 7, 1]]);
        split_six_edge_faces(&mut mesh);
        assert_eq!(mesh.faces, [vec![0, 5, 7, 1], vec![1, 2, 4, 0]]);
    }

    #[test]
    fn heptagon_avoids_existing_diagonals() {
        let mut mesh = patch(vec![vec![0, 1, 2, 3, 4, 5, 6]]);
        for i in 0..6 {
            mesh.faces.push(vec![i, (i + 3) % 7, 7]);
        }
        split_seven_edge_faces(&mut mesh);
        assert_eq!(mesh.faces[..2], [vec![6, 0, 1, 2], vec![2, 3, 4, 5, 6]]);
    }

    #[test]
    fn triangle_collapses_into_pentagon_and_compacts_by_first_use() {
        let mut mesh = patch(vec![vec![1, 0, 6], vec![0, 1, 2, 3, 4]]);
        cleanup_triangles(&mut mesh, &source());
        assert_eq!(mesh.faces, [vec![0, 1, 2, 3]]);
        assert_eq!(mesh.vertices.len(), 4);
    }

    #[test]
    fn strip_collapses_as_a_unit_between_triangles() {
        let mut mesh = patch(vec![vec![3, 2, 4], vec![2, 4, 5, 7], vec![5, 7, 6]]);
        let route = walk_route(&mesh, &incidence(&mesh), 0, (2, 4)).unwrap();
        assert_eq!(route.rungs, [(2, 4), (5, 7)]);
        assert_eq!(route.sink, Some(2));
        assert!(collapse(
            &mut mesh,
            &route.rungs,
            Some(&route),
            &mut HashSet::new()
        ));
        assert!(mesh.faces.is_empty());
    }

    #[test]
    fn pentagon_merge_yields_two_quads_and_reports_progress() {
        let mut mesh = patch(vec![vec![0, 1, 2, 3, 4], vec![1, 0, 5, 6, 7]]);
        let mut progress = Vec::new();
        merge_shared_five_edge_faces(&mut mesh, &mut |f, _| progress.push(f), &source());
        assert_eq!(mesh.faces, [vec![0, 1, 2, 3], vec![0, 4, 5, 6]]);
        assert_eq!(mesh.vertices.len(), 7);
        assert_eq!(progress, [0., 0.99]);
    }

    #[test]
    fn duplicate_and_flattened_faces_reject_entire_pentagon_merge() {
        for extra in [vec![vec![0, 2, 7], vec![7, 2, 1]], vec![vec![0, 3, 6]]] {
            let mut mesh = patch(vec![vec![0, 1, 2, 3, 4], vec![1, 0, 5, 6, 7]]);
            mesh.faces.extend(extra);
            let original = mesh.clone();
            merge_shared_five_edge_faces(&mut mesh, &mut |_, _| {}, &source());
            assert_eq!(mesh.faces, original.faces);
            assert_eq!(mesh.vertices, original.vertices);
        }
    }
}
