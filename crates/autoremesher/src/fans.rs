//! Local polygon rewrites from QuadExtractor. Rebuild incidence after each
//! independent batch; vertex and face scans deliberately use index order.
use crate::{PolyMesh, TriMesh, Vec3, cleanup::smooth_around_vertices};
use std::collections::{HashMap, HashSet};

type Edge = (usize, usize);

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

fn edges(face: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
}

fn repeated(face: &[usize]) -> bool {
    face.iter().enumerate().any(|(i, v)| face[..i].contains(v))
}

// Only called for simple polygons: the smallest vertex fixes the rotation.
fn canonical(face: &[usize]) -> Vec<usize> {
    let mut key = face.to_vec();
    if let Some((i, _)) = face.iter().enumerate().min_by_key(|&(_, v)| v) {
        key.rotate_left(i);
        if key.len() > 2 && key[1] > key[key.len() - 1] {
            key[1..].reverse();
        }
    }
    key
}

fn normal(mesh: &PolyMesh, face: &[usize]) -> Vec3 {
    let origin = mesh.vertices[face[0]];
    face[1..]
        .windows(2)
        .map(|pair| (mesh.vertices[pair[0]] - origin).cross(mesh.vertices[pair[1]] - origin))
        .sum()
}

fn preserves_winding(old: Vec3, new: Vec3) -> bool {
    old.abs().max_element() > f64::EPSILON
        && new.abs().max_element() > f64::EPSILON
        && old.dot(new) > 0.
}

struct Incidence {
    neighbors: Vec<HashSet<usize>>,
    faces: Vec<Vec<usize>>,
    edge_faces: HashMap<Edge, Vec<usize>>,
    border: Vec<bool>,
}

impl Incidence {
    fn new(mesh: &PolyMesh) -> Self {
        let n = mesh.vertices.len();
        let mut result = Self {
            neighbors: vec![HashSet::new(); n],
            faces: vec![Vec::new(); n],
            edge_faces: HashMap::new(),
            border: vec![false; n],
        };
        for (i, face) in mesh.faces.iter().enumerate() {
            for (a, b) in edges(face) {
                result.neighbors[a].insert(b);
                result.neighbors[b].insert(a);
                result.faces[a].push(i);
                result.edge_faces.entry(edge(a, b)).or_default().push(i);
            }
        }
        for (&(a, b), faces) in &result.edge_faces {
            if faces.len() != 2 {
                result.border[a] = true;
                result.border[b] = true;
            }
        }
        result
    }

    // Walk across the outgoing edge of each face. A disconnected fan must
    // not look like a smaller, valid fan just because the walk closed.
    fn fan_run(&self, mesh: &PolyMesh, v: usize) -> Option<[usize; 3]> {
        let n = self.neighbors[v].len();
        if !(4..=6).contains(&n) || self.border[v] || self.faces[v].len() != n {
            return None;
        }
        let start = self.faces[v][0];
        let mut current = start;
        let mut fan = [0; 6];
        let (mut triangle, mut pentagon) = (None, None);
        for (i, slot) in fan.iter_mut().enumerate().take(n) {
            *slot = current;
            let face = &mesh.faces[current];
            if repeated(face) {
                return None;
            }
            match face.len() {
                3 if triangle.is_none() => triangle = Some(i),
                4 => (),
                5 if pentagon.is_none() => pentagon = Some(i),
                _ => return None,
            }
            let at = face.iter().position(|&p| p == v)?;
            let key = edge(v, face[(at + 1) % face.len()]);
            let &[a, b] = self.edge_faces.get(&key)?.as_slice() else {
                return None;
            };
            current = if a == current { b } else { a };
            if (current == start) != (i + 1 == n) {
                return None;
            }
        }
        let (tri, pent) = (triangle?, pentagon?);
        let gap = (pent + n - tri) % n;
        if gap.min(n - gap) != 2 {
            return None;
        }
        let first = if gap == 2 { tri } else { pent };
        Some(std::array::from_fn(|i| fan[(first + i) % n]))
    }

    fn octagon(&self, mesh: &PolyMesh, v: usize, run: [usize; 3]) -> Option<[usize; 8]> {
        let directed: HashSet<_> = run.iter().flat_map(|&f| edges(&mesh.faces[f])).collect();
        let mut next = HashMap::new();
        let mut buried = Vec::new();
        for &(a, b) in &directed {
            if directed.contains(&(b, a)) {
                if a != v && b != v {
                    return None;
                }
                if a < b {
                    buried.push([a, b]);
                }
            } else if next.insert(a, b).is_some() {
                return None;
            }
        }
        if next.len() != 8 || buried.len() != 2 {
            return None;
        }
        let mut corners = [0; 8];
        let mut walk = v;
        for corner in &mut corners {
            *corner = walk;
            walk = next.remove(&walk)?;
        }
        if walk != v {
            return None;
        }
        // Every other corner gains a spoke after the two inner edges vanish.
        for &p in corners.iter().step_by(2) {
            let lost = buried.iter().filter(|e| e.contains(&p)).count();
            if self.neighbors[p].len() + 1 > 6 + lost {
                return None;
            }
        }
        Some(corners)
    }
}

pub(crate) fn convert_triangle_and_five_edge_fans(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut converted = HashSet::new();
    loop {
        let topology = Incidence::new(mesh);
        let mut touched = HashSet::new();
        for v in 0..mesh.vertices.len() {
            if touched.contains(&v) {
                continue;
            }
            let Some(run) = topology.fan_run(mesh, v) else {
                continue;
            };
            let Some(oct) = topology.octagon(mesh, v, run) else {
                continue;
            };
            if oct.iter().any(|p| touched.contains(p)) {
                continue;
            }
            let center = mesh.vertices.len();
            let position = oct
                .iter()
                .step_by(2)
                .map(|&p| mesh.vertices[p])
                .sum::<Vec3>()
                / 4.;
            mesh.vertices.push(position);
            let quads = [0, 2, 4, 6].map(|i| vec![oct[i], oct[i + 1], oct[(i + 2) % 8], center]);
            let old: Vec3 = run.iter().map(|&f| normal(mesh, &mesh.faces[f])).sum();
            if quads
                .iter()
                .any(|quad| !preserves_winding(old, normal(mesh, quad)))
            {
                mesh.vertices.pop();
                continue;
            }
            for (i, quad) in quads.into_iter().enumerate() {
                if i < run.len() {
                    mesh.faces[run[i]] = quad;
                } else {
                    mesh.faces.push(quad);
                }
            }
            touched.extend(oct);
            converted.extend(oct);
            converted.insert(center);
        }
        if touched.is_empty() {
            break;
        }
    }
    if !converted.is_empty() {
        smooth_around_vertices(mesh, &converted, 5, source);
    }
}

// Remove unused points in order of first occurrence and carry smoothing seeds
// through the same permutation, dropping any consumed in a later round.
fn compact_and_smooth(mesh: &mut PolyMesh, seeds: HashSet<usize>, source: &TriMesh) {
    if seeds.is_empty() {
        return;
    }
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

// Affected faces all contain the new point, so duplicates can only be
// among those faces. Validate the entire patch before changing any face.
fn collapsed_patch(
    mesh: &PolyMesh,
    topology: &Incidence,
    removed: usize,
    pair: [usize; 2],
) -> Option<Vec<(usize, Vec<usize>)>> {
    let center = mesh.vertices.len() - 1;
    let mut changes = Vec::new();
    let mut unique = HashSet::new();
    let mut counts = HashMap::new();
    for &i in pair.iter().flat_map(|&p| &topology.faces[p]) {
        if i == removed {
            continue;
        }
        let face = &mesh.faces[i];
        let candidate: Vec<_> = face
            .iter()
            .map(|&p| if pair.contains(&p) { center } else { p })
            .collect();
        if repeated(&candidate)
            || !preserves_winding(normal(mesh, face), normal(mesh, &candidate))
            || !unique.insert(canonical(&candidate))
        {
            return None;
        }
        for (a, b) in edges(&candidate) {
            if a == center || b == center {
                let count = counts.entry(edge(a, b)).or_insert(0);
                *count += 1;
                if *count > 2 {
                    return None;
                }
            }
        }
        changes.push((i, candidate));
    }
    Some(changes)
}

pub(crate) fn collapse_three_valence_diagonals(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut rejected = HashSet::new();
    let mut collapsed = HashSet::new();
    'round: loop {
        let topology = Incidence::new(mesh);
        let neighbors = &topology.neighbors;
        for i in 0..mesh.faces.len() {
            let face = &mesh.faces[i];
            if face.len() != 4 || repeated(face) || face.iter().any(|&v| topology.border[v]) {
                continue;
            }
            for j in 0..2 {
                let (a, b) = (face[j], face[j + 2]);
                let sides = [face[j + 1], face[(j + 3) % 4]];
                // Both side corners lose a neighbor and must not become doublets.
                if rejected.contains(&edge(a, b))
                    || [a, b]
                        .iter()
                        .any(|&p| neighbors[p].len() != 3 || topology.faces[p].len() != 3)
                    || sides.iter().any(|&p| neighbors[p].len() < 4)
                    || neighbors[a].contains(&b)
                    || neighbors[a].intersection(&neighbors[b]).count() != 2
                {
                    continue;
                }
                let center = mesh.vertices.len();
                mesh.vertices
                    .push((mesh.vertices[a] + mesh.vertices[b]) * 0.5);
                let Some(changes) = collapsed_patch(mesh, &topology, i, [a, b]) else {
                    mesh.vertices.pop();
                    rejected.insert(edge(a, b));
                    continue;
                };
                for (index, candidate) in changes {
                    mesh.faces[index] = candidate;
                }
                mesh.faces.remove(i);
                collapsed.extend(sides);
                collapsed.insert(center);
                continue 'round;
            }
        }
        break;
    }
    compact_and_smooth(mesh, collapsed, source);
}

fn quad_from(face: &[usize], middle: usize) -> Option<[usize; 3]> {
    if face.len() != 4 || repeated(face) {
        return None;
    }
    let at = face.iter().position(|&p| p == middle)?;
    Some(std::array::from_fn(|i| face[(at + 1 + i) % 4]))
}

pub(crate) fn merge_double_shared_edge_quads(mesh: &mut PolyMesh, source: &TriMesh) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut merged = HashSet::new();
    loop {
        let topology = Incidence::new(mesh);
        let mut existing: HashSet<_> = mesh
            .faces
            .iter()
            .filter(|f| f.len() == 4 && !repeated(f))
            .map(|f| canonical(f))
            .collect();
        let mut touched = HashSet::new();
        let mut removed = HashSet::new();
        for (middle, incident) in topology.faces.iter().enumerate() {
            let &[a, b] = incident.as_slice() else {
                continue;
            };
            if a == b || topology.neighbors[middle].len() != 2 || touched.contains(&middle) {
                continue;
            }
            let Some([next, first, prev]) = quad_from(&mesh.faces[a], middle) else {
                continue;
            };
            let Some([p, second, n]) = quad_from(&mesh.faces[b], middle) else {
                continue;
            };
            let quad = vec![first, prev, second, next];
            if (prev, next) != (p, n) || repeated(&quad) || quad.iter().any(|v| touched.contains(v))
            {
                continue;
            }
            let old = normal(mesh, &mesh.faces[a]) + normal(mesh, &mesh.faces[b]);
            if !preserves_winding(old, normal(mesh, &quad)) || !existing.insert(canonical(&quad)) {
                continue;
            }
            touched.insert(middle);
            touched.extend(quad.iter().copied());
            merged.extend(quad.iter().copied());
            mesh.faces[a] = quad;
            removed.insert(b);
        }
        if removed.is_empty() {
            break;
        }
        let mut index = 0;
        mesh.faces.retain(|_| {
            index += 1;
            !removed.contains(&(index - 1))
        });
    }
    compact_and_smooth(mesh, merged, source);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plane() -> TriMesh {
        TriMesh {
            vertices: vec![
                Vec3::new(-10., -10., 0.),
                Vec3::new(10., -10., 0.),
                Vec3::new(0., 10., 0.),
            ],
            triangles: vec![[0, 1, 2]],
        }
    }

    fn patch(points: &[(i32, i32)], faces: Vec<Vec<usize>>) -> PolyMesh {
        PolyMesh {
            vertices: points
                .iter()
                .map(|&(x, y)| Vec3::new(x.into(), y.into(), 0.))
                .collect(),
            faces,
        }
    }

    fn check(mesh: &PolyMesh) {
        let mut directed = HashSet::new();
        for f in &mesh.faces {
            assert!(!repeated(f));
            assert!(normal(mesh, f).z > 0.);
            for e in edges(f) {
                // At most one face in each direction along an edge.
                assert!(directed.insert(e));
            }
        }
    }

    #[test]
    fn triangle_quad_pentagon_becomes_four_quads() {
        let mut mesh = patch(
            &[
                (0, 0),
                (2, 0),
                (0, 2),
                (0, -2),
                (2, -2),
                (-2, 0),
                (-2, -2),
                (-1, -3),
                (-2, 2),
            ],
            vec![
                vec![0, 1, 2],
                vec![0, 3, 4, 1],
                vec![0, 5, 6, 7, 3],
                vec![0, 2, 8, 5],
            ],
        );
        check(&mesh);
        let mut open = mesh.clone();
        open.faces.pop();
        let before = open.faces.clone();
        convert_triangle_and_five_edge_fans(&mut open, &plane());
        assert_eq!(open.faces, before);
        convert_triangle_and_five_edge_fans(&mut mesh, &plane());
        assert_eq!(mesh.vertices.len(), 10);
        assert_eq!(
            mesh.faces,
            vec![
                vec![0, 5, 6, 9],
                vec![6, 7, 3, 9],
                vec![3, 4, 1, 9],
                vec![0, 2, 8, 5],
                vec![1, 2, 0, 9]
            ]
        );
        check(&mesh);
    }

    #[test]
    fn opposite_three_valence_points_close_an_interior_quad() {
        let mut mesh = patch(
            &[
                (-1, 0),
                (0, -2),
                (1, 0),
                (0, 2),
                (-4, 0),
                (-4, -4),
                (4, -4),
                (4, 0),
                (4, 4),
                (-4, 4),
            ],
            vec![
                vec![0, 1, 2, 3],
                vec![1, 0, 4, 5],
                vec![2, 1, 6, 7],
                vec![3, 2, 7, 8],
                vec![0, 3, 9, 4],
                vec![1, 5, 6],
                vec![3, 8, 9],
            ],
        );
        check(&mesh);
        let mut border = mesh.clone();
        border.faces.pop();
        let before = border.faces.clone();
        collapse_three_valence_diagonals(&mut border, &plane());
        assert_eq!(border.faces, before);
        collapse_three_valence_diagonals(&mut mesh, &plane());
        assert_eq!(mesh.vertices.len(), 9);
        assert_eq!(
            mesh.faces,
            vec![
                vec![0, 1, 2, 3],
                vec![1, 0, 4, 5],
                vec![6, 1, 5, 7],
                vec![1, 6, 8, 2],
                vec![0, 3, 4],
                vec![6, 7, 8]
            ]
        );
        check(&mesh);
    }

    #[test]
    fn double_shared_edges_merge_unless_quad_already_exists() {
        let mut mesh = patch(
            &[(0, 0), (1, 0), (1, 1), (0, 1), (-1, 0)],
            vec![vec![0, 1, 2, 3], vec![0, 3, 4, 1]],
        );
        check(&mesh);
        let mut duplicate = mesh.clone();
        duplicate.faces.push(vec![1, 4, 3, 2]);
        let before = duplicate.faces.clone();
        merge_double_shared_edge_quads(&mut duplicate, &plane());
        assert_eq!(duplicate.faces, before);
        merge_double_shared_edge_quads(&mut mesh, &plane());
        assert_eq!(mesh.vertices.len(), 4);
        assert_eq!(mesh.faces, vec![vec![0, 1, 2, 3]]);
        check(&mesh);
    }
}
