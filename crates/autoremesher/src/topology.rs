use crate::{TriMesh, Triangle, Vec3};
use std::collections::{HashMap, VecDeque};

const NONE: usize = usize::MAX;

#[derive(PartialOrd, Ord, PartialEq, Eq, Hash, Debug, Copy, Clone)]
pub(crate) struct PositionKey([i64; 3]);
impl PositionKey {
    pub(crate) fn new(point: Vec3) -> Self {
        Self(point.to_array().map(|x| (x * 100_000.) as i64))
    }
}

/// Ordered breadth-first traversal across *reversed* directed edges.
/// Reject ambiguous repeated directions before constructing the half-edges.
pub(crate) fn components(mesh: &TriMesh) -> Result<Vec<Vec<usize>>, crate::Error> {
    let mut edges = HashMap::with_capacity(mesh.triangles.len() * 3);
    for (i, tri) in mesh.triangles.iter().enumerate() {
        for k in 0..3 {
            let edge = (tri[k], tri[(k + 1) % 3]);
            if edges.insert(edge, i).is_some() {
                return Err(crate::Error::Mesh(format!(
                    "non-manifold or inconsistently wound edge {edge:?}"
                )));
            }
        }
    }
    let mut visited = vec![false; mesh.triangles.len()];
    let mut result = vec![];
    let mut queue = VecDeque::new();
    for root in 0..mesh.triangles.len() {
        if visited[root] {
            continue;
        }
        queue.push_back(root);
        visited[root] = true;
        let mut part = vec![];
        while let Some(i) = queue.pop_front() {
            part.push(i);
            let tri = mesh.triangles[i];
            for k in 0..3 {
                if let Some(&j) = edges.get(&(tri[(k + 1) % 3], tri[k]))
                    && !visited[j]
                {
                    visited[j] = true;
                    queue.push_back(j);
                }
            }
        }
        result.push(part);
    }
    Ok(result)
}

pub(crate) fn compact(mesh: &TriMesh, faces: &[usize]) -> TriMesh {
    compact_mapped(mesh, faces, None)
}

pub(crate) fn compact_mapped(
    mesh: &TriMesh,
    faces: &[usize],
    mut source: Option<&mut Vec<usize>>,
) -> TriMesh {
    let mut vertices = Vec::new();
    let mut remap = HashMap::new();
    let triangles = faces
        .iter()
        .map(|&i| {
            mesh.triangles[i].map(|v| {
                *remap.entry(v).or_insert_with(|| {
                    if let Some(indices) = &mut source {
                        indices.push(v);
                    }
                    vertices.push(mesh.vertices[v]);
                    vertices.len() - 1
                })
            })
        })
        .collect();
    TriMesh {
        vertices,
        triangles,
    }
}

pub(crate) struct Surface<'a> {
    pub mesh: &'a TriMesh,
    opposite: Vec<usize>,
    around: Vec<Vec<usize>>,
}
impl<'a> Surface<'a> {
    pub fn new(mesh: &'a TriMesh) -> Self {
        let mut s = Self {
            mesh,
            opposite: vec![NONE; mesh.triangles.len() * 3],
            around: vec![vec![]; mesh.vertices.len()],
        };
        // Match each new half-edge to the most recent still-free inverse.
        for c in 0..s.corner_count() {
            let start = s.corner_vertex(c);
            let end = s.corner_vertex(s.next_corner(c));
            for &other in s.around[start].iter().rev() {
                let inv = s.previous_corner(other);
                if s.corner_vertex(inv) == end && s.opposite[inv] == NONE {
                    s.opposite[c] = inv;
                    s.opposite[inv] = c;
                    break;
                }
            }
            s.around[start].push(c);
        }
        // Detach ambiguous multiple adjacencies between the same pair of faces.
        for c in 0..s.corner_count() {
            let face = s.adjacent_face(c);
            if face == NONE {
                continue;
            }
            if let Some(other) = (3 * face..3 * face + 3).find(|&o| s.adjacent_face(o) == c / 3)
                && s.corner_vertex(c) != s.corner_vertex(s.next_corner(other))
            {
                s.detach(c);
                s.detach(other);
            }
        }
        s
    }
    fn detach(&mut self, c: usize) {
        let inv = std::mem::replace(&mut self.opposite[c], NONE);
        if inv != NONE {
            self.opposite[inv] = NONE;
        }
    }
    pub fn vertex_count(&self) -> usize {
        self.mesh.vertices.len()
    }
    pub fn face_count(&self) -> usize {
        self.mesh.triangles.len()
    }
    pub fn corner_count(&self) -> usize {
        self.opposite.len()
    }
    pub fn corner_vertex(&self, c: usize) -> usize {
        self.mesh.triangles[c / 3][c % 3]
    }
    pub fn next_corner(&self, c: usize) -> usize {
        c / 3 * 3 + (c + 1) % 3
    }
    pub fn previous_corner(&self, c: usize) -> usize {
        c / 3 * 3 + (c + 2) % 3
    }
    pub fn opposite_corner(&self, c: usize) -> usize {
        self.opposite[c]
    }
    pub fn adjacent_face(&self, c: usize) -> usize {
        match self.opposite[c] {
            NONE => NONE,
            other => other / 3,
        }
    }
    pub fn is_boundary_corner(&self, c: usize) -> bool {
        self.opposite[c] == NONE
    }
    pub fn position(&self, v: usize) -> Vec3 {
        self.mesh.vertices[v]
    }
    pub fn triangle(&self, f: usize) -> &Triangle {
        &self.mesh.triangles[f]
    }
    pub fn corners_around_vertex(&self, v: usize) -> &[usize] {
        &self.around[v]
    }
    pub fn edge_vector(&self, c: usize) -> Vec3 {
        self.position(self.corner_vertex(self.next_corner(c)))
            - self.position(self.corner_vertex(c))
    }
    pub fn face_normal(&self, f: usize) -> Vec3 {
        let [a, b, c] = self.triangle(f).map(|v| self.position(v));
        let cross = (b - a).cross(c - a);
        let length = cross.length();
        // Match Vector3::normalized: division (not reciprocal multiplication)
        // preserves exact unit normals on axis-aligned planes.
        if length > f64::EPSILON {
            cross / length
        } else {
            Vec3::ZERO
        }
    }
    pub fn normal_angle(&self, c: usize) -> f64 {
        let other = self.adjacent_face(c);
        if other == NONE {
            return std::f64::consts::PI;
        }
        let a = self.face_normal(c / 3);
        let b = self.face_normal(other);
        let angle = a.dot(b).clamp(-1., 1.).acos();
        if a.cross(b).dot(self.edge_vector(c)) > 0. {
            -angle
        } else {
            angle
        }
    }
    pub fn average_edge_length(&self) -> f64 {
        let mut count = 0;
        let mut total = 0.;
        for c in 0..self.corner_count() {
            if self.is_boundary_corner(c) || c < self.opposite_corner(c) {
                count += 1;
                total += self.edge_vector(c).length();
            }
        }
        total / count.max(1) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ordered_edges_and_compaction() {
        let m = TriMesh {
            vertices: vec![
                Vec3::ZERO,
                Vec3::X,
                Vec3::Y,
                Vec3::Z,
                Vec3::NEG_X,
                Vec3::NEG_Y,
            ],
            triangles: vec![[2, 0, 1], [0, 3, 1], [2, 4, 5]],
        };
        assert_eq!(components(&m).unwrap(), vec![vec![0, 1], vec![2]]);
        let part = compact(&m, &[0, 1]);
        assert_eq!(part.triangles, [[0, 1, 2], [1, 3, 2]]);
        let s = Surface::new(&part);
        assert_eq!(s.opposite_corner(1), 5);
        assert_eq!(s.opposite_corner(5), 1);
        assert!(s.is_boundary_corner(0));
        assert_eq!(s.face_normal(0), Vec3::Z);
        assert_eq!(s.normal_angle(1), std::f64::consts::FRAC_PI_2);
    }
    #[test]
    fn reject_ambiguous_directed_edges() {
        let mut m = TriMesh {
            vertices: vec![Vec3::ZERO; 5],
            triangles: vec![[0, 1, 2], [0, 1, 3]],
        };
        assert!(components(&m).is_err());
        m.triangles.insert(0, [1, 0, 4]);
        assert!(components(&m).is_err());
    }
    #[test]
    fn quantization_truncates() {
        assert_eq!(
            PositionKey::new(Vec3::splat(-0.000009)),
            PositionKey::new(Vec3::ZERO)
        );
        assert_ne!(
            PositionKey::new(Vec3::splat(0.000011)),
            PositionKey::new(Vec3::ZERO)
        );
    }
}
