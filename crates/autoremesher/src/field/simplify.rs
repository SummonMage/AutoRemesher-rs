//! Local singularity cancellation. Adapted from singularitysimplifier.cpp,
//! Copyright (c) 2026 Jeremy HU (MIT).

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};
use std::f64::consts::FRAC_PI_2;

use super::{Frame, Surface, Vec3, corners};

#[derive(Default, Debug)]
pub struct Simplification {
    pub before: usize,
    pub after: usize,
    pub cancelled: usize,
}

struct Simplifier<'a> {
    mesh: &'a Surface<'a>,
    frames: Vec<Frame>,
    angles: Vec<f64>,
    connection: Vec<f64>,
    mismatch: Vec<i32>,
    sharp: Vec<bool>,
}

// The cancellation pass projects the normalized tangent a second time.
// Keep this separate from the initial field basis for near-degenerate faces.
fn cancellation_frame(mesh: &Surface<'_>, f: usize) -> Frame {
    let unit = |v: Vec3, fallback| {
        if v.length() < 1e-12 {
            fallback
        } else {
            v / v.length()
        }
    };
    let n = unit(mesh.face_normal(f), Vec3::Z);
    let project = |v: Vec3| v - v.dot(n) * n;
    let fallback = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let tangent = unit(project(mesh.edge_vector(3 * f)), fallback);
    let u = unit(project(tangent), Vec3::X);
    Frame { u, v: n.cross(u) }
}

impl<'a> Simplifier<'a> {
    fn new(mesh: &'a Surface<'a>, field: &[Vec3], sharp_degrees: f64) -> Self {
        let frames: Vec<_> = (0..mesh.face_count())
            .map(|f| cancellation_frame(mesh, f))
            .collect();
        let angles = frames
            .iter()
            .zip(field)
            .map(|(basis, &d)| basis.angle(d))
            .collect();
        let mut connection = vec![0.; mesh.corner_count()];
        let mut sharp = vec![false; mesh.corner_count()];
        for c in 0..mesh.corner_count() {
            let other = mesh.opposite_corner(c);
            if other != usize::MAX {
                let edge = mesh.edge_vector(c);
                connection[c] = frames[other / 3].angle(edge) - frames[c / 3].angle(edge);
                // Unlike initial feature detection, cancellation uses the signed angle.
                sharp[c] = mesh.normal_angle(c) >= sharp_degrees.to_radians();
            }
        }
        let mut state = Self {
            mesh,
            frames,
            angles,
            connection,
            sharp,
            mismatch: vec![0; mesh.corner_count()],
        };
        state.update(0..mesh.face_count());
        state
    }

    fn update(&mut self, faces: impl IntoIterator<Item = usize>) {
        for f in faces {
            for c in corners(f) {
                let other = self.mesh.opposite_corner(c);
                if other != usize::MAX {
                    let angle = self.angles[other / 3] - (self.angles[f] + self.connection[c]);
                    let turns = (angle / FRAC_PI_2).round() as i32;
                    self.mismatch[c] = turns.rem_euclid(4);
                    self.mismatch[other] = (-turns).rem_euclid(4);
                }
            }
        }
    }

    /// Only closed fans contribute to the index; an open fan is a boundary.
    fn fan(&self, v: usize, mut visit: impl FnMut(usize)) -> bool {
        let incident = self.mesh.corners_around_vertex(v);
        let Some(&start) = incident.first() else {
            return false;
        };
        let mut c = start;
        for _ in incident {
            visit(c);
            let other = self.mesh.opposite_corner(c);
            if other == usize::MAX {
                break;
            }
            c = self.mesh.next_corner(other);
            if c == start {
                return true;
            }
            if self.mesh.corner_vertex(c) != v {
                break;
            }
        }
        false
    }

    fn charge(&self, v: usize) -> i32 {
        let mut sum = 0;
        if self.fan(v, |c| sum += self.mismatch[c]) {
            sum % 4
        } else {
            0
        }
    }

    fn charges(&self) -> Vec<i32> {
        (0..self.mesh.vertex_count())
            .map(|v| self.charge(v))
            .collect()
    }

    /// Grow all singular fans simultaneously. An encounter is considered only
    /// once and distance excludes the edge between the two wave fronts.
    fn candidates(&self, charges: &[i32], limit: usize) -> Vec<(usize, usize, usize)> {
        let mut owner = vec![usize::MAX; self.mesh.face_count()];
        let mut distance = vec![0; self.mesh.face_count()];
        let mut queue = VecDeque::new();
        let mut seen = HashSet::new();
        let mut pairs = vec![];
        let mut consider = |a: usize, b: usize, d: usize| {
            let key = (a.min(b), a.max(b));
            if a != b && d <= limit && (charges[a] + charges[b]) % 4 == 0 && seen.insert(key) {
                pairs.push((key.0, key.1, d));
            }
        };
        for (v, &charge) in charges.iter().enumerate() {
            if charge == 0 {
                continue;
            }
            self.fan(v, |c| {
                let f = c / 3;
                if owner[f] == usize::MAX {
                    owner[f] = v;
                    queue.push_back(f);
                } else {
                    consider(owner[f], v, 0);
                }
            });
        }
        while let Some(f) = queue.pop_front() {
            for c in corners(f) {
                let other = self.mesh.opposite_corner(c);
                if other == usize::MAX {
                    continue;
                }
                let g = other / 3;
                if owner[g] != usize::MAX {
                    consider(owner[f], owner[g], distance[f] + distance[g]);
                } else if distance[f] < limit {
                    owner[g] = owner[f];
                    distance[g] = distance[f] + 1;
                    queue.push_back(g);
                }
            }
        }
        pairs.sort_by_key(|pair| pair.2);
        pairs
    }

    fn ball(&self, v: usize, radius: usize) -> HashSet<usize> {
        let mut faces = HashSet::new();
        let mut queue = VecDeque::new();
        if !self.fan(v, |c| {
            faces.insert(c / 3);
            queue.push_back((c / 3, 0));
        }) {
            return HashSet::new();
        }
        while let Some((f, d)) = queue.pop_front() {
            if d >= radius {
                continue;
            }
            for c in corners(f) {
                let other = self.mesh.opposite_corner(c);
                if other != usize::MAX && faces.insert(other / 3) {
                    queue.push_back((other / 3, d + 1));
                }
            }
        }
        faces
    }

    fn inside(&self, v: usize, region: &BTreeSet<usize>) -> bool {
        let mut covered = true;
        self.fan(v, |c| covered &= region.contains(&(c / 3))) && covered
    }

    /// Return oriented corners along a shortest path crossing only free faces.
    fn path(
        &self,
        a: usize,
        b: usize,
        region: &BTreeSet<usize>,
        free: &BTreeSet<usize>,
    ) -> Option<Vec<usize>> {
        let mesh = self.mesh;
        let mut previous = HashMap::from([(a, usize::MAX)]);
        let mut queue = VecDeque::from([a]);
        while let Some(v) = queue.pop_front() {
            if v == b {
                let mut path = Vec::new();
                let mut at = b;
                while at != a {
                    let c = previous[&at];
                    path.push(c);
                    at = mesh.corner_vertex(c);
                }
                path.reverse();
                return Some(path);
            }
            for &c in mesh.corners_around_vertex(v) {
                let next = mesh.corner_vertex(mesh.next_corner(c));
                let other = mesh.opposite_corner(c);
                if previous.contains_key(&next)
                    || other == usize::MAX
                    || !free.contains(&(c / 3))
                    || !free.contains(&(other / 3))
                    || (next != b && !self.inside(next, region))
                {
                    continue;
                }
                previous.insert(next, c);
                queue.push_back(next);
            }
        }
        None
    }

    fn cancel(&mut self, a: usize, b: usize, hops: usize, field: &mut [Vec3]) -> bool {
        let mesh = self.mesh;
        let radius = hops + 6;
        let region: BTreeSet<_> = self
            .ball(a, radius)
            .intersection(&self.ball(b, radius))
            .copied()
            .collect();
        if !self.inside(a, &region) || !self.inside(b, &region) {
            return false;
        }
        let free: BTreeSet<_> = region
            .iter()
            .copied()
            .filter(|&f| {
                corners(f).all(|c| {
                    let other = mesh.opposite_corner(c);
                    !self.sharp[c] && other != usize::MAX && region.contains(&(other / 3))
                })
            })
            .collect();
        let Some(path) = self.path(a, b, &region, &free) else {
            return false;
        };
        let affected: HashSet<_> = region
            .iter()
            .copied()
            .flat_map(corners)
            .map(|c| mesh.corner_vertex(c))
            .collect();
        let count = |state: &Self| affected.iter().filter(|&&v| state.charge(v) != 0).count();
        let before = count(self);
        let saved: Vec<_> = free.iter().map(|&f| self.angles[f]).collect();

        // Carry the signed index along the cut, keeping opposite jumps antisymmetric.
        let mut jump = HashMap::new();
        for &f in &free {
            for c in corners(f) {
                let g = mesh.opposite_corner(c) / 3;
                let angle = self.angles[g] - self.angles[f] - self.connection[c];
                jump.insert(c, (angle / FRAC_PI_2).round() as i32);
            }
        }
        let carried = (self.charge(a) + 1) % 4 - 1;
        for c in path {
            *jump.get_mut(&c).unwrap() -= carried;
            *jump.get_mut(&mesh.opposite_corner(c)).unwrap() += carried;
        }

        // Freeze the rim and sharp edges. Keep face order for Gauss-Seidel.
        let stencils: Vec<_> = free
            .iter()
            .map(|&f| {
                let neighbors = [0, 1, 2].map(|i| {
                    let c = 3 * f + i;
                    (
                        mesh.opposite_corner(c) / 3,
                        mesh.edge_vector(c).length(),
                        self.connection[c],
                        f64::from(jump[&c]) * FRAC_PI_2,
                    )
                });
                (f, neighbors)
            })
            .collect();
        for _ in 0..256.max(40 * radius * radius) {
            let mut max_change: f64 = 0.;
            for (f, neighbors) in &stencils {
                let (mut sum, mut weight) = (0., 0.);
                for &(g, w, connection, turn) in neighbors {
                    sum += w * (self.angles[g] - connection - turn);
                    weight += w;
                }
                if weight > 0. {
                    let angle = sum / weight;
                    max_change = max_change.max((angle - self.angles[*f]).abs());
                    self.angles[*f] = angle;
                }
            }
            if max_change < 1e-10 {
                break;
            }
        }
        self.update(region.iter().copied());
        if self.charge(a) != 0 || self.charge(b) != 0 || count(self) + 2 > before {
            for (&f, angle) in free.iter().zip(saved) {
                self.angles[f] = angle;
            }
            self.update(region.iter().copied());
            return false;
        }
        for f in free {
            field[f] = self.frames[f].direction(self.angles[f]);
        }
        true
    }
}

pub fn simplify(
    mesh: &Surface<'_>,
    field: &mut [Vec3],
    sharp_degrees: f64,
    max_pair_distance: usize,
) -> Simplification {
    if field.is_empty() || field.len() != mesh.face_count() {
        return Simplification::default();
    }
    let mut state = Simplifier::new(mesh, field, sharp_degrees);
    let mut charges = state.charges();
    let count = |charges: &[i32]| charges.iter().filter(|&&x| x != 0).count();
    let before = count(&charges);
    let mut cancelled = 0;
    for _ in 0..4 {
        if count(&charges) < 2 {
            break;
        }
        let mut used = vec![false; mesh.vertex_count()];
        let initial = cancelled;
        for (a, b, hops) in state.candidates(&charges, max_pair_distance) {
            if !used[a] && !used[b] && state.cancel(a, b, hops, field) {
                used[a] = true;
                used[b] = true;
                cancelled += 1;
            }
        }
        if cancelled == initial {
            break;
        }
        charges = state.charges();
    }
    let result = Simplification {
        before,
        after: count(&charges),
        cancelled,
    };
    // Each accepted patch must remove at least the two target charges.
    debug_assert!(result.after + 2 * result.cancelled <= result.before);
    result
}
