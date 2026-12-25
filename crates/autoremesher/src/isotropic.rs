//! Port of AutoRemesher's isotropic wrapper and thirdparty/isotropicremesher.
// MIT License
// Copyright (c) 2020-2021 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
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
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

use crate::{Error, Options, Progress, TriMesh, Vec3};
use std::collections::HashMap;

mod projection;
use projection::{Projection, pn_midpoint};

const NONE: usize = usize::MAX;
const EPS: f64 = f64::EPSILON;

fn zero(v: Vec3) -> bool {
    v.abs().max_element() <= EPS
}
fn unit(v: Vec3) -> Vec3 {
    let l = v.length();
    if l <= EPS { Vec3::ZERO } else { v / l }
}
fn angle(a: Vec3, b: Vec3) -> f64 {
    unit(a).dot(unit(b)).clamp(-1., 1.).acos()
}
fn normal([a, b, c]: [Vec3; 3]) -> Vec3 {
    unit((b - a).cross(c - a))
}
fn degenerate([a, b, c]: [Vec3; 3]) -> bool {
    let longest = a
        .distance_squared(b)
        .max(b.distance_squared(c))
        .max(c.distance_squared(a));
    (b - a).cross(c - a).length() * 0.5 <= 1e-6 * longest
}

#[derive(Clone, Copy)]
struct Vertex {
    p: Vec3,
    smooth: Vec3,
    normal: Vec3,
    target: f64,
    first: usize,
    featured: bool,
    removed: bool,
}
impl Vertex {
    fn new(p: Vec3) -> Self {
        Self {
            p,
            smooth: Vec3::ZERO,
            normal: Vec3::ZERO,
            target: 0.,
            first: NONE,
            featured: false,
            removed: false,
        }
    }
}
#[derive(Clone, Copy)]
struct Edge {
    start: usize,
    face: usize,
    next: usize,
    prev: usize,
    opposite: usize,
}

// Stable indices replace the allocation lists. A face stores its reference
// halfedge, or NONE after removal. New faces are visited in append order.
#[derive(Default)]
struct Mesh {
    vertices: Vec<Vertex>,
    edges: Vec<Edge>,
    faces: Vec<usize>,
}
impl Mesh {
    fn new(input: &TriMesh) -> Self {
        let mut m = Self::default();
        let mut directed = HashMap::new();
        for &p in &input.vertices {
            m.vertices.push(Vertex::new(p));
        }
        for &tri in &input.triangles {
            let f = m.faces.len();
            let es = tri.map(|v| m.edge(v));
            m.faces.push(es[0]);
            m.link(f, es);
            for e in es {
                let i = m.edges[e].start;
                let j = m.end(e);
                if m.vertices[i].first == NONE {
                    m.vertices[i].first = e;
                }
                directed.entry((i, j)).or_insert(e);
            }
        }
        for (&(i, j), &e) in &directed {
            if let Some(&o) = directed.get(&(j, i)) {
                m.edges[e].opposite = o;
            }
        }
        m
    }
    fn output(&self) -> TriMesh {
        let mut out = TriMesh::default();
        let mut index = vec![NONE; self.vertices.len()];
        for (i, v) in self.vertices.iter().enumerate() {
            if !v.removed {
                index[i] = out.vertices.len();
                out.vertices.push(v.p);
            }
        }
        for &e in &self.faces {
            if e != NONE {
                out.triangles.push(self.corners(e).map(|v| index[v]));
            }
        }
        out
    }
    fn edge(&mut self, start: usize) -> usize {
        let e = self.edges.len();
        self.edges.push(Edge {
            start,
            face: NONE,
            next: NONE,
            prev: NONE,
            opposite: NONE,
        });
        e
    }
    fn link(&mut self, f: usize, es: [usize; 3]) {
        for (i, &e) in es.iter().enumerate() {
            let h = &mut self.edges[e];
            h.face = f;
            h.next = es[(i + 1) % 3];
            h.prev = es[(i + 2) % 3];
        }
    }
    fn pair(&mut self, e: usize, o: usize) {
        if e != NONE {
            self.edges[e].opposite = o;
        }
        if o != NONE {
            self.edges[o].opposite = e;
        }
    }
    fn end(&self, e: usize) -> usize {
        self.edges[self.edges[e].next].start
    }
    fn corners(&self, e: usize) -> [usize; 3] {
        let h = self.edges[e];
        [self.edges[h.prev].start, h.start, self.end(e)]
    }
    fn positions(&self, e: usize) -> [Vec3; 3] {
        self.corners(e).map(|i| self.vertices[i].p)
    }
    fn average_length(&self) -> f64 {
        if self.edges.is_empty() {
            return 0.;
        }
        let mut sum = 0.;
        for &e in &self.faces {
            let [a, b, c] = self.positions(e);
            sum += a.distance(b);
            sum += b.distance(c);
            sum += c.distance(a);
        }
        sum / self.edges.len() as f64
    }
    // Walk outgoing halfedges in both directions when the fan is open.
    fn fan(&self, v: usize, mut visit: impl FnMut(usize) -> bool) {
        let first = self.vertices[v].first;
        if first == NONE {
            return;
        }
        let mut e = first;
        for _ in 0..self.edges.len() {
            if !visit(e) {
                return;
            }
            let o = self.edges[e].opposite;
            if o == NONE {
                break;
            }
            e = self.edges[o].next;
            if e == first {
                return;
            }
        }
        e = first;
        for _ in 0..self.edges.len() {
            e = self.edges[self.edges[e].prev].opposite;
            if e == NONE || e == first || !visit(e) {
                return;
            }
        }
    }
    fn valence(&self, v: usize) -> (i32, bool) {
        let mut count = 0;
        let mut boundary = false;
        self.fan(v, |e| {
            count += 1;
            if self.edges[e].opposite == NONE {
                boundary = true;
                count += 1;
            }
            true
        });
        (count, boundary)
    }
    fn normals(&self) -> Vec<Vec3> {
        self.faces
            .iter()
            .map(|&e| {
                if e == NONE {
                    Vec3::ZERO
                } else {
                    normal(self.positions(e))
                }
            })
            .collect()
    }
    fn features(&mut self, threshold: f64) {
        let normals = self.normals();
        for h in &self.edges {
            if h.opposite == NONE
                || (threshold > 0.
                    && angle(normals[h.face], normals[self.edges[h.opposite].face]) >= threshold)
            {
                self.vertices[h.start].featured = true;
            }
        }
    }
    fn split_face(&mut self, e: usize, v: usize) -> usize {
        let h = self.edges[e];
        let a = self.edge(self.edges[h.prev].start);
        let b = self.edge(v);
        let c = self.edge(v);
        let f = self.faces.len();
        self.faces.push(h.next);
        self.link(f, [a, b, h.next]);
        self.link(h.face, [h.prev, e, c]);
        self.faces[h.face] = h.prev;
        self.vertices[v].first = b;
        self.pair(a, c);
        b
    }
    fn split(&mut self, e: usize) {
        let h = self.edges[e];
        let (a, b) = (self.vertices[h.start], self.vertices[self.end(e)]);
        let mut v = Vertex::new((a.p + b.p) * 0.5);
        if !zero(a.smooth) && !zero(b.smooth) {
            v.p = pn_midpoint(a.p, b.p, a.smooth, b.smooth);
            v.smooth = unit(a.smooth + b.smooth);
        }
        v.featured = a.featured && b.featured;
        v.target = a.target + b.target;
        if a.target > 0. && b.target > 0. {
            v.target *= 0.5;
        }
        let i = self.vertices.len();
        self.vertices.push(v);
        let l = self.split_face(e, i);
        if h.opposite != NONE {
            let r = self.split_face(h.opposite, i);
            self.pair(e, r);
            self.pair(l, h.opposite);
        }
    }
    fn measure(&self, e: usize, global: f64) -> (f64, f64) {
        let a = &self.vertices[self.edges[e].start];
        let b = &self.vertices[self.end(e)];
        let t = if a.target > 0. && b.target > 0. {
            (a.target + b.target) * 0.5
        } else {
            global
        };
        (a.p.distance_squared(b.p), t)
    }
    fn split_long(&mut self, global: f64) {
        let mut f = 0;
        while f < self.faces.len() {
            let e = self.faces[f];
            if e != NONE {
                // Upstream advances the linked-list cursor before splitting.
                let last = f + 1 == self.faces.len();
                for h in [e, self.edges[e].next, self.edges[e].prev] {
                    let (d, t) = self.measure(h, global);
                    if d > (4. / 3. * t).powi(2) {
                        self.split(h);
                        break;
                    }
                }
                if last {
                    break;
                }
            }
            f += 1;
        }
    }
    fn can_move(&self, v: usize, p: Vec3) -> bool {
        let mut ok = true;
        self.fan(v, |e| {
            let [a, _, b] = self.positions(e);
            ok = !degenerate([a, p, b]);
            ok
        });
        ok
    }
    fn collapse(&mut self, e: usize, max_sq: f64) -> bool {
        let h = self.edges[e];
        if h.opposite == NONE {
            return false;
        }
        let o = self.edges[h.opposite];
        let (a, b) = (h.start, o.start);
        if self.vertices[a].featured || self.vertices[b].featured || a == b {
            return false;
        }
        let (top, bottom) = (self.edges[h.prev].start, self.edges[o.prev].start);
        if top == bottom || self.vertices[top].featured || self.vertices[bottom].featured {
            return false;
        }
        let (u, v) = (self.vertices[a], self.vertices[b]);
        let p = if !zero(u.smooth) && !zero(v.smooth) {
            pn_midpoint(u.p, v.p, u.smooth, v.smooth)
        } else {
            (u.p + v.p) * 0.5
        };
        let mut fans = [vec![], vec![]];
        for (i, v) in [a, b].into_iter().enumerate() {
            let mut ok = true;
            self.fan(v, |id| {
                let edge = self.edges[id];
                if edge.face != h.face && edge.face != o.face {
                    let old = self.positions(id);
                    let new = [old[0], p, old[2]];
                    let n = normal(old);
                    if degenerate(new) || (!zero(n) && n.dot(normal(new)) <= 0.) {
                        ok = false;
                        return false;
                    }
                }
                if edge.opposite == NONE
                    || self.vertices[self.end(id)].p.distance_squared(p) > max_sq
                {
                    ok = false;
                    return false;
                }
                if edge.face != h.face && edge.face != o.face {
                    let before = normal(self.positions(id));
                    let after = self.corners(id).map(|v| {
                        if v == a || v == b {
                            p
                        } else {
                            self.vertices[v].p
                        }
                    });
                    if degenerate(after) || (!zero(before) && before.dot(normal(after)) <= 0.) {
                        ok = false;
                        return false;
                    }
                }
                fans[i].push(id);
                true
            });
            if !ok {
                return false;
            }
        }
        // The link of the edge may contain only its two opposite corners.
        let common = fans[0]
            .iter()
            .filter(|&&x| fans[1].iter().any(|&y| self.end(x) == self.end(y)))
            .count();
        if common != 2 {
            return false;
        }
        for id in fans[0].iter().copied() {
            self.edges[id].start = b;
        }
        self.vertices[a].removed = true;
        self.vertices[b].p = p;
        let replace_first = |mesh: &mut Self, v: usize, replacement: usize| {
            let face = mesh.edges[mesh.vertices[v].first].face;
            if face == h.face || face == o.face {
                mesh.vertices[v].first = replacement;
            }
        };
        replace_first(self, b, self.edges[o.prev].opposite);
        for side in [h, o] {
            let next = self.edges[side.next].opposite;
            let prev = self.edges[side.prev];
            replace_first(self, prev.start, next);
            self.pair(prev.opposite, next);
            self.faces[side.face] = NONE;
        }
        true
    }
    fn collapse_short(&mut self, global: f64) {
        for f in 0..self.faces.len() {
            let e = self.faces[f];
            if e == NONE {
                continue;
            }
            for h in [e, self.edges[e].next, self.edges[e].prev] {
                let (d, t) = self.measure(h, global);
                if d < (4. / 5. * t).powi(2) && self.collapse(h, (4. / 3. * t).powi(2)) {
                    break;
                }
            }
        }
    }
    fn flip(&mut self, e: usize) -> bool {
        let h = self.edges[e];
        if h.opposite == NONE {
            return false;
        }
        let o = self.edges[h.opposite];
        let [t, l, r] = self.corners(e);
        let b = self.edges[o.prev].start;
        let mut gain = 0;
        for (v, change) in [(l, -1), (r, -1), (t, 1), (b, 1)] {
            let (n, boundary) = self.valence(v);
            if change < 0 && n <= 3 {
                return false;
            }
            let dev = n - if boundary { 4 } else { 6 };
            gain += dev.pow(2) - (dev + change).pow(2);
        }
        if gain <= 0 {
            return false;
        }
        let mut connected = false;
        self.fan(t, |x| {
            connected = self.end(x) == b || self.edges[self.edges[x].prev].start == b;
            !connected
        });
        if connected {
            return false;
        }
        let left = [t, l, b].map(|v| self.vertices[v].p);
        let right = [b, r, t].map(|v| self.vertices[v].p);
        if degenerate(left) || degenerate(right) {
            return false;
        }
        for old in [
            normal(self.positions(e)),
            normal(self.positions(h.opposite)),
        ] {
            if normal(left).dot(old) <= 0. || normal(right).dot(old) <= 0. {
                return false;
            }
        }
        self.edges[e].start = b;
        self.edges[h.opposite].start = t;
        if self.vertices[l].first == e {
            self.vertices[l].first = o.next;
        }
        if self.vertices[r].first == h.opposite {
            self.vertices[r].first = h.next;
        }
        self.link(h.face, [e, h.prev, o.next]);
        self.link(o.face, [h.opposite, o.prev, h.next]);
        self.faces[h.face] = e;
        self.faces[o.face] = h.opposite;
        true
    }
    fn flip_edges(&mut self) {
        for f in 0..self.faces.len() {
            let e = self.faces[f];
            if e == NONE {
                continue;
            }
            for h in [e, self.edges[e].next, self.edges[e].prev] {
                if self.flip(h) {
                    break;
                }
            }
        }
    }
    fn shift(&mut self) {
        let normals = self.normals();
        for v in &mut self.vertices {
            v.normal = Vec3::ZERO;
        }
        for (&e, n) in self.faces.iter().zip(normals) {
            if e == NONE {
                continue;
            }
            let [a, b, c] = self.positions(e);
            let weighted = n * ((b - a).cross(c - a).length() * 0.5);
            for v in self.corners(e) {
                self.vertices[v].normal += weighted;
            }
        }
        for v in &mut self.vertices {
            v.normal = unit(v.normal);
        }
        // Positions are updated in-place; normals remain fixed for this pass.
        for i in 0..self.vertices.len() {
            let v = self.vertices[i];
            if v.removed || v.first == NONE || self.valence(i).1 {
                continue;
            }
            let mut sum = Vec3::ZERO;
            let mut count = 0;
            self.fan(i, |e| {
                sum += self.vertices[self.end(e)].p;
                count += 1;
                true
            });
            let q = sum / count as f64;
            let d = (q + v.normal) - q;
            let p = q + d * ((v.p - q).dot(d) / d.dot(d));
            let p = if p.is_finite() { p } else { q };
            if self.can_move(i, p) {
                self.vertices[i].p = p;
            }
        }
    }
}

pub(crate) fn remesh(
    mesh: &mut TriMesh,
    options: &Options,
    global_length: f64,
    vertex_lengths: &[f64],
    progress: &mut Progress<'_>,
) -> Result<(), Error> {
    progress(0., "Preparing remeshing");
    let mut m = Mesh::new(mesh);
    let target = if global_length > 0. {
        global_length
    } else {
        m.average_length()
    };
    if target <= 0. || !target.is_finite() {
        return Err(Error::Mesh("Invalid remeshing edge length".into()));
    }
    let projection = Projection::new(mesh, &mut m, options.smooth_normal);
    if vertex_lengths.len() == m.vertices.len() {
        for (v, &t) in m.vertices.iter_mut().zip(vertex_lengths) {
            v.target = t;
        }
    }
    progress(0.15, "Splitting long edges");
    m.split_long(target);
    m.features(options.sharp_edge.to_radians());
    let mut pass = 0;
    let mut report = |name: &str| {
        progress(0.25 + 0.75 * pass as f64 / 15., name);
        pass += 1;
    };
    for i in 0..3 {
        report("Splitting long edges");
        if i != 0 {
            m.split_long(target);
        }
        report("Collapsing short edges");
        m.collapse_short(target);
        report("Flipping edges");
        m.flip_edges();
        report("Shifting vertices");
        m.shift();
        report("Projecting vertices");
        projection.project(&mut m);
    }
    progress(1., "");
    *mesh = m.output();
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relaxation_preserves_open_boundary() {
        let input = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
            triangles: vec![[0, 1, 2]],
        };
        let mut mesh = Mesh::new(&input);
        mesh.shift();
        assert_eq!(mesh.output().vertices, input.vertices);
    }
}
