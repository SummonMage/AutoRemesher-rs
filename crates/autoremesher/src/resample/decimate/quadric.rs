//! Position-only quadrics from meshoptimizer's simplifier.cpp.
use crate::Triangle;
use glam::Vec3;

#[derive(Clone, Copy, Default)]
pub(super) struct Quadric {
    diagonal: Vec3,
    a10: f32,
    a20: f32,
    a21: f32,
    b: Vec3,
    c: f32,
    w: f32,
}

fn normalize(v: &mut Vec3) -> f32 {
    let length = v.length();
    if length > 0.0 {
        // Divide components directly, not by multiplying by the reciprocal.
        v.x /= length;
        v.y /= length;
        v.z /= length;
    }
    length
}

impl Quadric {
    pub(super) fn add(&mut self, other: Self) {
        self.diagonal += other.diagonal;
        self.a10 += other.a10;
        self.a20 += other.a20;
        self.a21 += other.a21;
        self.b += other.b;
        self.c += other.c;
        self.w += other.w;
    }

    pub(super) fn error(&self, p: Vec3) -> f32 {
        // Preserve meshoptimizer's accumulation order; rounding affects collapse ranks.
        let cross = Vec3::new(self.a10 * p.y, self.a21 * p.z, self.a20 * p.x);
        let r = (self.b + cross) * 2.0 + self.diagonal * p;
        let value = self.c + r.x * p.x + r.y * p.y + r.z * p.z;
        let scale = if self.w == 0.0 { 0.0 } else { 1.0 / self.w };
        value.abs() * scale
    }

    fn plane(n: Vec3, origin: Vec3, w: f32) -> Self {
        let d = -n.dot(origin);
        let nw = n * w;
        let dw = d * w;
        Self {
            diagonal: n * nw,
            a10: n.x * nw.y,
            a20: n.x * nw.z,
            a21: n.y * nw.z,
            b: n * dw,
            c: d * dw,
            w,
        }
    }

    fn point(p: Vec3, w: f32) -> Self {
        Self {
            diagonal: Vec3::splat(w),
            b: -p * w,
            c: p.length_squared() * w,
            w,
            ..Self::default()
        }
    }

    fn face(a: Vec3, b: Vec3, c: Vec3, weight: f32) -> Self {
        let mut normal = (b - a).cross(c - a);
        let area = normalize(&mut normal);
        Self::plane(normal, a, area.sqrt() * weight)
    }

    fn border_edge(a: Vec3, b: Vec3, c: Vec3) -> Self {
        const WEIGHT: f32 = 10.0;
        let ab = b - a;
        let ac = c - a;
        let length_sq = ab.length_squared();
        let mut perp = ac * length_sq - ab * ac.dot(ab);
        normalize(&mut perp);
        let mut edge = Self::plane(perp, a, length_sq.sqrt() * WEIGHT);
        // Penalize motion out of the face as well, without counting its weight twice.
        let mut face = Self::face(a, b, c, WEIGHT);
        face.w = 0.0;
        edge.add(face);
        edge
    }
}

pub(super) fn make(
    p: &[Vec3],
    triangles: &[Triangle],
    priorities: &[bool],
    border: &[bool],
    next: &[usize],
    prev: &[usize],
) -> Vec<Quadric> {
    let mut quadrics = vec![Quadric::default(); p.len()];
    for &[a, b, c] in triangles {
        let face = Quadric::face(p[a], p[b], p[c], 1.0);
        quadrics[a].add(face);
        quadrics[b].add(face);
        quadrics[c].add(face);
    }

    // SimplifyRegularize uses the incident face weight before adding border penalties.
    for (i, q) in quadrics.iter_mut().enumerate() {
        let weight = q.w * if priorities[i] { 1.0 } else { 0.1 };
        q.add(Quadric::point(p[i], weight));
    }

    for &[a, b, c] in triangles {
        for [i, j, k] in [[a, b, c], [b, c, a], [c, a, b]] {
            // A locked endpoint may have several open edges; check only border endpoints.
            if (!border[i] && !border[j])
                || (border[i] && next[i] != j)
                || (border[j] && prev[j] != i)
            {
                continue;
            }
            let edge = Quadric::border_edge(p[i], p[j], p[k]);
            quadrics[i].add(edge);
            quadrics[j].add(edge);
        }
    }
    quadrics
}
