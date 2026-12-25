//! PN edge interpolation and normal-segment projection onto the input surface.
use super::*;
use crate::assembly::projection::Tree;

pub(super) fn pn_midpoint(a: Vec3, b: Vec3, n: Vec3, m: Vec3) -> Vec3 {
    let u = (2. * a + b - (b - a).dot(n) * n) / 3.;
    let v = (2. * b + a - (a - b).dot(m) * m) / 3.;
    (a + b + 3. * (u + v)) / 8.
}

fn subdivide(source: &TriMesh, m: &mut Mesh, degrees: f64) -> TriMesh {
    let mut incident = vec![vec![]; source.vertices.len()];
    for face in &source.triangles {
        let [a, b, c] = face.map(|v| source.vertices[v]);
        let cross = (b - a).cross(c - a);
        for k in 0..3 {
            let [i, j, l] = std::array::from_fn(|t| face[(k + t) % 3]);
            let p = source.vertices[i];
            incident[i].push((
                unit(cross),
                cross.length() * 0.5 * angle(source.vertices[j] - p, source.vertices[l] - p),
            ));
        }
    }
    for (v, fan) in m.vertices.iter_mut().zip(incident) {
        let n = unit(fan.iter().map(|&(a, w)| a * w).sum());
        let refined: Vec3 = fan
            .iter()
            .filter(|(a, _)| angle(*a, n) <= degrees.to_radians())
            .map(|&(a, w)| a * w)
            .sum();
        // If no face passed the threshold, leave the normal zero so
        // subsequent edge splits use straight midpoints at sharp corners.
        v.smooth = unit(refined);
    }
    let mut out = TriMesh {
        vertices: source.vertices.clone(),
        triangles: Vec::with_capacity(source.triangles.len() * 4),
    };
    for &[a, b, c] in &source.triangles {
        let [x, y, z] = [(a, b), (b, c), (c, a)].map(|(i, j)| {
            out.vertices.push(pn_midpoint(
                source.vertices[i],
                source.vertices[j],
                m.vertices[i].smooth,
                m.vertices[j].smooth,
            ));
            out.vertices.len() - 1
        });
        out.triangles
            .extend([[a, x, z], [b, y, x], [c, z, y], [x, y, z]]);
    }
    out
}

pub(super) struct Projection {
    source: TriMesh,
    tree: Tree,
    normals: Vec<Vec3>,
}
impl Projection {
    pub(super) fn new(input: &TriMesh, m: &mut Mesh, smooth: f64) -> Self {
        let source = if smooth > 0. {
            subdivide(input, m, smooth)
        } else {
            input.clone()
        };
        let tree = Tree::new(&source);
        let normals = source
            .triangles
            .iter()
            .map(|tri| normal(tri.map(|v| source.vertices[v])))
            .collect();
        Self {
            source,
            tree,
            normals,
        }
    }
    pub(super) fn project(&self, m: &mut Mesh) {
        for i in 0..m.vertices.len() {
            let v = &m.vertices[i];
            if v.removed || v.featured || v.first == NONE {
                continue;
            }
            let (p, n) = (v.p, v.normal);
            let (mut low, mut high) = (p, p);
            m.fan(i, |e| {
                for j in [m.edges[e].next, m.edges[e].prev] {
                    let q = m.vertices[m.edges[j].start].p;
                    low = low.min(q);
                    high = high.max(q);
                }
                true
            });
            let length = (high - low).element_sum();
            let start = p - n * length;
            let segment = (p + n * length) - start;
            let mut nearest = f64::INFINITY;
            let mut hit = p;
            self.tree.visit(low, high, &mut |id| {
                let plane = self.normals[id];
                let dot = plane.dot(n);
                if dot <= 0. {
                    return;
                }
                let [a, b, c] = self.source.triangles[id].map(|j| self.source.vertices[j]);
                let d = plane.dot(segment);
                if d.abs() <= f64::EPSILON {
                    return;
                }
                let t = (-plane).dot(start - a) / d;
                if !(0.0..=1.0).contains(&t) {
                    return;
                }
                let q = start + t * segment;
                let distance = p.distance_squared(q);
                if distance >= nearest {
                    return;
                }
                let h = normal([q, a, b]);
                if h.dot(normal([q, b, c])) > 0. && h.dot(normal([q, c, a])) > 0. {
                    nearest = distance;
                    hit = q;
                }
            });
            m.vertices[i].p = hit;
        }
    }
}
