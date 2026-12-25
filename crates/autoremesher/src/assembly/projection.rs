//! Closest-point projection and smoothing (quadextractor.cpp, MIT notice in assembly.rs).
use super::{BTreeMap, HashSet, PolyMesh, TriMesh, Vec3, edges, order::Neighbors};
use rayon::prelude::*;

fn closest(p: Vec3, [a, b, c]: [Vec3; 3]) -> Vec3 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0. && d2 <= 0. {
        return a;
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0. && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0. && d1 >= 0. && d3 <= 0. && d1 != d3 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0. && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0. && d2 >= 0. && d6 <= 0. && d2 != d6 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0. && d4 >= d3 && d5 >= d6 {
        let denom = (d4 - d3) + (d5 - d6);
        if denom > 0. {
            return b + (c - b) * ((d4 - d3) / denom);
        }
    }
    let denom = va + vb + vc;
    if denom.abs() < 1e-20 {
        return a;
    }
    a + ab * (vb / denom) + ac * (vc / denom)
}

#[derive(Clone, Copy)]
struct Bounds {
    low: Vec3,
    high: Vec3,
}

impl Bounds {
    fn intersects(&self, other: &Self) -> bool {
        self.low.cmple(other.high).all() && self.high.cmpge(other.low).all()
    }
}

pub(crate) struct Tree {
    bounds: Bounds,
    kind: Node,
}

enum Node {
    Branch(Box<[Tree; 2]>),
    Leaf(Vec<(Bounds, usize)>),
}

impl Tree {
    pub(crate) fn visit(&self, low: Vec3, high: Vec3, callback: &mut impl FnMut(usize)) {
        let window = Bounds { low, high };
        if !self.bounds.intersects(&window) {
            return;
        }
        match &self.kind {
            Node::Branch(children) => {
                for node in children.iter() {
                    node.visit(low, high, callback);
                }
            }
            Node::Leaf(items) => {
                for (b, id) in items {
                    if b.intersects(&window) {
                        callback(*id);
                    }
                }
            }
        }
    }
    pub(crate) fn new(source: &TriMesh) -> Self {
        let items = source
            .triangles
            .iter()
            .enumerate()
            .map(|(id, t)| {
                let [a, b, c] = t.map(|v| source.vertices[v]);
                (
                    Bounds {
                        low: a.min(b).min(c),
                        high: a.max(b).max(c),
                    },
                    id,
                )
            })
            .collect();
        Self::build(items)
    }

    fn build(mut boxes: Vec<(Bounds, usize)>) -> Self {
        let mut bounds = Bounds {
            low: Vec3::INFINITY,
            high: Vec3::NEG_INFINITY,
        };
        for (b, _) in &boxes {
            bounds.low = bounds.low.min(b.low);
            bounds.high = bounds.high.max(b.high);
        }
        let kind = if boxes.len() <= 8 {
            Node::Leaf(boxes)
        } else {
            let span = bounds.high - bounds.low;
            let axis = if span.x >= span.y && span.x >= span.z {
                0
            } else if span.y >= span.z {
                1
            } else {
                2
            };
            let mid = boxes.len() / 2;
            let key = |b: Bounds| b.low[axis] + b.high[axis];
            boxes.select_nth_unstable_by(mid, |(a, i), (b, j)| {
                key(*a).total_cmp(&key(*b)).then(i.cmp(j))
            });
            let right = boxes.split_off(mid);
            Node::Branch(Box::new([Self::build(boxes), Self::build(right)]))
        };
        Self { bounds, kind }
    }

    fn query(&self, source: &TriMesh, p: Vec3, window: &Bounds, best: &mut (f64, usize, Vec3)) {
        if !self.bounds.intersects(window) {
            return;
        }
        match &self.kind {
            Node::Branch(children) => {
                for node in children.iter() {
                    node.query(source, p, window, best);
                }
            }
            Node::Leaf(items) => {
                for &(b, id) in items {
                    if !b.intersects(window) {
                        continue;
                    }
                    let candidate = closest(p, source.triangles[id].map(|v| source.vertices[v]));
                    let d = candidate.distance_squared(p);
                    if (d, id) < (best.0, best.1) {
                        *best = (d, id, candidate);
                    }
                }
            }
        }
    }

    fn project(&self, source: &TriMesh, p: Vec3, step: f64) -> Vec3 {
        // The reference stops at the first nonempty *box* query, even if
        // the closest point on its triangles lies outside the query.
        for scale in [1., 2., 4., 8.] {
            let r = Vec3::splat(step * scale);
            let mut best = (f64::INFINITY, usize::MAX, p);
            self.query(
                source,
                p,
                &Bounds {
                    low: p - r,
                    high: p + r,
                },
                &mut best,
            );
            if best.0.is_finite() {
                return best.2;
            }
        }
        p
    }
}

pub(crate) fn smooth_and_project(
    mesh: &mut PolyMesh,
    source: &TriMesh,
    iterations: usize,
    movable: Option<&HashSet<usize>>,
) {
    if iterations == 0 || mesh.faces.is_empty() || source.triangles.is_empty() {
        return;
    }
    let mut adjacent = vec![Neighbors::default(); mesh.vertices.len()];
    let mut counts = BTreeMap::new();
    for (a, b) in mesh.faces.iter().flat_map(|ring| edges(ring)) {
        adjacent[a].insert(b);
        adjacent[b].insert(a);
        *counts.entry((a.min(b), a.max(b))).or_insert(0usize) += 1;
    }
    let mut total = 0.;
    for (&(a, b), &count) in &counts {
        if count == 1 {
            adjacent[a].keys.clear();
            adjacent[b].keys.clear();
        }
        total += mesh.vertices[a].distance(mesh.vertices[b]);
    }
    if total <= 0. || !total.is_finite() {
        return;
    }
    let step = total / counts.len() as f64;
    let tree = Tree::new(source);
    let mut next = mesh.vertices.clone();
    for _ in 0..iterations {
        let update = |(i, out): (usize, &mut Vec3)| {
            let neighbors = &adjacent[i];
            if neighbors.is_empty() || movable.is_some_and(|set| !set.contains(&i)) {
                return;
            }
            let center =
                neighbors.iter().map(|&v| mesh.vertices[v]).sum::<Vec3>() / neighbors.len() as f64;
            let p = mesh.vertices[i];
            *out = tree.project(source, p + 0.5 * (center - p), step);
        };
        if next.len() >= 1024 {
            next.par_iter_mut().enumerate().for_each(update);
        } else {
            next.iter_mut().enumerate().for_each(update);
        }
        std::mem::swap(&mut next, &mut mesh.vertices);
    }
}
