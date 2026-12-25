//! One welded, position-only pass of meshoptimizer's edge simplifier.
use super::{Kind, State};

struct Collapse {
    from: usize,
    to: usize,
    error: f32,
}

fn pick_and_rank(mesh: &State) -> Vec<Collapse> {
    use Kind::{Border, Locked, Manifold};

    let mut candidates = Vec::with_capacity(mesh.triangles.len() * 3 / 2);
    for &[a, b, c] in &mesh.triangles {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            let (ki, kj) = (mesh.kind[i], mesh.kind[j]);
            // Only manifold endpoints guarantee a reverse half-edge.
            if i == j || ((ki == Manifold || kj == Manifold) && j > i) {
                continue;
            }
            // Border vertices may only move along their own directed loop.
            if (ki == Border && kj != Manifold && mesh.next[i] != j)
                || (kj == Border && ki != Manifold && mesh.prev[j] != i)
            {
                continue;
            }

            let (mut from, mut to) = match (ki, kj) {
                (Locked, Locked) => continue,
                (Locked, _) | (Border, Manifold) => (j, i),
                _ => (i, j),
            };
            let mut error = mesh.q[from].error(mesh.p[to]);
            if ki == kj {
                let reverse = mesh.q[to].error(mesh.p[from]);
                if reverse < error {
                    (from, to) = (to, from);
                    error = reverse;
                }
            } else if error > f32::MAX {
                error = f32::MAX;
            }
            candidates.push(Collapse { from, to, error });
        }
    }
    candidates
}

// Stable counting sort on the exponent and top four mantissa bits. Within a
// bucket, triangle traversal order matters more than the remaining error bits.
fn sort_order(candidates: &[Collapse]) -> Vec<usize> {
    const BINS: usize = 2048 + 512;
    let key = |c: &Collapse| (((c.error.to_bits() << 1) >> 20) as usize).min(BINS - 1);
    let mut offsets = [0usize; BINS];
    for c in candidates {
        offsets[key(c)] += 1;
    }
    let mut sum = 0;
    for count in &mut offsets {
        let start = sum;
        sum += *count;
        *count = start;
    }
    let mut order = vec![0; candidates.len()];
    for (i, c) in candidates.iter().enumerate() {
        let offset = &mut offsets[key(c)];
        order[*offset] = i;
        *offset += 1;
    }
    order
}

// Store the opposite directed edge of each incident triangle at each vertex.
fn adjacency(mesh: &State) -> (Vec<usize>, Vec<[usize; 2]>) {
    let mut offsets = vec![0; mesh.p.len() + 1];
    for &v in mesh.triangles.iter().flatten() {
        offsets[v] += 1;
    }
    for i in 1..offsets.len() {
        offsets[i] += offsets[i - 1];
    }
    // Fill backwards so the end offsets become start offsets.
    let mut edges = vec![[0; 2]; mesh.triangles.len() * 3];
    for &[a, b, c] in mesh.triangles.iter().rev() {
        for (v, edge) in [(a, [b, c]), (b, [c, a]), (c, [a, b])] {
            offsets[v] -= 1;
            edges[offsets[v]] = edge;
        }
    }
    (offsets, edges)
}

fn flips(mesh: &State, edges: &[[usize; 2]], remap: &[usize], from: usize, to: usize) -> bool {
    let p = &mesh.p;
    for &[a, b] in edges {
        let (a, b) = (remap[a], remap[b]);
        if a == to || b == to || a == b {
            continue;
        }
        let edge = p[b] - p[a];
        let old = edge.cross(p[from] - p[a]);
        let new = edge.cross(p[to] - p[a]);
        // Reject normal rotations of roughly 75 degrees or more.
        if old.dot(new) <= 0.25 * (old.dot(old) * new.dot(new)).sqrt() {
            return true;
        }
        // Normalization to f32 can make a collinear triple look non-degenerate.
        // Test the orientation in the coordinates actually returned as well.
        let src = &mesh.original;
        let exact = src[b] - src[a];
        if exact
            .cross(src[from] - src[a])
            .dot(exact.cross(src[to] - src[a]))
            <= 0.
        {
            return true;
        }
    }
    false
}

pub(super) fn step(mesh: &mut State, goal: usize) -> Option<Vec<usize>> {
    let candidates = pick_and_rank(mesh);
    if candidates.is_empty() || goal == 0 {
        return None;
    }
    let order = sort_order(&candidates);
    let (offsets, edges) = adjacency(mesh);
    let mut remap: Vec<_> = (0..mesh.p.len()).collect();
    let mut locked = vec![false; mesh.p.len()];
    let mut removed = 0;
    let mut edge_goal = goal / 2;

    for &index in &order {
        if removed >= goal {
            break;
        }
        let Collapse { from, to, error } = candidates[index];
        // Estimate a pass error ceiling, but allow progress on meshes where
        // many of the cheapest collapses conflict or would flip triangles.
        let ceiling = order
            .get(edge_goal)
            .map_or(f32::MAX, |&i| 1.5 * candidates[i].error);
        if error > ceiling && error > mesh.result_error && removed > goal / 6 {
            break;
        }
        if locked[from] || locked[to] {
            continue;
        }
        let ring = &edges[offsets[from]..offsets[from + 1]];
        if flips(mesh, ring, &remap, from, to) {
            edge_goal += 1;
            continue;
        }
        remap[from] = to;
        locked[from] = true;
        locked[to] = true;
        removed += if mesh.kind[from] == Kind::Border {
            1
        } else {
            2
        };
        if mesh.result_error < error {
            mesh.result_error = error;
        }
    }
    (removed != 0).then_some(remap)
}
