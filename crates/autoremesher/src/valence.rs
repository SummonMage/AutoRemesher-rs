//! Local valence corrections in the quad extractor.
use crate::{PolyMesh, TriMesh, Vec3, cleanup::smooth_around_vertices};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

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

// Compare cyclic order in both windings, not just the set of corners.
fn canonical(face: &[usize]) -> Vec<usize> {
    let mut best = face.to_vec();
    for start in 0..face.len() {
        let mut candidate = face.to_vec();
        candidate.rotate_left(start);
        best = best.min(candidate.clone());
        candidate.reverse();
        best = best.min(candidate);
    }
    best
}

// The proposed vertex has the next free index until the entire edit is accepted.
fn normal(vertices: &[Vec3], face: &[usize], proposed: Vec3) -> Vec3 {
    let position = |i: usize| {
        if i == vertices.len() {
            proposed
        } else {
            vertices[i]
        }
    };
    let origin = position(face[0]);
    face[1..].windows(2).fold(Vec3::ZERO, |sum, pair| {
        sum + (position(pair[0]) - origin).cross(position(pair[1]) - origin)
    })
}

struct Topology {
    // Lexicographic edge order decides which overlapping edits go first.
    incident: BTreeMap<Edge, Vec<usize>>,
    neighbors: Vec<Vec<usize>>,
    faces: Vec<Vec<usize>>,
    border: Vec<bool>,
}

impl Topology {
    fn new(mesh: &PolyMesh) -> Self {
        let n = mesh.vertices.len();
        let mut incident = BTreeMap::<Edge, Vec<usize>>::new();
        let mut faces = vec![Vec::new(); n];
        for (index, face) in mesh.faces.iter().enumerate() {
            for (a, b) in edges(face) {
                incident.entry(edge(a, b)).or_default().push(index);
                faces[a].push(index);
            }
        }
        let mut neighbors = vec![Vec::new(); n];
        let mut border = vec![false; n];
        for (&(a, b), adjacent) in &incident {
            neighbors[a].push(b);
            if a != b {
                neighbors[b].push(a);
            }
            if adjacent.len() != 2 {
                border[a] = true;
                border[b] = true;
            }
        }
        Self {
            incident,
            neighbors,
            faces,
            border,
        }
    }

    // Walk across each outgoing half-edge. The entire star must be a single
    // closed fan containing exactly one triangle and otherwise only quads.
    fn fan<const N: usize>(&self, mesh: &PolyMesh, v: usize) -> Option<[usize; N]> {
        if self.faces[v].len() != N || self.border[v] {
            return None;
        }
        let start = self.faces[v][0];
        let mut current = start;
        let mut triangles = 0;
        let mut fan = [0; N];
        for (i, slot) in fan.iter_mut().enumerate() {
            if i != 0 && current == start {
                return None;
            }
            *slot = current;
            let face = &mesh.faces[current];
            if repeated(face) || !matches!(face.len(), 3 | 4) {
                return None;
            }
            triangles += usize::from(face.len() == 3);
            let at = face.iter().position(|&x| x == v)?;
            let adjacent = &self.incident[&edge(v, face[(at + 1) % face.len()])];
            current = if adjacent[0] == current {
                adjacent[1]
            } else {
                adjacent[0]
            };
        }
        (current == start && triangles == 1).then_some(fan)
    }
}

#[derive(Default)]
struct Round {
    touched: HashSet<usize>,
    replaced: HashMap<usize, Vec<usize>>,
    removed: HashSet<usize>,
    seeds: HashSet<usize>,
}

fn rewrite(mesh: &mut PolyMesh, source: &TriMesh, pass: fn(&mut PolyMesh, &Topology) -> Round) {
    if mesh.vertices.is_empty() || mesh.faces.is_empty() {
        return;
    }
    let mut seeds = HashSet::new();
    loop {
        let topology = Topology::new(mesh);
        let round = pass(mesh, &topology);
        if round.removed.is_empty() {
            break;
        }
        seeds.extend(round.seeds);
        for (index, face) in round.replaced {
            mesh.faces[index] = face;
        }
        let mut index = 0;
        mesh.faces.retain(|_| {
            let keep = !round.removed.contains(&index);
            index += 1;
            keep
        });
    }
    if seeds.is_empty() {
        return;
    }
    // Compact once, in face traversal order. Later rounds may have removed
    // some earlier smoothing seeds.
    let mut compact = Vec::new();
    let mut old_to_new = vec![None; mesh.vertices.len()];
    for vertex in mesh.faces.iter_mut().flatten() {
        *vertex = *old_to_new[*vertex].get_or_insert_with(|| {
            compact.push(mesh.vertices[*vertex]);
            compact.len() - 1
        });
    }
    mesh.vertices = compact;
    let seeds = seeds.into_iter().filter_map(|v| old_to_new[v]).collect();
    smooth_around_vertices(mesh, &seeds, 5, source);
}

struct Merge {
    score: usize,
    run: [usize; 5],
    octagon: [usize; 8],
    position: Vec3,
    quads: [Vec<usize>; 4],
}

fn merge_candidate(
    mesh: &PolyMesh,
    topology: &Topology,
    round: &Round,
    three: usize,
    five: usize,
    run: [usize; 5],
) -> Option<Merge> {
    let directed: BTreeSet<_> = run.iter().flat_map(|&f| edges(&mesh.faces[f])).collect();
    let mut next = HashMap::new();
    let mut buried = HashMap::<usize, usize>::new();
    let mut count = 0;
    for &(a, b) in &directed {
        if directed.contains(&(b, a)) {
            if a < b {
                if ![a, b].contains(&three) && ![a, b].contains(&five) {
                    return None;
                }
                *buried.entry(a).or_default() += 1;
                *buried.entry(b).or_default() += 1;
                count += 1;
            }
        } else if next.insert(a, b).is_some() {
            return None;
        }
    }
    if next.len() != 8 || count != 5 || buried.get(&three) != Some(&3) {
        return None;
    }
    let mut octagon = [0; 8];
    let mut walk = five;
    for slot in &mut octagon {
        if round.touched.contains(&walk) {
            return None;
        }
        *slot = walk;
        walk = next.remove(&walk)?;
    }
    if walk != five || round.touched.contains(&three) {
        return None;
    }
    // Only alternating corners receive a spoke to the new regular center.
    let mut old_score = topology.neighbors[three].len().abs_diff(4);
    let mut score = 0;
    for (i, &v) in octagon.iter().enumerate() {
        let degree = topology.neighbors[v].len();
        let new = degree - buried.get(&v).copied().unwrap_or(0) + usize::from(i % 2 == 0);
        if new < 3 {
            return None;
        }
        score += new.abs_diff(4);
        old_score += degree.abs_diff(4);
    }
    if score > old_score {
        return None;
    }
    let position = octagon
        .iter()
        .step_by(2)
        .map(|&v| mesh.vertices[v])
        .sum::<Vec3>()
        / 4.;
    let quads = std::array::from_fn(|i| {
        let j = i * 2;
        vec![
            octagon[j],
            octagon[j + 1],
            octagon[(j + 2) % 8],
            mesh.vertices.len(),
        ]
    });
    let old = run
        .iter()
        .map(|&f| normal(&mesh.vertices, &mesh.faces[f], position))
        .sum::<Vec3>();
    // Every quad includes a fresh vertex, so no old face can be its duplicate.
    if quads
        .iter()
        .any(|q| old.dot(normal(&mesh.vertices, q, position)) <= 0.)
    {
        return None;
    }
    Some(Merge {
        score,
        run,
        octagon,
        position,
        quads,
    })
}

fn merge_round(mesh: &mut PolyMesh, topology: &Topology) -> Round {
    let mut round = Round::default();
    for (&(a, b), shared) in &topology.incident {
        if shared.len() != 2 {
            continue;
        }
        let (three, five) = match (topology.neighbors[a].len(), topology.neighbors[b].len()) {
            (3, 5) => (a, b),
            (5, 3) => (b, a),
            _ => continue,
        };
        let Some([x, y, z]) = topology.fan(mesh, three) else {
            continue;
        };
        let Some(fan) = topology.fan::<5>(mesh, five) else {
            continue;
        };
        let Some(at) =
            (0..5).find(|&i| shared.contains(&fan[i]) && shared.contains(&fan[(i + 1) % 5]))
        else {
            continue;
        };
        let triangle = fan[(at + 3) % 5];
        if mesh.faces[triangle].len() != 3 {
            continue;
        }
        let best = [2, 4]
            .into_iter()
            .filter_map(|offset| {
                let middle = fan[(at + offset) % 5];
                merge_candidate(
                    mesh,
                    topology,
                    &round,
                    three,
                    five,
                    [x, y, z, middle, triangle],
                )
            })
            .min_by_key(|candidate| candidate.score);
        let Some(best) = best else { continue };
        round.seeds.insert(mesh.vertices.len());
        mesh.vertices.push(best.position);
        round.replaced.extend(best.run.into_iter().zip(best.quads));
        round.removed.insert(triangle);
        round.touched.extend(best.octagon);
        round.touched.insert(three);
        round.seeds.extend(best.octagon);
    }
    round
}

pub(crate) fn merge_three_and_five_valence_triangles(mesh: &mut PolyMesh, source: &TriMesh) {
    rewrite(mesh, source, merge_round);
}

fn collapse_candidates(
    mesh: &PolyMesh,
    affected: &[usize],
    removed: usize,
    diagonal: [usize; 2],
    position: Vec3,
) -> Option<Vec<(usize, Vec<usize>)>> {
    let mut unique = HashSet::new();
    let mut incidence = HashMap::<Edge, usize>::new();
    let mut rewritten = Vec::new();
    let added = mesh.vertices.len();
    for &index in affected {
        if index == removed {
            continue;
        }
        let face = &mesh.faces[index];
        let candidate: Vec<_> = face
            .iter()
            .map(|&v| if diagonal.contains(&v) { added } else { v })
            .collect();
        // Adjacent duplicates would shrink the face; reject those too.
        if repeated(&candidate)
            || normal(&mesh.vertices, face, position).dot(normal(
                &mesh.vertices,
                &candidate,
                position,
            )) <= 0.
            || !unique.insert(canonical(&candidate))
        {
            return None;
        }
        for (a, b) in edges(&candidate) {
            if a == added || b == added {
                let count = incidence.entry(edge(a, b)).or_default();
                *count += 1;
                if *count > 2 {
                    return None;
                }
            }
        }
        rewritten.push((index, candidate));
    }
    Some(rewritten)
}

fn collapse_round(mesh: &mut PolyMesh, topology: &Topology) -> Round {
    let mut round = Round::default();
    let neighbors = &topology.neighbors;
    for (index, quad) in mesh.faces.iter().enumerate() {
        if quad.len() != 4 || repeated(quad) || quad.iter().any(|&v| topology.border[v]) {
            continue;
        }
        for i in 0..4 {
            let corner = quad[i];
            let left = quad[(i + 1) % 4];
            let opposite = quad[(i + 2) % 4];
            let right = quad[(i + 3) % 4];
            if neighbors[corner].len() != 3
                || topology.faces[corner].len() != 3
                || neighbors[left].len() < 5
                || neighbors[right].len() < 5
                || neighbors[corner].contains(&opposite)
                || neighbors[corner]
                    .iter()
                    .filter(|v| neighbors[opposite].contains(v))
                    .count()
                    != 2
            {
                continue;
            }
            let mut affected = topology.faces[corner].clone();
            affected.extend_from_slice(&topology.faces[opposite]);
            affected.sort_unstable();
            affected.dedup();
            if affected
                .iter()
                .any(|&f| mesh.faces[f].iter().any(|v| round.touched.contains(v)))
            {
                continue;
            }
            let position = (mesh.vertices[corner] + mesh.vertices[opposite]) * 0.5;
            let Some(rewritten) =
                collapse_candidates(mesh, &affected, index, [corner, opposite], position)
            else {
                continue;
            };
            round.seeds.extend([mesh.vertices.len(), left, right]);
            mesh.vertices.push(position);
            round.removed.insert(index);
            round.replaced.extend(rewritten);
            for f in affected {
                round.touched.extend(&mesh.faces[f]);
            }
            break;
        }
    }
    round
}

pub(crate) fn collapse_three_valence_corners(mesh: &mut PolyMesh, source: &TriMesh) {
    rewrite(mesh, source, collapse_round);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fans() -> PolyMesh {
        let mut vertices: Vec<_> = (0..8)
            .map(|i| {
                let (y, x) = (i as f64 * std::f64::consts::FRAC_PI_4).sin_cos();
                Vec3::new(x, y, 0.)
            })
            .collect();
        vertices.extend([
            Vec3::new(-0.2, 0.4, 0.),
            Vec3::X * 2.,
            Vec3::Y * 2.,
            -Vec3::X * 2.,
            -Vec3::Y * 2.,
        ]);
        PolyMesh {
            vertices,
            faces: vec![
                vec![0, 1, 2, 8],
                vec![8, 2, 3],
                vec![8, 3, 4, 0],
                vec![0, 4, 5, 6],
                vec![0, 6, 7],
                vec![0, 7, 9, 1],
                vec![3, 2, 10],
                vec![4, 3, 11],
                vec![6, 5, 12],
            ],
        }
    }

    fn corner() -> PolyMesh {
        let vertices = [
            (-1., 0.),
            (0., -1.),
            (1., 0.),
            (0., 1.),
            (-2., 0.),
            (2., -1.),
            (2., 1.),
            (-2., -2.),
            (-2., 2.),
            (1., -2.),
            (1., 2.),
        ]
        .map(|(x, y)| Vec3::new(x, y, 0.))
        .to_vec();
        PolyMesh {
            vertices,
            faces: vec![
                vec![0, 1, 2, 3],
                vec![1, 0, 4, 7],
                vec![0, 3, 8, 4],
                vec![2, 1, 5],
                vec![3, 2, 6],
                vec![2, 5, 6],
                vec![1, 7, 9],
                vec![1, 9, 5],
                vec![3, 6, 10],
                vec![3, 10, 8],
            ],
        }
    }

    #[test]
    fn paired_fans_use_alternating_spokes_in_walk_order() {
        let mut mesh = fans();
        let topology = Topology::new(&mesh);
        let round = merge_round(&mut mesh, &topology);
        assert_eq!(round.removed, HashSet::from([4]));
        assert_eq!(round.replaced[&0], [0, 1, 2, 13]);
        assert_eq!(round.replaced[&2], [2, 3, 4, 13]);
        assert_eq!(round.replaced[&1], [4, 5, 6, 13]);
        assert_eq!(round.replaced[&3], [6, 7, 0, 13]);
        assert!(mesh.vertices[13].length() < 1e-12);
    }

    #[test]
    fn open_fan_cannot_merge() {
        let mut mesh = fans();
        mesh.faces.remove(5);
        let before = mesh.clone();
        merge_three_and_five_valence_triangles(&mut mesh, &TriMesh::default());
        assert_eq!(mesh.faces, before.faces);
        assert_eq!(mesh.vertices, before.vertices);
    }

    #[test]
    fn collapse_joins_diagonal_and_compacts_in_first_use_order() {
        let mut mesh = corner();
        let source = TriMesh {
            vertices: mesh.vertices.clone(),
            triangles: vec![[4, 7, 5], [4, 5, 6], [4, 6, 8]],
        };
        collapse_three_valence_corners(&mut mesh, &source);
        assert_eq!(mesh.vertices.len(), 10);
        assert_eq!(mesh.faces.len(), 9);
        assert_eq!(mesh.faces[0], [0, 1, 2, 3]);
        assert_eq!(mesh.faces[1], [1, 4, 5, 2]);
        assert_eq!(mesh.faces[2], [1, 0, 6]);
        assert_eq!(mesh.faces[3], [4, 1, 7]);
    }

    #[test]
    fn corner_collapse_rejects_flipped_face_without_mutation() {
        let mut mesh = corner();
        mesh.vertices[5].x = 0.5;
        mesh.vertices[6].x = 0.5;
        let before = mesh.clone();
        collapse_three_valence_corners(&mut mesh, &TriMesh::default());
        assert_eq!(mesh.faces, before.faces);
        assert_eq!(mesh.vertices, before.vertices);
    }
}
