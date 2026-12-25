//! Topology rewrites run in a fixed order. Each pass sees the compacted
//! result of its predecessor; local smoothing keeps the outer rings fixed.
use crate::{PolyMesh, Progress, TriMesh, assembly, edges, fans, polygons, valence};
use std::collections::HashSet;

pub(crate) fn smooth_around_vertices(
    mesh: &mut PolyMesh,
    seeds: &HashSet<usize>,
    iterations: usize,
    source: &TriMesh,
) {
    if seeds.is_empty() || mesh.faces.is_empty() || iterations == 0 {
        return;
    }
    let mut incident = vec![vec![]; mesh.vertices.len()];
    for (i, face) in mesh.faces.iter().enumerate() {
        for &v in face {
            incident[v].push(i);
        }
    }
    // A face ring includes the corner opposite the seed in each quad.
    let mut patch = HashSet::new();
    let mut frontier: Vec<_> = seeds
        .iter()
        .copied()
        .filter(|&i| i < incident.len())
        .collect();
    for _ in 0..3 {
        frontier = frontier
            .iter()
            .flat_map(|&i| incident[i].iter().copied())
            .filter(|&f| patch.insert(f))
            .flat_map(|f| mesh.faces[f].iter().copied())
            .collect();
    }
    let movable: HashSet<_> = patch
        .iter()
        .flat_map(|&i| mesh.faces[i].iter().copied())
        .filter(|&v| incident[v].iter().all(|f| patch.contains(f)))
        .collect();
    if movable.is_empty() {
        return;
    }
    assembly::smooth_and_project(mesh, source, iterations, Some(&movable));
}

pub(crate) fn finish(mesh: &mut PolyMesh, source: &TriMesh, progress: &mut Progress<'_>) {
    progress(0.44, "Splitting seven edge faces");
    polygons::split_seven_edge_faces(mesh);
    progress(0.45, "Splitting six edge faces");
    polygons::split_six_edge_faces(mesh);
    // Triangle cleanup can generate pentagons. Merge those before switching
    // quad edges so the later valence passes see the reconnected topology.
    progress(0.46, "Cleaning up triangles");
    polygons::cleanup_triangles(mesh, source);
    progress(0.53, "Merging shared five edge faces");
    polygons::merge_shared_five_edge_faces(mesh, &mut |p, s| progress(0.53 + 0.32 * p, s), source);
    progress(0.85, "Switching high valence edges");
    edges::switch_high_valence_edges(mesh, source);
    progress(0.89, "Converting triangle and five edge fans");
    fans::convert_triangle_and_five_edge_fans(mesh, source);
    progress(0.93, "Collapsing three valence diagonals");
    fans::collapse_three_valence_diagonals(mesh, source);
    progress(0.95, "Merging double shared edge quads");
    fans::merge_double_shared_edge_quads(mesh, source);
    progress(0.96, "Merging three and five valence triangles");
    valence::merge_three_and_five_valence_triangles(mesh, source);
    progress(0.97, "Collapsing three valence corners");
    valence::collapse_three_valence_corners(mesh, source);
    progress(0.98, "Splitting high valence triangle fans");
    edges::split_high_valence_triangle_fans(mesh, source);
    progress(0.99, "Collapsing three valence edge pairs");
    edges::collapse_three_valence_edge_pairs(mesh, source);
    progress(1.0, "");
}
