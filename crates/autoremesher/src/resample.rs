/*
 * Adapted from AutoRemesher/autoremesher.cpp.
 * Copyright (c) 2026 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
mod decimate;

use crate::{Error, Options, Preview, Progress, Stats, TriMesh, Vec3};
use std::time::Instant;

fn decimation_target(count: usize, budget: f64) -> Option<usize> {
    (budget >= 1.0 && count as f64 >= 8.0 * budget).then_some((4.0 * budget) as usize)
}

fn simplify(mesh: &mut TriMesh, length: f64, sharp_edge: f64, stats: &mut Stats) {
    let area: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.vertices[i]);
            (b - a).cross(c - a).length() * 0.5
        })
        .sum();
    let budget = area / (length * length * 0.86602540378 * 0.5);
    let before = mesh.triangles.len();
    if let Some(target) = decimation_target(before, budget)
        && let Some(reduced) = decimate::reduce(mesh, target, sharp_edge)
    {
        stats.decimated_islands += 1;
        stats.decimated_before += before;
        stats.decimated_after += reduced.triangles.len();
        *mesh = reduced;
    }
}

/// Empty means the uniform field. Estimate curvature by the sum of normal
/// angles divided by total edge length over each unique one-ring.
fn adaptive_lengths(mesh: &TriMesh, length: f64, adaptivity: f64) -> Vec<f64> {
    const EPS: f64 = 1e-12;
    if adaptivity <= 0.0 {
        return Vec::new();
    }
    let mut normals = vec![Vec3::ZERO; mesh.vertices.len()];
    let mut neighbors = vec![Vec::new(); mesh.vertices.len()];
    let mut areas = Vec::with_capacity(mesh.triangles.len());
    for tri in &mesh.triangles {
        let [a, b, c] = tri.map(|i| mesh.vertices[i]);
        let cross = (b - a).cross(c - a);
        let area = cross.length() * 0.5;
        areas.push(area);
        if area > EPS {
            let normal = (cross / cross.length()) * area;
            for (i, &v) in tri.iter().enumerate() {
                normals[v] += normal;
                neighbors[v].extend([tri[(i + 1) % 3], tri[(i + 2) % 3]]);
            }
        }
    }
    for normal in &mut normals {
        let length = normal.length();
        if length > f64::EPSILON {
            *normal /= length;
        }
    }
    let mut importance = vec![0.0; mesh.vertices.len()];
    let mut positive = Vec::new();
    for (v, mut ring) in neighbors.into_iter().enumerate() {
        if normals[v] == Vec3::ZERO {
            continue;
        }
        ring.sort_unstable();
        ring.dedup();
        let (mut angles, mut distance) = (0.0, 0.0);
        for u in ring {
            let d = mesh.vertices[u].distance(mesh.vertices[v]);
            if d > EPS && normals[u] != Vec3::ZERO {
                angles += normals[u].dot(normals[v]).clamp(-1.0, 1.0).acos();
                distance += d;
            }
        }
        if distance > EPS {
            importance[v] = angles / distance;
            if importance[v] > EPS {
                positive.push(importance[v]);
            }
        }
    }
    if positive.is_empty() {
        return Vec::new();
    }
    let index = (positive.len() - 1) * 3 / 4;
    let reference = *positive.select_nth_unstable_by(index, f64::total_cmp).1;
    let strength = adaptivity.min(2.0) * 7.0;
    for x in &mut importance {
        *x = 1.0 + strength * (*x / reference).min(4.0).powi(2);
    }
    // Normalize the area integral of 1/h² before applying the safety limits.
    let (mut total, mut weighted) = (0.0, 0.0);
    for (&[a, b, c], area) in mesh.triangles.iter().zip(areas) {
        total += area;
        weighted += area * (importance[a] + importance[b] + importance[c]) / 3.0;
    }
    let average = weighted / total;
    for x in &mut importance {
        *x = length * (average / *x).sqrt().clamp(0.35, 3.0);
    }
    importance
}

pub(crate) fn resample(
    mesh: &mut TriMesh,
    options: &Options,
    global_length: f64,
    stats: &mut Stats,
    preview: Option<&mut Preview>,
    progress: &mut Progress<'_>,
) -> Result<(), Error> {
    progress(0.0, "Decimation");
    let start = Instant::now();
    simplify(mesh, global_length, options.sharp_edge, stats);
    stats
        .stages
        .push(("Decimation".into(), start.elapsed().as_micros() as u64));
    if let Some(preview) = preview {
        preview.decimated = mesh.clone();
    }
    progress(0.0, "Adaptive target length field");
    let start = Instant::now();
    let lengths = adaptive_lengths(mesh, global_length, options.adaptivity);
    stats.stages.push((
        "Adaptive target length field".into(),
        start.elapsed().as_micros() as u64,
    ));
    let start = Instant::now();
    let result = crate::isotropic::remesh(mesh, options, global_length, &lengths, progress);
    stats.stages.push((
        "Isotropic remeshing".into(),
        start.elapsed().as_micros() as u64,
    ));
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(n: usize) -> TriMesh {
        let mut mesh = TriMesh::default();
        for y in 0..=n {
            for x in 0..=n {
                let i = mesh.vertices.len();
                mesh.vertices.push(Vec3::new(x as f64, y as f64, 0.0));
                if x < n && y < n {
                    mesh.triangles
                        .extend([[i, i + 1, i + n + 2], [i, i + n + 2, i + n + 1]]);
                }
            }
        }
        mesh
    }

    #[test]
    fn density_threshold_is_inclusive_and_respects_small_islands() {
        assert_eq!(decimation_target(80, 10.0), Some(40));
        assert_eq!(decimation_target(79, 10.0), None);
        assert_eq!(decimation_target(80, 0.99), None);
        assert_eq!(decimation_target(100, 10.6), Some(42));
    }

    #[test]
    fn dense_patch_retains_original_positions_and_winding() {
        let mut mesh = grid(20);
        for p in &mut mesh.vertices {
            *p += Vec3::splat(1e10);
        }
        let original = mesh.clone();
        let mut stats = Stats::default();
        simplify(&mut mesh, 4.0, 90.0, &mut stats);
        assert_eq!(stats.decimated_islands, 1);
        assert_eq!(stats.decimated_before, original.triangles.len());
        assert_eq!(stats.decimated_after, mesh.triangles.len());
        let target = (4.0 * 400.0 / (16.0 * 0.86602540378 * 0.5)) as usize;
        assert!((target - 1..=target).contains(&mesh.triangles.len()));
        assert!(mesh.vertices.iter().all(|p| original.vertices.contains(p)));
        let mut edges = std::collections::HashSet::new();
        for &[a, b, c] in &mesh.triangles {
            assert!(edges.insert((a, b)) && edges.insert((b, c)) && edges.insert((c, a)));
            let [a, b, c] = [a, b, c].map(|i| mesh.vertices[i]);
            assert!((b - a).cross(c - a).z > 0.0);
        }
        let mut second = original;
        simplify(&mut second, 4.0, 90.0, &mut stats);
        assert_eq!(mesh.vertices, second.vertices);
        assert_eq!(mesh.triangles, second.triangles);
    }

    #[test]
    fn adaptive_field_favors_curvature_and_saturates() {
        let mut mesh = grid(8);
        assert!(adaptive_lengths(&mesh, 1.0, 1.0).is_empty());
        mesh.vertices[40].z = 1.5;
        assert!(adaptive_lengths(&mesh, 1.0, 0.0).is_empty());
        let h = adaptive_lengths(&mesh, 1.0, 2.0);
        assert_eq!(h.len(), mesh.vertices.len());
        assert!(h.iter().all(|x| (0.35..=3.0).contains(x)));
        assert!(h[40] < 1.0 && h[0] > 1.0);
        assert_eq!(h, adaptive_lengths(&mesh, 1.0, 3.0));
    }

    #[test]
    fn tetrahedron_link_prevents_collapsing_opposite_faces() {
        let mesh = TriMesh {
            vertices: vec![Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z],
            triangles: vec![[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]],
        };
        assert!(decimate::reduce(&mesh, 2, 0.0).is_none());
    }
}
