/*
 *  Copyright (c) 2026 Jeremy HU <jeremy-at-dust3d dot org>. All rights reserved.
 *
 *  Permission is hereby granted, free of charge, to any person obtaining a copy
 *  of this software and associated documentation files (the "Software"), to deal
 *  in the Software without restriction, including without limitation the rights
 *  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *  copies of the Software, and to permit persons to whom the Software is
 *  furnished to do so, subject to the following conditions:
 *
 *  The above copyright notice and this permission notice shall be included in all
 *  copies or substantial portions of the Software.
 *
 *  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *  SOFTWARE.
 */
//! Per-corner quad cover, adapted from parameterizer.cpp and quadparameterizer.cpp.

use crate::{Error, Options, Param, Progress, TriMesh, Vec2, Vec3, field, topology::Surface};
use std::collections::VecDeque;
use std::f64::consts::{PI, TAU};

mod cover;
mod scaling;
#[cfg(test)]
mod tests;

const NONE: usize = usize::MAX;

fn unit(v: Vec3, fallback: Vec3) -> Vec3 {
    let v = if v.length() < 1e-12 { fallback } else { v };
    let length = v.length();
    if length > f64::EPSILON { v / length } else { v }
}

struct Frame {
    normal: Vec3,
    u: Vec3,
    stretch: Vec2,
}

fn initialize(m: &Surface<'_>, guidance: &[Vec3]) -> Vec<Frame> {
    (0..m.face_count())
        .map(|f| {
            let normal = unit(m.face_normal(f), Vec3::Z);
            let axis = if normal.x.abs() > 0.8 {
                Vec3::Y
            } else {
                Vec3::X
            };
            let direction = if guidance.len() == m.face_count() {
                guidance[f]
            } else {
                axis - normal * axis.dot(normal)
            };
            Frame {
                normal,
                u: unit(direction, m.edge_vector(3 * f)),
                stretch: Vec2::ONE,
            }
        })
        .collect()
}

// Compare directions in the same edge-local coordinates on both faces.
fn quarter_turn(m: &Surface<'_>, c: usize, frames: &[Frame]) -> i32 {
    let mate = m.opposite_corner(c);
    if mate == NONE {
        return 0;
    }
    if c / 3 > mate / 3 {
        return (4 - quarter_turn(m, mate, frames)) % 4;
    }
    let f = &frames[c / 3];
    let g = &frames[mate / 3];
    let a = m.corner_vertex(c);
    let b = m.corner_vertex(m.next_corner(c));
    let edge = unit(m.position(a.max(b)) - m.position(a.min(b)), Vec3::X);
    let y = unit(f.normal.cross(edge), Vec3::Y);
    let yg = unit(g.normal.cross(edge), Vec3::Y);
    let angle = f.u.dot(y).atan2(f.u.dot(edge));
    let mut candidate = g.u;
    let mut best = 0;
    let mut error = f64::INFINITY;
    for r in 0..4 {
        let mut delta = (angle - candidate.dot(yg).atan2(candidate.dot(edge))).abs();
        if delta > PI {
            delta = (delta - TAU).abs();
        }
        if delta < error {
            best = r;
            error = delta;
        }
        candidate = g.normal.cross(candidate);
    }
    best
}

fn rotations(m: &Surface<'_>, frames: &[Frame]) -> Vec<i32> {
    let mut rotation = vec![0; m.corner_count()];
    for c in 0..m.corner_count() {
        let mate = m.opposite_corner(c);
        if mate != NONE && c < mate {
            rotation[c] = quarter_turn(m, c, frames);
            rotation[mate] = (4 - rotation[c]) % 4;
        }
    }
    rotation
}

fn vertex_charges(m: &Surface<'_>, rotation: &[i32]) -> Vec<i32> {
    (0..m.vertex_count())
        .map(|v| {
            let mut charge = 0;
            for &c in m.corners_around_vertex(v) {
                if m.opposite_corner(c) == NONE || m.opposite_corner(m.previous_corner(c)) == NONE {
                    return 0;
                }
                charge += rotation[c];
            }
            charge % 4
        })
        .collect()
}

fn propagate(m: &Surface<'_>, frames: &mut [Frame]) {
    let mut seen = vec![false; frames.len()];
    for seed in 0..frames.len() {
        if seen[seed] {
            continue;
        }
        seen[seed] = true;
        let mut queue = VecDeque::from([seed]);
        while let Some(f) = queue.pop_front() {
            for c in 3 * f..3 * f + 3 {
                let g = m.opposite_corner(c) / 3;
                if g == NONE / 3 || seen[g] {
                    continue;
                }
                let turn = quarter_turn(m, c, frames);
                let neighbor = &mut frames[g];
                for _ in 0..turn {
                    neighbor.u = neighbor.normal.cross(neighbor.u);
                }
                if turn % 2 != 0 {
                    neighbor.stretch = Vec2::new(neighbor.stretch.y, neighbor.stretch.x);
                }
                neighbor.u = unit(neighbor.u, m.edge_vector(3 * g));
                seen[g] = true;
                queue.push_back(g);
            }
        }
    }
}

// An edge parallel to U fixes V and vice versa.
fn constraint(m: &Surface<'_>, c: usize, frame: &Frame, degrees: f64) -> Option<usize> {
    if m.opposite_corner(c) != NONE && m.normal_angle(c).abs() * 180.0 / PI < degrees {
        return None;
    }
    let edge = unit(m.edge_vector(c), Vec3::X);
    let u = unit(frame.u, edge);
    let v = unit(frame.normal.cross(u), Vec3::Y);
    let aligned = |dir| edge.dot(dir).abs().min(1.0).acos() < 10.0 * PI / 180.0;
    match (aligned(u), aligned(v)) {
        (true, false) => Some(1),
        (false, true) => Some(0),
        _ => None,
    }
}

pub(crate) fn parameterize(
    mesh: &TriMesh,
    options: &Options,
    progress: &mut Progress<'_>,
) -> Result<Param, Error> {
    progress(0.0, "Building sizing field");
    if mesh.triangles.is_empty() {
        return Err(Error::Mesh("Empty parameterization".into()));
    }
    let m = Surface::new(mesh);
    let desired = scaling::curvature(&m, options.adaptivity);
    progress(0.04, "Building frame field");
    let mut guidance = field::create(&m, options.sharp_edge)?;
    progress(0.14, "Simplifying singularities");
    field::simplify(&m, &mut guidance, options.sharp_edge, 6);
    progress(0.18, "Building anisotropy field");
    let mut frames = initialize(&m, &guidance);
    scaling::anisotropy(&m, &guidance, options.anisotropy, &mut frames);
    // The C++ conformal correction is disabled; the cover uses curvature directly.
    let mut scale = desired;
    progress(0.24, "Computing quad cover");
    let mut report =
        |fraction: f64, name: &str| progress(0.24 + 0.74 * fraction.clamp(0.0, 1.0), name);
    report(0.0, "Initializing quad cover");
    propagate(&m, &mut frames);
    report(0.08, "Propagating quad field");
    let rotation = rotations(&m, &frames);
    let singular = vertex_charges(&m, &rotation)
        .iter()
        .enumerate()
        .filter_map(|(v, &q)| (q != 0).then_some(v))
        .collect();
    let seam = cover::seams(&m, &rotation);
    report(0.14, "Computing seams");
    let constraints: Vec<_> = (0..m.corner_count())
        .map(|c| constraint(&m, c, &frames[c / 3], options.sharp_edge))
        .collect();
    let base = (m.average_edge_length() * options.edge_scaling).max(1e-12);
    for s in &mut scale {
        *s = base * s.max(1e-12);
    }
    scaling::correct(&m, &rotation, &constraints, &scale, &mut frames);
    report(0.24, "Correcting integrability");
    let cover = cover::Cover {
        mesh: &m,
        frames: &frames,
        rotation: &rotation,
        seam: &seam,
        constraints: &constraints,
        scale: &scale,
    };
    let values = cover.solve(&mut |p, name| report(0.24 + 0.70 * p, name))?;
    report(0.96, "Writing UV map");
    let uvs = values[..2 * m.corner_count()]
        .as_chunks::<6>()
        .0
        .iter()
        .map(|face| std::array::from_fn(|i| Vec2::new(face[2 * i], face[2 * i + 1])))
        .collect::<Vec<_>>();
    if uvs.iter().flatten().any(|p| !p.is_finite()) {
        return Err(Error::Stage("Non-finite UV coordinates".into()));
    }
    report(1.0, "Writing UV map");
    progress(0.98, "Finalizing UVs");
    // Conformal postprocessing is disabled in the reference, so both
    // buffers contain the unmodified first sheet.
    let result = Param {
        original_uvs: uvs.clone(),
        uvs,
        singular,
    };
    progress(1.0, "Finalizing UVs");
    Ok(result)
}
