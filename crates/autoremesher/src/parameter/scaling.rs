// See parameter.rs for copyright and license.
use super::{Frame, NONE, Surface, Vec2, Vec3, unit};
use crate::solver::ConstrainedLeastSquares;

pub(super) fn curvature(m: &Surface<'_>, adaptivity: f64) -> Vec<f64> {
    let mut scale = vec![1.0; m.face_count()];
    if adaptivity <= 0.0 {
        return scale;
    }
    let mut normals = vec![Vec3::ZERO; m.vertex_count()];
    for (f, face) in m.mesh.triangles.iter().enumerate() {
        let n = m.face_normal(f);
        for &v in face {
            normals[v] += n;
        }
    }
    // Match Vector3::normalize's division: multiplying by the reciprocal
    // can turn identical planar normals into a nonzero acos curvature.
    for n in &mut normals {
        let length = n.length();
        if length > f64::EPSILON {
            *n /= length;
        }
    }
    let mut curvature = vec![0.0_f64; m.vertex_count()];
    for (v, value) in curvature.iter_mut().enumerate() {
        for &c in m.corners_around_vertex(v) {
            for &u in m.triangle(c / 3) {
                let distance = m.position(u).distance(m.position(v));
                if distance > 0.0 {
                    *value =
                        value.max(normals[v].dot(normals[u]).clamp(-1.0, 1.0).acos() / distance);
                }
            }
        }
    }
    let average = curvature.iter().sum::<f64>() / curvature.len() as f64;
    if average > 0.0 {
        for (s, face) in scale.iter_mut().zip(&m.mesh.triangles) {
            let relative = face.iter().map(|&v| curvature[v]).sum::<f64>() / 3.0 / average;
            *s = relative.max(1e-3).powf(-adaptivity).clamp(0.3, 3.0);
        }
    }
    scale
}

// Symmetric normal-cycle tensor stored as xx, xy, yy, xz, yz, zz.
fn quadratic(t: [f64; 6], v: Vec3) -> f64 {
    let Vec3 { x, y, z } = v;
    t[0] * x * x + t[2] * y * y + t[5] * z * z + 2.0 * (t[1] * x * y + t[3] * x * z + t[4] * y * z)
}

pub(super) fn anisotropy(m: &Surface<'_>, field: &[Vec3], amount: f64, frames: &mut [Frame]) {
    if amount <= 0.0 || field.len() != m.face_count() {
        return;
    }
    let mut tensor = vec![[0.0; 6]; m.vertex_count()];
    let mut neighbors = vec![Vec::new(); m.vertex_count()];
    for c in 0..m.corner_count() {
        let a = m.corner_vertex(c);
        let b = m.corner_vertex(m.next_corner(c));
        // Shared edges intentionally appear twice in the smoothing stencil.
        neighbors[a].push(b);
        neighbors[b].push(a);
        let mate = m.opposite_corner(c);
        if mate == NONE || mate < c {
            continue;
        }
        let edge = m.edge_vector(c);
        let len = edge.length();
        if len <= 0.0 {
            continue;
        }
        let Vec3 { x, y, z } = edge / len;
        let w = len * m.normal_angle(c);
        for (i, d) in [
            w * x * x,
            w * x * y,
            w * y * y,
            w * x * z,
            w * y * z,
            w * z * z,
        ]
        .into_iter()
        .enumerate()
        {
            tensor[a][i] += d;
            tensor[b][i] += d;
        }
    }
    let mut next = tensor.clone();
    for _ in 0..12 {
        for (v, list) in neighbors.iter().enumerate() {
            if !list.is_empty() {
                for i in 0..6 {
                    let sum = list.iter().map(|&n| tensor[n][i]).sum::<f64>();
                    next[v][i] = 0.5 * tensor[v][i] + 0.5 * sum / list.len() as f64;
                }
            }
        }
        std::mem::swap(&mut tensor, &mut next);
    }
    let mut total = 0.0;
    let along: Vec<_> = field
        .iter()
        .enumerate()
        .map(|(f, u)| {
            let t = std::array::from_fn(|i| m.triangle(f).iter().map(|&v| tensor[v][i]).sum());
            let length = u.length();
            let b = if length > f64::EPSILON {
                *u / length
            } else {
                Vec3::ZERO
            };
            let u = quadratic(t, m.face_normal(f).cross(b)).abs();
            let v = quadratic(t, b).abs();
            total += u + v;
            (u, v)
        })
        .collect();
    if total <= 0.0 {
        return;
    }
    let floor = 0.001 * total / (2.0 * frames.len() as f64);
    let limit = 2.3_f64.sqrt();
    for (frame, (u, v)) in frames.iter_mut().zip(along) {
        let rho = ((v + floor) / (u + floor))
            .powf(0.25)
            .powf(amount)
            .clamp(1.0 / limit, limit);
        frame.stretch = Vec2::new(rho, 1.0 / rho);
    }
}

// A clockwise quarter turn in the coordinate frame, not in space.
pub(super) fn rotate(v: Vec2, r: i32) -> Vec2 {
    match r {
        0 => v,
        1 => Vec2::new(v.y, -v.x),
        2 => -v,
        3 => Vec2::new(-v.y, v.x),
        _ => unreachable!(),
    }
}

pub(super) fn correct(
    m: &Surface<'_>,
    rotation: &[i32],
    constraints: &[Option<usize>],
    scale: &[f64],
    frames: &mut [Frame],
) {
    let perp: Vec<_> = frames
        .iter()
        .enumerate()
        .map(|(f, b)| unit(b.normal.cross(b.u), m.edge_vector(3 * f)))
        .collect();
    let sizes: Vec<_> = frames
        .iter()
        .zip(scale)
        .map(|(b, s)| b.stretch * *s)
        .collect();
    // Edge request and derivatives w.r.t. angle, log U scale, log V scale.
    let request = |c: usize| {
        let f = c / 3;
        let e = m.edge_vector(c);
        let a = frames[f].u.dot(e);
        let b = perp[f].dot(e);
        let value = Vec2::new(a, b) / sizes[f];
        [
            value,
            Vec2::new(b, -a) / sizes[f],
            Vec2::new(-value.x, 0.0),
            Vec2::new(0.0, -value.y),
        ]
    };
    let mut system = ConstrainedLeastSquares::new(3 * frames.len());
    let mut any = false;
    for (c, &r) in rotation.iter().enumerate() {
        let mate = m.opposite_corner(c);
        if mate == NONE || mate < c {
            continue;
        }
        any = true;
        let here = request(c);
        let there = request(mate).map(|v| rotate(v, r));
        for k in 0..2 {
            let row: [_; 6] = std::array::from_fn(|i| {
                let (corner, d) = if i < 3 { (c, here) } else { (mate, there) };
                (corner / 3 * 3 + i % 3, d[1 + i % 3][k])
            });
            system.add_energy(&row, -(here[0][k] + there[0][k]), 1.0);
        }
    }
    if !any {
        return;
    }
    for (f, group) in constraints.as_chunks::<3>().0.iter().enumerate() {
        for i in 0..3 {
            let row = [(3 * f + i, 1.0)];
            if i == 0 && group.iter().any(Option::is_some) {
                system.add_constraint(&row, 0.0);
            } else {
                system.add_energy(&row, 0.0, 1e-4);
            }
        }
    }
    let Ok(delta) = system.solve() else { return };
    let limit = 1.5_f64.ln();
    let mut before = 0.0;
    let mut after = 0.0;
    for (f, frame) in frames.iter_mut().enumerate() {
        let angle = delta[3 * f].clamp(-0.3, 0.3);
        frame.u = unit(angle.cos() * frame.u + angle.sin() * perp[f], frame.u);
        for k in 0..2 {
            frame.stretch[k] *= delta[3 * f + k + 1].clamp(-limit, limit).exp();
        }
        let area = m
            .edge_vector(3 * f)
            .cross(-m.edge_vector(3 * f + 2))
            .length();
        before += area / (sizes[f].x * sizes[f].y);
        let size = frame.stretch * scale[f];
        after += area / (size.x * size.y);
    }
    if before > 0.0 && after > 0.0 {
        let factor = (after / before).sqrt();
        for frame in frames {
            frame.stretch *= factor;
        }
    }
}
