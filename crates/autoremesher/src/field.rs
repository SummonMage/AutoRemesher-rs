//! Four-way tangent field, adapted from framefield.cpp.
//! Copyright (c) 2026 Jeremy HU (MIT).

use crate::{Error, Vec3, solver::ConstrainedLeastSquares, topology::Surface};
use nalgebra::{Matrix3, Vector3};
use rayon::prelude::*;

mod simplify;
mod tensor;
pub use simplify::simplify;

fn corners(f: usize) -> std::ops::Range<usize> {
    3 * f..3 * f + 3
}

fn unit(v: Vec3, fallback: Vec3) -> Vec3 {
    if v.length() <= 1e-12 {
        fallback
    } else {
        v / v.length()
    }
}

struct Frame {
    u: Vec3,
    v: Vec3,
}

impl Frame {
    fn new(mesh: &Surface<'_>, f: usize) -> Self {
        let n = unit(mesh.face_normal(f), Vec3::Z);
        let project = |v: Vec3| v - v.dot(n) * n;
        let mut u = project(mesh.edge_vector(3 * f));
        if u.length() <= 1e-12 {
            u = project(if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y });
        }
        let u = unit(u, Vec3::X);
        Self { u, v: n.cross(u) }
    }

    fn angle(&self, d: Vec3) -> f64 {
        d.dot(self.v).atan2(d.dot(self.u))
    }

    fn direction(&self, angle: f64) -> Vec3 {
        self.u * angle.cos() + self.v * angle.sin()
    }
}

fn curvature(mesh: &Surface<'_>) -> Vec<Matrix3<f64>> {
    let mut tensors = vec![Matrix3::zeros(); mesh.vertex_count()];
    for c in 0..mesh.corner_count() {
        let opposite = mesh.opposite_corner(c);
        if opposite == usize::MAX || opposite < c {
            continue;
        }
        let edge = mesh.edge_vector(c);
        let d = Vector3::from(unit(edge, Vec3::X).to_array());
        // Compute each symmetric coefficient just once. Changing which
        // component multiplies the dihedral first can change eigenvalue ties.
        let weight = edge.length() * mesh.normal_angle(c);
        let contribution = Matrix3::from_fn(|i, j| weight * d[i.min(j)] * d[i.max(j)]);
        tensors[mesh.corner_vertex(c)] += contribution;
        tensors[mesh.corner_vertex(mesh.next_corner(c))] += contribution;
    }
    tensors
}

fn principal_direction(mut tensor: Matrix3<f64>) -> Option<(Vec3, f64)> {
    let trace = tensor.trace();
    let regularizer = if trace == 0. { 1e-6 } else { 1e-6 * trace };
    tensor += Matrix3::identity() * regularizer;
    let (values, vectors) = tensor::symmetric(tensor);
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| {
        values[j]
            .abs()
            .total_cmp(&values[i].abs())
            .then(values[i].total_cmp(&values[j]))
    });
    let d = vectors.column(order[0]);
    Some((
        Vec3::new(d.x, d.y, d.z),
        (values[order[0]] - values[order[1]]).abs(),
    ))
}

fn normalize_periodic(periodic: &mut [f64]) {
    for pair in periodic.as_chunks_mut::<2>().0 {
        let length = pair[0].hypot(pair[1]);
        if length > 1e-30 {
            pair[0] /= length;
            pair[1] /= length;
        }
    }
}

pub fn create(mesh: &Surface<'_>, sharp_edge_degrees: f64) -> Result<Vec<Vec3>, Error> {
    let faces = mesh.face_count();
    if faces == 0 {
        return Err(Error::Mesh("Frame field requires faces".into()));
    }
    let sharp = sharp_edge_degrees.to_radians();
    let frames: Vec<_> = (0..faces)
        .into_par_iter()
        .map(|f| Frame::new(mesh, f))
        .collect();
    let tensors = curvature(mesh);
    let mut periodic = vec![0.; 2 * faces];
    let mut certainty = vec![0.; faces];
    let mut locked = vec![false; faces];

    // A fourth-angle embedding identifies all four equivalent frame directions.
    periodic
        .par_chunks_mut(2)
        .zip(&mut certainty)
        .zip(&mut locked)
        .enumerate()
        .for_each(|(f, ((pair, weight), lock))| {
            let feature = corners(f).rev().find(|&c| {
                mesh.opposite_corner(c) == usize::MAX || mesh.normal_angle(c).abs() > sharp
            });
            let direction = if let Some(c) = feature {
                *lock = true;
                mesh.edge_vector(c)
            } else {
                let tensor = corners(f).map(|c| tensors[mesh.corner_vertex(c)]).sum();
                let Some((d, w)) = principal_direction(tensor) else {
                    return;
                };
                *weight = w;
                d
            };
            let angle = 4. * frames[f].angle(direction);
            pair.copy_from_slice(&[angle.cos(), angle.sin()]);
        });
    drop(tensors);
    normalize_periodic(&mut periodic);
    let mut system = ConstrainedLeastSquares::new(2 * faces);
    for (f, &lock) in locked.iter().enumerate() {
        if lock {
            system.add_constraint(&[(2 * f, 1.)], periodic[2 * f]);
            system.add_constraint(&[(2 * f + 1, 1.)], periodic[2 * f + 1]);
        }
    }
    for c in 0..mesh.corner_count() {
        let other = mesh.opposite_corner(c);
        let (f, g) = (c / 3, other / 3);
        if other == usize::MAX || f < g {
            continue;
        }
        let edge = mesh.edge_vector(c);
        let transport = -4. * (frames[g].angle(edge) - frames[f].angle(edge));
        let (sin, cos) = transport.sin_cos();
        system.add_energy(&[(2 * f, cos), (2 * f + 1, sin), (2 * g, -1.)], 0., 1.);
        system.add_energy(&[(2 * f, -sin), (2 * f + 1, cos), (2 * g + 1, -1.)], 0., 1.);
    }
    let maximum = certainty.iter().copied().fold(0., f64::max);
    let mut rows = vec![];
    for (f, &value) in certainty.iter().enumerate() {
        if value > 0. {
            let weight = (value / maximum).powi(2);
            for i in [2 * f, 2 * f + 1] {
                let row = system.add_energy(&[(i, 1.)], periodic[i], weight);
                rows.push((row, i));
            }
        }
    }
    // Reuse the factorization while projecting the solution onto the unit circle.
    for _ in 0..5 {
        for &(row, i) in &rows {
            system.set_energy_right_hand_side(row, periodic[i]);
        }
        periodic = system.solve()?;
        normalize_periodic(&mut periodic);
    }
    Ok(frames
        .iter()
        .zip(periodic.as_chunks::<2>().0)
        .map(|(basis, p)| basis.direction(p[1].atan2(p[0]) / 4.))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TriMesh;

    fn grid(n: usize) -> TriMesh {
        let mut mesh = TriMesh::default();
        for y in 0..n {
            for x in 0..n {
                let a = n * y + x;
                mesh.vertices.push(Vec3::new(x as f64, y as f64, 0.));
                if x + 1 < n && y + 1 < n {
                    mesh.triangles
                        .extend([[a, a + 1, a + n + 1], [a, a + n + 1, a + n]]);
                }
            }
        }
        mesh
    }

    #[test]
    fn parallel_transport_preserves_grid_axes_modulo_quarter_turns() {
        let grid = grid(5);
        let mesh = Surface::new(&grid);
        let mut field = create(&mesh, 90.).unwrap();
        assert_eq!(field.len(), mesh.face_count());
        for d in &field {
            assert!((d.length() - 1.).abs() < 1e-10);
            assert!(d.x.abs().max(d.y.abs()) > 1. - 1e-10);
        }
        assert_eq!(simplify(&mesh, &mut field, 90., 3).before, 0);
    }

    #[test]
    fn strongest_curvature_uses_absolute_eigenvalue() {
        let axis = Vector3::new(1., -1., 0.).normalize();
        let (d, certainty) = principal_direction(
            -3. * axis * axis.transpose() + Vector3::z() * Vector3::z().transpose(),
        )
        .unwrap();
        assert!(d.dot(Vec3::new(1., -1., 0.).normalize()).abs() > 1. - 1e-10);
        assert!((certainty - 4.).abs() < 1e-10);
    }

    #[test]
    fn opposite_charges_cancel_unless_features_block_the_path() {
        let grid = grid(8);
        let mesh = Surface::new(&grid);
        let mut field = vec![Vec3::X; mesh.face_count()];
        // Only the shared diagonal exceeds a 45-degree jump.
        let f = 2 * (3 * 7 + 3);
        field[f] = Vec3::new(0.8, 0.6, 0.);
        field[f + 1] = Vec3::new(0.8, -0.6, 0.);
        let original = field.clone();
        let locked = simplify(&mesh, &mut field, 0., 3);
        assert_eq!((locked.before, locked.after, locked.cancelled), (2, 2, 0));
        assert_eq!(field, original);
        let result = simplify(&mesh, &mut field, 90., 3);
        assert_eq!((result.before, result.after, result.cancelled), (2, 0, 1));
        assert_eq!(simplify(&mesh, &mut field, 90., 3).before, 0);
    }
}
