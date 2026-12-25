// See parameter.rs for copyright and license.
use super::{Error, Frame, NONE, Progress, Surface, VecDeque, unit};
use crate::solver::MixedIntegerLeastSquares as System;

pub(super) fn seams(m: &Surface<'_>, rotation: &[i32]) -> Vec<bool> {
    let mut seam = vec![true; m.corner_count()];
    let mut seen = vec![false; m.face_count()];
    let mut queue = VecDeque::from([0]);
    seen[0] = true;
    while let Some(f) = queue.pop_front() {
        for c in 3 * f..3 * f + 3 {
            let oc = m.opposite_corner(c);
            if oc != NONE && rotation[c] == 0 && !seen[oc / 3] {
                seen[oc / 3] = true;
                queue.push_back(oc / 3);
                seam[c] = false;
                seam[oc] = false;
            }
        }
    }
    // Trim dangling cuts unless they carry a rotation.
    let mut degree = vec![0usize; m.vertex_count()];
    for (c, &cut) in seam.iter().enumerate() {
        if cut {
            degree[m.corner_vertex(c)] += 1;
        }
    }
    loop {
        let mut changed = false;
        for (c, &r) in rotation.iter().enumerate() {
            let oc = m.opposite_corner(c);
            let v = m.corner_vertex(c);
            if oc != NONE && seam[c] && r == 0 && degree[v] == 1 {
                let w = m.corner_vertex(m.next_corner(c));
                seam[c] = false;
                seam[oc] = false;
                degree[v] -= 1;
                degree[w] = degree[w].saturating_sub(1);
                changed = true;
            }
        }
        if !changed {
            return seam;
        }
    }
}

// Each row of a quarter-turn matrix has exactly one nonzero entry.
fn rotated(base: usize, axis: usize, rotation: i32) -> (usize, f64) {
    let r = rotation as usize;
    (
        base + (r + axis) % 2,
        if (r + axis) % 4 < 2 { 1.0 } else { -1.0 },
    )
}

pub(super) struct Cover<'a> {
    pub mesh: &'a Surface<'a>,
    pub frames: &'a [Frame],
    pub rotation: &'a [i32],
    pub seam: &'a [bool],
    pub constraints: &'a [Option<usize>],
    pub scale: &'a [f64],
}

impl Cover<'_> {
    fn constrain(&self, s: &mut System) {
        let m = self.mesh;
        let t = |c| 2 * m.corner_count() + 2 * c;
        for k in 0..2 {
            s.add_constraint(&[(k, 1.0)]);
        }
        // Opposing seam translations must cancel after parallel transport.
        for (c, &r) in self.rotation.iter().enumerate() {
            let oc = m.opposite_corner(c);
            if oc == NONE {
                continue;
            }
            for k in 0..2 {
                if self.seam[c] {
                    s.add_constraint(&[(t(c) + k, 1.0), rotated(t(oc), k, r)]);
                } else {
                    s.add_constraint(&[(t(c) + k, 1.0)]);
                }
            }
        }
        for (c, &r) in self.rotation.iter().enumerate() {
            let oc = m.opposite_corner(c);
            if oc == NONE {
                continue;
            }
            for k in 0..2 {
                let (other, sign) = rotated(2 * m.next_corner(oc), k, r);
                s.add_constraint(&[(2 * c + k, 1.0), (other, -sign), (t(c) + k, -1.0)]);
            }
        }
        // Close the translation cycle only around regular interior vertices.
        'vertex: for vertex in 0..m.vertex_count() {
            let fan = m.corners_around_vertex(vertex);
            let Some(&start) = fan.first() else { continue };
            let mut c = start;
            let mut wheel = Vec::with_capacity(fan.len());
            let mut accumulated = 0;
            loop {
                let oc = m.opposite_corner(c);
                if oc == NONE || wheel.len() > fan.len() + 1 {
                    continue 'vertex;
                }
                wheel.push((c, accumulated));
                accumulated = (accumulated + self.rotation[c]) % 4;
                c = m.next_corner(oc);
                if c == start {
                    break;
                }
            }
            if accumulated == 0 {
                for k in 0..2 {
                    let row: Vec<_> = wheel.iter().map(|&(c, r)| rotated(t(c), k, r)).collect();
                    s.add_constraint(&row);
                }
            }
        }
        for (c, &axis) in self.constraints.iter().enumerate() {
            if let Some(k) = axis {
                let a = 2 * c + k;
                let b = 2 * m.next_corner(c) + k;
                s.set_variable_period(a, 1);
                s.set_variable_period(b, 1);
                s.add_constraint(&[(a, 1.0), (b, -1.0)]);
            }
        }
    }

    pub(super) fn solve(&self, progress: &mut Progress<'_>) -> Result<Vec<f64>, Error> {
        progress(0.0, "Building cover system");
        let m = self.mesh;
        let count = 2 * m.corner_count();
        let mut s = System::new(2 * count);
        for i in count..2 * count {
            s.set_variable_period(i, 2);
        }
        for (f, frame) in self.frames.iter().enumerate() {
            let size = frame.stretch * self.scale[f];
            let v = unit(frame.normal.cross(frame.u), m.edge_vector(3 * f));
            for c in 3 * f..3 * f + 3 {
                let n = m.next_corner(c);
                let e = m.edge_vector(c);
                for (k, dir) in [frame.u, v].into_iter().enumerate() {
                    s.add_energy(
                        &[(2 * n + k, 1.0), (2 * c + k, -1.0)],
                        dir.dot(e) / size[k],
                        size.x * size.y,
                    );
                }
            }
        }
        self.constrain(&mut s);
        progress(0.2, "Eliminating cover constraints");
        s.finalize_constraints();
        for iteration in 0..100 {
            progress(
                0.3 + 0.65 * (iteration.min(4) as f64 / 4.0),
                "Rounding cover to integers",
            );
            s.solve_iteration()?;
            if s.converged() {
                progress(0.98, "Rounding cover to integers");
                return Ok((0..count)
                    .map(|i| {
                        let value = s.value(i);
                        let integer = value.round();
                        if (value - integer).abs() < 0.01 {
                            integer
                        } else {
                            value
                        }
                    })
                    .collect());
            }
        }
        Err(Error::Stage("Cover rounding did not converge".into()))
    }
}
