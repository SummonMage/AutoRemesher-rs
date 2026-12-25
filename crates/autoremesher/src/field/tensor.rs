// Adapted from Eigen's SelfAdjointEigenSolver.h, Tridiagonalization.h,
// Jacobi.h and MathFunctionsImpl.h for real symmetric 3x3 matrices.
//
// Copyright (C) 2008-2010 Gael Guennebaud <gael.guennebaud@inria.fr>
// Copyright (C) 2009 Benoit Jacob <jacob.benoit.1@gmail.com>
// Copyright (C) 2010 Jitse Niesen <jitse@maths.leeds.ac.uk>
// Copyright (C) 2014 Pedro Gonnet (pedro.gonnet@gmail.com)
// Copyright (C) 2016 Gael Guennebaud <gael.guennebaud@inria.fr>
//
// This Source Code Form is subject to the terms of the Mozilla
// Public License v. 2.0. If a copy of the MPL was not distributed
// with this file, You can obtain one at http://mozilla.org/MPL/2.0/.

use nalgebra::{Matrix3, Vector3};

/// Ascending eigenvalues and their column eigenvectors. Keep Eigen's operation
/// order and signs: even small changes can rotate a nearly degenerate frame.
pub(super) fn symmetric(a: Matrix3<f64>) -> (Vector3<f64>, Matrix3<f64>) {
    let mut d = a.diagonal();
    let mut e = [a[(1, 0)], a[(2, 1)]];
    let mut corner = a[(2, 0)];
    let scale = d.amax().max(e[0].abs()).max(e[1].abs()).max(corner.abs());
    if scale != 0.0 {
        d /= scale;
        e[0] /= scale;
        e[1] /= scale;
        corner /= scale;
    }

    // A single reflection eliminates the bottom-left entry.
    let mut q = Matrix3::identity();
    if corner * corner > f64::MIN_POSITIVE {
        let beta = (e[0] * e[0] + corner * corner).sqrt();
        let inv = 1.0 / beta;
        let u = e[0] * inv;
        let v = corner * inv;
        let t = 2.0 * u * e[1] + v * (d[2] - d[1]);
        d[1] += v * t;
        d[2] -= v * t;
        e = [beta, e[1] - u * t];
        q = Matrix3::new(1.0, 0.0, 0.0, 0.0, u, v, 0.0, v, -u);
    }

    let mut end = 2;
    for _ in 0..30 * 3 {
        for i in 0..end {
            let scaled = e[i] / f64::EPSILON;
            if e[i].abs() < f64::MIN_POSITIVE || scaled * scaled <= d[i].abs() + d[i + 1].abs() {
                e[i] = 0.0;
            }
        }
        while end > 0 && e[end - 1] == 0.0 {
            end -= 1;
        }
        if end == 0 {
            break;
        }
        let start = usize::from(e[0] == 0.0);
        qr_step(&mut d, &mut e, &mut q, start, end);
    }

    // Select the first minimum at each step, including for repeated roots.
    for i in 0..2 {
        let mut k = i;
        for j in i + 1..3 {
            if d[j] < d[k] {
                k = j;
            }
        }
        if k != i {
            d.swap_rows(i, k);
            q.swap_columns(i, k);
        }
    }
    (d * scale, q)
}

fn qr_step(d: &mut Vector3<f64>, e: &mut [f64; 2], q: &mut Matrix3<f64>, start: usize, end: usize) {
    // Wilkinson shift with Eigen's scaled hypotenuse and underflow fallback.
    let delta = (d[end - 1] - d[end]) * 0.5;
    let b = e[end - 1];
    let mut shift = d[end];
    if delta == 0.0 {
        shift -= b.abs();
    } else {
        let p = delta.abs().max(b.abs());
        let ratio = delta.abs().min(b.abs()) / p;
        let h = p * (1.0 + ratio * ratio).sqrt();
        let denom = delta + h.copysign(delta);
        shift -= if b * b == 0.0 {
            b / (denom / b)
        } else {
            b * b / denom
        };
    }

    let mut x = d[start] - shift;
    let mut z = e[start];
    for k in start..end {
        if z == 0.0 {
            break;
        }
        let (c, s) = givens(x, z);
        let u = s * d[k] + c * e[k];
        let v = s * e[k] + c * d[k + 1];
        d[k] = c * (c * d[k] - s * e[k]) - s * (c * e[k] - s * d[k + 1]);
        d[k + 1] = s * u + c * v;
        e[k] = c * u - s * v;
        if k > start {
            e[k - 1] = c * e[k - 1] - s * z;
        }
        x = e[k];
        if k + 1 < end {
            z = -s * e[k + 1];
            e[k + 1] *= c;
        }
        if c != 1.0 || s != 0.0 {
            for i in 0..3 {
                let (a, b) = (q[(i, k)], q[(i, k + 1)]);
                q[(i, k)] = c * a - s * b;
                q[(i, k + 1)] = s * a + c * b;
            }
        }
    }
}

fn givens(x: f64, z: f64) -> (f64, f64) {
    if x == 0.0 {
        (0.0, -z.signum())
    } else if x.abs() > z.abs() {
        let t = z / x;
        let c = 1.0 / (1.0 + t * t).sqrt().copysign(x);
        (c, -t * c)
    } else {
        let t = x / z;
        let s = -1.0 / (1.0 + t * t).sqrt().copysign(z);
        (-t * s, s)
    }
}
