use super::*;

fn close(x: &[f64], expected: &[f64]) {
    assert_eq!(x.len(), expected.len());
    for (&a, &b) in x.iter().zip(expected) {
        assert!((a - b).abs() < 1e-7, "{x:?} != {expected:?}");
    }
}

#[test]
fn affine_chain_weighting_rhs_and_cache_invalidation() {
    let mut s = ConstrainedLeastSquares::new(4);
    let id = s.add_energy(&[(0, 1.)], 1., 3.);
    s.add_energy(&[(1, 1.)], 6., 1.);
    s.add_constraint(&[(0, 2.), (1, -1.)], 0.);
    s.add_constraint(&[(1, 1.), (2, 1.)], 4.);
    s.add_constraint(&[(3, 1.)], -2.);
    s.add_constraint(&[(1, 2.), (2, 2.)], 8.);
    close(&s.solve().unwrap(), &[15. / 7., 30. / 7., -2. / 7., -2.]);
    let factor = s.cache.as_ref().unwrap().factor.as_ref().unwrap().storage();
    s.set_energy_right_hand_side(id, 3.);
    close(&s.solve().unwrap(), &[3., 6., -2., -2.]);
    assert_eq!(
        factor,
        s.cache.as_ref().unwrap().factor.as_ref().unwrap().storage()
    );
    s.add_constraint(&[(2, 1.)], 0.);
    close(&s.solve().unwrap(), &[2., 4., 0., -2.]);
    s.clear_constraints();
    close(&s.solve().unwrap(), &[3., 6., 0., 0.]);
    s.add_energy(&[(0, 1.)], 5., 3.);
    close(&s.solve().unwrap(), &[4., 6., 0., 0.]);
}

#[test]
fn rank_deficient_energy_uses_relative_ridge() {
    for w in [1e-15, 1., 1e15] {
        let mut s = ConstrainedLeastSquares::new(3);
        s.add_energy(&[(0, 1.), (1, -1.)], 4., w);
        let x = s.solve().unwrap();
        close(&[x[0] - x[1], x[2]], &[4., 0.]);
        assert!((x[0] + x[1]).abs() < 1e-3);
    }
}

#[test]
fn kkt_sparse_qr_filters_dependent_equations() {
    let mut s = ConstrainedLeastSquares::new(3);
    for i in 0..3 {
        s.add_energy(&[(i, 1.)], 0., 1.);
    }
    s.add_constraint(&[(0, 1.), (1, 1.), (2, 1.)], 6.);
    close(&s.solve().unwrap(), &[2., 2., 2.]);
    assert!(s.cache.is_none());
    s.add_constraint(&[(0, 1.), (1, -1.)], 2.);
    s.add_constraint(&[(0, 2.), (2, 1.)], 8.);
    s.add_constraint(&[(0, -3.), (1, -3.), (2, -3.)], -18.);
    assert_eq!(independent_constraints(&s.constraints, 3).len(), 2);
    close(&s.solve().unwrap(), &[3., 1., 2.]);
}

#[test]
fn invalid_systems_fail_instead_of_returning_nonfinite_values() {
    let mut s = ConstrainedLeastSquares::new(1);
    assert!(s.solve().is_err());
    let id = s.add_energy(&[(0, 1.)], f64::NAN, 1.);
    assert!(s.solve().is_err());
    s.set_energy_right_hand_side(id, 1.);
    s.add_constraint(&[(1, 1.)], 0.);
    assert!(s.solve().is_err());
    let mut m = MixedIntegerLeastSquares::new(1);
    m.add_energy(&[(0, 1.)], 1., 1.);
    assert!(m.solve_iteration().is_err());
    m.add_constraint(&[(0, 1.)]);
    m.finalize_constraints();
    assert!(m.solve_iteration().is_err());
    assert!(!m.converged());
}

#[test]
fn cover_elimination_signed_identification_and_rounding_limit() {
    let mut m = MixedIntegerLeastSquares::new(5);
    m.set_variable_period(0, 1);
    m.set_variable_period(2, 2);
    m.set_variable_period(4, 3);
    m.add_constraint(&[(0, 1.), (0, 1.)]);
    m.add_constraint(&[(0, 1.), (1, 1.), (2, 1.)]);
    m.add_constraint(&[(3, 1.), (1, 1.), (4, -1.)]);
    m.add_energy(&[(2, 1.)], 3.7, 1.);
    m.add_energy(&[(4, 1.)], -4.6, 1.);
    m.finalize_constraints();
    assert_eq!(m.original_integer_variable_count(), 3);
    assert_eq!(m.kernel_size(), 3);
    assert_eq!(m.integer_kernel_variable_count(), 2);
    assert!(!m.converged());
    m.solve_iteration().unwrap();
    let values = |s: &MixedIntegerLeastSquares| (0..5).map(|i| s.value(i)).collect::<Vec<_>>();
    close(&values(&m), &[0., -3.7, 3.7, -0.9, -4.6]);
    assert!(!m.converged());
    m.solve_iteration().unwrap();
    assert!(m.converged());
    close(&values(&m), &[0., -4., 4., -2., -6.]);
}

#[test]
fn manual_passes_and_continuous_convergence() {
    let mut m = MixedIntegerLeastSquares::new(3);
    m.add_energy(&[(2, 1.)], 3., 1.);
    m.clear_energy();
    m.add_energy(&[(0, 1.)], 4., 1.);
    m.add_energy(&[(1, 1.)], 5., 1.);
    for pass in 0..4 {
        m.begin_constraint();
        for i in 0..3 {
            m.add_constraint_coefficient(i, 1.)
        }
        assert!(m.end_constraint());
        m.end_pass(pass);
    }
    m.solve_iteration().unwrap();
    assert!(m.converged());
    close(&[m.value(0), m.value(1), m.value(2)], &[4., 5., -9.]);
}
