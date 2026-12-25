//! Cover constraints are homogeneous. Eliminate zero coordinates, then signed
//! identifications, then general rows before rounding in kernel coordinates.
use super::{Coeff, ConstrainedLeastSquares, Equation, Error, Row};

const DROP: f64 = 1e-10;

fn normalize(row: &mut Row) {
    row.sort_unstable_by_key(|c| c.0);
    row.dedup_by(|a, b| {
        if a.0 != b.0 {
            return false;
        }
        b.1 += a.1;
        true
    });
    row.retain(|c| c.1.abs() >= DROP || !c.1.is_finite());
}

#[derive(Default)]
struct Scatter {
    values: Vec<f64>,
    touched: Vec<usize>,
}

impl Scatter {
    fn multiply(&mut self, row: &[Coeff], matrix: &[Row]) -> Row {
        self.values.resize(matrix.len(), 0.);
        for &(i, a) in row {
            for &(j, b) in &matrix[i] {
                if self.values[j] == 0. {
                    self.touched.push(j)
                }
                self.values[j] += a * b;
            }
        }
        self.touched.sort_unstable();
        let mut out = Vec::with_capacity(self.touched.len());
        for i in self.touched.drain(..) {
            let v = std::mem::take(&mut self.values[i]);
            if v.abs() > DROP || !v.is_finite() {
                out.push((i, v))
            }
        }
        out
    }
}

// Merge two sorted sparse rows. Small new entries and near-cancellations
// deliberately have different thresholds in the reference solver.
fn axpy(row: &mut Row, source: &[Coeff], factor: f64, scratch: &mut Row) {
    if factor == 0. || source.is_empty() {
        return;
    }
    scratch.clear();
    scratch.reserve(row.len() + source.len());
    let mut old = row.iter().copied().peekable();
    for &(j, a) in source {
        while let Some(c) = old.next_if(|c| c.0 < j) {
            scratch.push(c)
        }
        let delta = a * factor;
        if delta.abs() < 1e-14 {
            continue;
        }
        if let Some((_, previous)) = old.next_if(|c| c.0 == j) {
            let sum = previous + delta;
            if sum.abs() < DROP {
                continue;
            }
            scratch.push((j, sum));
        } else {
            scratch.push((j, delta));
        }
    }
    scratch.extend(old);
    std::mem::swap(row, scratch);
}

#[derive(Default)]
pub(crate) struct MixedIntegerLeastSquares {
    pass: usize,
    period: Vec<i32>,
    #[cfg(test)]
    initial_period: Vec<i32>,
    constraints: Vec<Row>,
    #[cfg(test)]
    pending: Row,
    energy: Vec<Equation>,
    m0: Vec<Option<usize>>,
    m1: Row,
    m2: Vec<Row>,
    transpose: Vec<Row>,
    scratch: Row,
    scatter: Scatter,
    kernel: Vec<Row>,
    system: Option<ConstrainedLeastSquares>,
    values: Vec<f64>,
    fixed: Vec<bool>,
    failed: bool,
}

impl MixedIntegerLeastSquares {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            period: vec![0; n],
            #[cfg(test)]
            initial_period: vec![0; n],
            m0: (0..n).map(Some).collect(),
            ..Self::default()
        }
    }

    pub(crate) fn set_variable_period(&mut self, i: usize, p: i32) {
        if i < self.period.len() {
            self.period[i] = p.max(0);
            #[cfg(test)]
            {
                self.initial_period[i] = self.period[i];
            }
        }
    }

    fn row(&mut self, coeffs: &[Coeff]) -> Row {
        let mut row: Row = coeffs
            .iter()
            .copied()
            .filter(|&(i, a)| i < self.m0.len() && a != 0.)
            .collect();
        normalize(&mut row);
        self.failed |= row.iter().any(|c| !c.1.is_finite());
        row
    }

    pub(crate) fn add_constraint(&mut self, coeffs: &[Coeff]) {
        let row = self.row(coeffs);
        if !row.is_empty() {
            self.constraints.push(row)
        }
    }

    pub(crate) fn add_energy(&mut self, coeffs: &[Coeff], rhs: f64, weight: f64) {
        if weight <= 0. {
            return;
        }
        let row = self.row(coeffs);
        if !row.is_empty() {
            self.energy.push(Equation { row, rhs, weight })
        }
    }

    #[cfg(test)]
    pub(crate) fn clear_energy(&mut self) {
        self.energy.clear()
    }

    pub(crate) fn finalize_constraints(&mut self) {
        if self.pass != 0 {
            return;
        }
        let rows = std::mem::take(&mut self.constraints);
        for pass in 0..4 {
            for row in &rows {
                if (pass == 0 && row.len() != 1) || (pass == 1 && row.len() == 1) {
                    continue;
                }
                self.process(row);
            }
            self.end_pass(pass);
        }
    }

    #[cfg(test)]
    pub(crate) fn begin_constraint(&mut self) {
        self.pending.clear()
    }

    #[cfg(test)]
    pub(crate) fn add_constraint_coefficient(&mut self, i: usize, a: f64) {
        if i < self.m0.len() && a != 0. {
            self.pending.push((i, a))
        }
    }

    #[cfg(test)]
    pub(crate) fn end_constraint(&mut self) -> bool {
        let mut row = std::mem::take(&mut self.pending);
        normalize(&mut row);
        self.failed |= row.iter().any(|c| !c.1.is_finite());
        let ok = self.process(&row);
        self.pending = row;
        ok
    }

    fn root(&self, (mut i, mut a): Coeff) -> Coeff {
        while self.m1[i].0 != i {
            a *= self.m1[i].1;
            i = self.m1[i].0;
        }
        (i, a)
    }

    fn process(&mut self, row: &[Coeff]) -> bool {
        if self.pass == 0 {
            if let &[(i, _)] = row {
                self.m0[i] = None
            }
            return true;
        }
        let mut grouped: Row = row
            .iter()
            .filter_map(|&(i, a)| {
                let (j, b) = self.m1[self.m0[i]?];
                Some((j, a * b))
            })
            .collect();
        normalize(&mut grouped);
        if self.pass == 1 {
            if let &[(i, a), (j, b)] = grouped.as_slice()
                && (a.abs() - 1.).abs() < DROP
                && (b.abs() - 1.).abs() < DROP
            {
                let (i, x) = self.root((i, 1.));
                let (j, y) = self.root((j, -a / b));
                if i != j {
                    if self.period[i] < self.period[j] {
                        self.m1[i] = (j, x * y)
                    } else {
                        self.m1[j] = (i, x * y)
                    }
                }
            }
            return true;
        }
        let mut reduced = self.scatter.multiply(&grouped, &self.m2);
        if reduced.is_empty() {
            return true;
        }
        if self.pass != 2 {
            return false;
        }
        // Prefer eliminating a continuous variable. Retain the zeroed column
        // in the indexing, as it still contributes to the kernel statistics.
        let cost = |&(i, a): &Coeff| f64::from(self.period[i]) * a.abs();
        let &(pivot, scale) = reduced
            .iter()
            .min_by(|a, b| cost(a).total_cmp(&cost(b)))
            .unwrap();
        for (_, a) in &mut reduced {
            *a = -*a / scale
        }
        let column = self.transpose[pivot].clone();
        for &(i, a) in &reduced {
            axpy(&mut self.transpose[i], &column, a, &mut self.scratch)
        }
        for (i, a) in column {
            axpy(&mut self.m2[i], &reduced, a, &mut self.scratch)
        }
        true
    }

    pub(crate) fn end_pass(&mut self, pass: usize) {
        if self.pass != pass {
            return;
        }
        match pass {
            0 => {
                for (i, slot) in self.m0.iter_mut().enumerate() {
                    if slot.is_some() {
                        let n = self.m1.len();
                        self.period[n] = self.period[i];
                        *slot = Some(n);
                        self.m1.push((n, 1.));
                    }
                }
                self.period.truncate(self.m1.len());
            }
            1 => {
                let mut groups = vec![0; self.m1.len()];
                let mut periods = Vec::new();
                for (i, group) in groups.iter_mut().enumerate() {
                    if self.m1[i].0 == i {
                        *group = periods.len();
                        periods.push(self.period[i]);
                        self.m2.push(vec![(*group, 1.)]);
                    } else {
                        self.m1[i] = self.root(self.m1[i])
                    }
                }
                for (i, _) in &mut self.m1 {
                    *i = groups[*i]
                }
                self.period = periods;
                self.transpose = self.m2.clone();
            }
            2 => {
                self.transpose = Vec::new();
                self.kernel = self
                    .m0
                    .iter()
                    .map(|slot| {
                        let Some(i) = slot else { return vec![] };
                        let (j, a) = self.m1[*i];
                        self.m2[j]
                            .iter()
                            .map(|&(k, b)| (k, a * b))
                            .filter(|c| c.1.abs() > DROP || !c.1.is_finite())
                            .collect()
                    })
                    .collect();
                let mut system = ConstrainedLeastSquares::new(self.period.len());
                for mut eq in std::mem::take(&mut self.energy) {
                    eq.row = self.scatter.multiply(&eq.row, &self.kernel);
                    if !eq.row.is_empty() {
                        system.energy.push(eq)
                    }
                }
                self.system = Some(system);
            }
            _ => {}
        }
        self.pass += 1;
    }

    pub(crate) fn solve_iteration(&mut self) -> Result<(), Error> {
        if self.failed || self.kernel_size() == 0 {
            return Err(Error::Stage("Invalid or empty cover kernel".into()));
        }
        let system = self.system.as_mut().unwrap();
        system.clear_constraints();
        if self.values.is_empty() {
            self.fixed = vec![false; self.period.len()];
        } else {
            // Upstream's threshold is max(first distance + .001, 1).
            // Every finite distance to the nearest integer is at most .5.
            for (i, &p) in self.period.iter().enumerate() {
                if p > 0 {
                    let p = f64::from(p);
                    self.fixed[i] = true;
                    system.add_constraint(&[(i, 1.)], p * (self.values[i] / p).round());
                }
            }
        }
        self.values = system.solve()?;
        Ok(())
    }

    pub(crate) fn converged(&self) -> bool {
        !self.values.is_empty()
            && self
                .period
                .iter()
                .zip(&self.fixed)
                .all(|(&p, &fixed)| p == 0 || fixed)
    }

    pub(crate) fn value(&self, i: usize) -> f64 {
        self.kernel
            .get(i)
            .into_iter()
            .flatten()
            .filter_map(|&(j, a)| self.values.get(j).map(|v| a * v))
            .sum()
    }

    pub(crate) fn kernel_size(&self) -> usize {
        if self.pass < 3 { 0 } else { self.period.len() }
    }
    #[cfg(test)]
    pub(crate) fn integer_kernel_variable_count(&self) -> usize {
        self.period[..self.kernel_size()]
            .iter()
            .filter(|&&p| p > 0)
            .count()
    }
    #[cfg(test)]
    pub(crate) fn original_integer_variable_count(&self) -> usize {
        self.initial_period.iter().filter(|&&p| p > 0).count()
    }
}

#[test]
fn sparse_update_preserves_small_new_entries_but_drops_cancellations() {
    let mut row = vec![(1, 2.), (3, -1.), (5, 3.)];
    let source = [(0, 1e-12), (1, -2. + 1e-12), (3, 1e-15), (4, 1.)];
    axpy(&mut row, &source, 1., &mut Vec::new());
    assert_eq!(row, [(0, 1e-12), (3, -1.), (4, 1.), (5, 3.)]);
}
