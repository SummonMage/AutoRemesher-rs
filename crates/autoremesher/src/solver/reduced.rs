//! Sparse LDLᵀ for reduced systems. The order of both elimination and
//! accumulation matters for the nearly singular systems used by the mesher.
use super::{Entry, ordering};
use faer::Mat;

pub(super) struct Ldlt {
    order: Vec<usize>,
    lower: Vec<Vec<(usize, f64)>>, // columns, implicit unit diagonal
    diagonal: Vec<f64>,
}

impl Ldlt {
    #[cfg(test)]
    pub(super) fn storage(&self) -> *const f64 {
        self.diagonal.as_ptr()
    }
    pub(super) fn factor(n: usize, mut entries: Vec<Entry>) -> Option<Self> {
        // Stable sorting preserves the input order within each sum.
        entries.sort_by_key(|e| (e.col, e.row));
        entries.dedup_by(|next, first| {
            if (next.col, next.row) != (first.col, first.row) {
                return false;
            }
            first.val += next.val;
            true
        });
        // The diagonal sparse addition in the reference drops cancelled
        // coefficients. Keeping them changes AMD degrees and rounding.
        entries.retain(|e| e.val != 0.);
        let mut columns = vec![Vec::new(); n];
        for e in &entries {
            if e.row >= n || e.col > e.row {
                return None;
            }
            if e.row != e.col {
                // Earlier columns supply all smaller neighbors first.
                columns[e.row].push(e.col);
                columns[e.col].push(e.row);
            }
        }
        let order = ordering::amd(&columns);
        drop(columns);
        let mut position = vec![0; n];
        for (i, &original) in order.iter().enumerate() {
            position[original] = i;
        }

        // Like Eigen's symmetric permutation, visit the original lower
        // triangle in column order. Do NOT sort the permuted columns.
        let mut upper = vec![Vec::new(); n];
        for e in entries {
            let (a, b) = (position[e.row], position[e.col]);
            upper[a.max(b)].push((a.min(b), e.val));
        }

        let mut lower = vec![Vec::<(usize, f64)>::new(); n];
        let mut diagonal = Vec::with_capacity(n);
        let mut work = vec![0.0; n];
        let mut visited = vec![n; n];
        let mut reach = Vec::new();
        for (k, column) in upper.into_iter().enumerate() {
            visited[k] = k;
            for (mut i, value) in column {
                work[i] = value;
                // The first subdiagonal row already stored in column i is
                // its elimination parent. If absent, k itself is the parent.
                let start = reach.len();
                while visited[i] != k {
                    visited[i] = k;
                    reach.push(i);
                    let Some(&(parent, _)) = lower[i].first() else {
                        break;
                    };
                    i = parent;
                }
                reach[start..].reverse();
            }

            // Process paths last discovered first, leaves before parents.
            let mut pivot = std::mem::take(&mut work[k]);
            while let Some(i) = reach.pop() {
                let residual = std::mem::take(&mut work[i]);
                let multiplier = residual / diagonal[i];
                for &(j, coefficient) in &lower[i] {
                    work[j] -= coefficient * residual;
                }
                pivot -= multiplier * residual;
                lower[i].push((k, multiplier));
            }
            if pivot == 0.0 || !pivot.is_finite() {
                return None;
            }
            diagonal.push(pivot);
        }
        Some(Self {
            order,
            lower,
            diagonal,
        })
    }

    pub(super) fn solve(&self, rhs: &mut Mat<f64>) -> Option<()> {
        if rhs.nrows() != self.order.len() {
            return None;
        }
        let mut x = vec![0.0; self.order.len()];
        for col in 0..rhs.ncols() {
            for (i, &row) in self.order.iter().enumerate() {
                x[i] = rhs[(row, col)];
            }
            for (i, column) in self.lower.iter().enumerate() {
                let value = x[i];
                if value != 0.0 {
                    for &(j, coefficient) in column {
                        x[j] -= value * coefficient;
                    }
                }
            }
            // Eigen multiplies by the rounded reciprocal, not x / D.
            for (value, &pivot) in x.iter_mut().zip(&self.diagonal) {
                *value *= pivot.recip();
            }
            for (i, column) in self.lower.iter().enumerate().rev() {
                let mut value = x[i];
                for &(j, coefficient) in column {
                    value -= coefficient * x[j];
                }
                if !value.is_finite() {
                    return None;
                }
                x[i] = value;
                rhs[(self.order[i], col)] = value;
            }
        }
        Some(())
    }
}
