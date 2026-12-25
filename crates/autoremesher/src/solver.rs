//! Sparse constrained least squares. The usual one- and two-variable
//! constraints are affine substitutions; general rows use a saddle-point solve.
use crate::Error;
use faer::{
    Mat,
    prelude::Solve,
    sparse::{SparseColMat, Triplet},
};

mod mixed;
mod ordering;
mod reduced;
use reduced::Ldlt;
#[cfg(test)]
mod tests;
pub(crate) use mixed::MixedIntegerLeastSquares;

type Coeff = (usize, f64);
type Row = Vec<Coeff>;
type Entry = Triplet<usize, usize, f64>;
const RELATIVE_RIDGE: f64 = 1e-10;

#[test]
fn fully_pinned_kernel_keeps_affine_offsets_when_rhs_changes() {
    let mut system = ConstrainedLeastSquares::new(3);
    let id = system.add_energy(&[(0, 1.), (2, -1.)], 10., 1.);
    system.add_constraint(&[(0, 1.), (1, -2.)], 1.);
    system.add_constraint(&[(1, 1.), (2, 1.)], 4.);
    system.add_constraint(&[(2, 1.)], 3.);
    assert_eq!(system.solve().unwrap(), [3., 1., 3.]);
    assert!(system.cache.as_ref().unwrap().factor.is_none());
    system.set_energy_right_hand_side(id, -2.);
    assert_eq!(system.solve().unwrap(), [3., 1., 3.]);
}

struct Equation {
    row: Row,
    rhs: f64,
    weight: f64,
}

#[derive(Clone, Copy)]
struct Affine {
    root: usize,
    scale: f64,
    offset: f64,
}

impl Affine {
    fn fixed(offset: f64) -> Self {
        Self {
            root: 0,
            scale: 0.,
            offset,
        }
    }

    // Iterative path compression also handles long chains from mesh seams.
    fn resolve(links: &mut [Self], i: usize) -> Self {
        let mut x = links[i];
        while x.scale != 0. && links[x.root].root != x.root {
            let next = links[x.root];
            x.offset += x.scale * next.offset;
            x.scale *= next.scale;
            x.root = next.root;
        }
        if x.scale != 0. && links[x.root].scale == 0. {
            x = Self::fixed(x.offset + x.scale * links[x.root].offset);
        }
        links[i] = x;
        x
    }
}

struct Reduced {
    links: Vec<Affine>,
    rows: Vec<(Row, f64)>,
    count: usize,
    factor: Option<Ldlt>,
}

fn add_normal(entries: &mut Vec<Entry>, row: &[Coeff], weight: f64, lower_only: bool) {
    for &(i, a) in row {
        for &(j, b) in row {
            if !lower_only || j <= i {
                entries.push(Entry::new(i, j, weight * a * b))
            }
        }
    }
}

fn regularize(entries: &mut Vec<Entry>, n: usize) {
    let mut diagonal = vec![0.; n];
    for e in entries.iter().filter(|e| e.row == e.col) {
        diagonal[e.row] += e.val;
    }
    let trace: f64 = diagonal.into_iter().sum();
    let ridge = if trace > 0. {
        RELATIVE_RIDGE * (trace / n as f64)
    } else {
        RELATIVE_RIDGE
    };
    entries.extend((0..n).map(|i| Entry::new(i, i, ridge)));
}

pub(crate) struct ConstrainedLeastSquares {
    n: usize,
    energy: Vec<Equation>,
    constraints: Vec<Equation>,
    cache: Option<Reduced>,
}

impl ConstrainedLeastSquares {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            n,
            energy: vec![],
            constraints: vec![],
            cache: None,
        }
    }

    pub(crate) fn add_energy(&mut self, row: &[Coeff], rhs: f64, weight: f64) -> usize {
        if row.is_empty() || weight <= 0. {
            return usize::MAX;
        }
        self.cache = None;
        self.energy.push(Equation {
            row: row.to_vec(),
            rhs,
            weight,
        });
        self.energy.len() - 1
    }

    pub(crate) fn set_energy_right_hand_side(&mut self, index: usize, rhs: f64) {
        if let Some(eq) = self.energy.get_mut(index) {
            eq.rhs = rhs
        }
    }

    pub(crate) fn add_constraint(&mut self, row: &[Coeff], rhs: f64) {
        if !row.is_empty() {
            self.cache = None;
            self.constraints.push(Equation {
                row: row.to_vec(),
                rhs,
                weight: 1.,
            });
        }
    }

    pub(crate) fn clear_constraints(&mut self) {
        if self.constraints.is_empty() {
            return;
        }
        self.cache = None;
        self.constraints.clear();
    }

    fn substitutions(&self) -> Option<(Vec<Affine>, usize)> {
        let mut links: Vec<_> = (0..self.n)
            .map(|root| Affine {
                root,
                scale: 1.,
                offset: 0.,
            })
            .collect();
        let mut terms = Row::new();
        for eq in &self.constraints {
            terms.clear();
            let mut rhs = eq.rhs;
            for &(i, a) in &eq.row {
                let x = Affine::resolve(&mut links, i);
                rhs -= a * x.offset;
                if x.scale == 0. {
                    continue;
                }
                if let Some(t) = terms.iter_mut().find(|t| t.0 == x.root) {
                    t.1 += a * x.scale
                } else {
                    terms.push((x.root, a * x.scale))
                }
            }
            terms.retain(|t| t.1.abs() >= 1e-12);
            match terms.as_slice() {
                [] if rhs.abs() <= 1e-9 * (1. + eq.rhs.abs()) => {}
                &[(i, a)] => links[i] = Affine::fixed(rhs / a),
                &[(i, a), (j, b)] => {
                    links[i] = Affine {
                        root: j,
                        scale: -b / a,
                        offset: rhs / a,
                    };
                }
                _ => return None,
            }
        }
        let mut indices = vec![usize::MAX; self.n];
        let mut count = 0;
        for i in 0..self.n {
            let x = Affine::resolve(&mut links, i);
            if x.scale != 0. && indices[x.root] == usize::MAX {
                indices[x.root] = count;
                count += 1;
            }
        }
        for x in &mut links {
            if x.scale != 0. {
                x.root = indices[x.root]
            }
        }
        Some((links, count))
    }

    fn reduce(&self) -> Option<Reduced> {
        let (links, count) = self.substitutions()?;
        let mut rows = Vec::with_capacity(self.energy.len());
        let mut entries = Vec::new();
        for eq in &self.energy {
            let weight_root = eq.weight.sqrt();
            let mut row = Row::with_capacity(eq.row.len());
            let mut constant = 0.;
            for &(i, a) in &eq.row {
                let x = links[i];
                constant += a * x.offset;
                if x.scale == 0. {
                    continue;
                }
                row.push((x.root, weight_root * a * x.scale))
            }
            row.sort_unstable_by_key(|c| c.0);
            row.dedup_by(|a, b| {
                if a.0 != b.0 {
                    return false;
                }
                b.1 += a.1;
                true
            });
            // Keep explicit zeros for the alternating RHS accumulation.
            add_normal(&mut entries, &row, 1., true);
            rows.push((row, constant));
        }
        let factor = if count == 0 {
            None
        } else {
            regularize(&mut entries, count);
            Some(Ldlt::factor(count, entries)?)
        };
        Some(Reduced {
            links,
            rows,
            count,
            factor,
        })
    }

    fn solve_reduced(&self, cache: &Reduced) -> Option<Vec<f64>> {
        let mut rhs = Mat::<f64>::zeros(cache.count, 1);
        // Match the reference sparse dot product's two independent sums.
        // Reassociation here can tip nearly integral grid crossings.
        let mut sums = vec![([0.; 2], 0usize); cache.count];
        for ((row, constant), eq) in cache.rows.iter().zip(&self.energy) {
            let scaled = eq.weight.sqrt() * (eq.rhs - constant);
            for &(i, a) in row {
                let (pair, slot) = &mut sums[i];
                pair[*slot] += a * scaled;
                *slot ^= 1;
            }
        }
        for (i, ([a, b], _)) in sums.into_iter().enumerate() {
            rhs[(i, 0)] = a + b;
        }
        if let Some(factor) = &cache.factor {
            factor.solve(&mut rhs)?;
        }
        let mut solution = Vec::with_capacity(self.n);
        for x in &cache.links {
            let value = if x.scale == 0. {
                x.offset
            } else {
                x.scale * rhs[(x.root, 0)] + x.offset
            };
            if !value.is_finite() {
                return None;
            }
            solution.push(value);
        }
        Some(solution)
    }

    fn solve_general(&self) -> Option<Vec<f64>> {
        let mut entries = Vec::new();
        let independent = independent_constraints(&self.constraints, self.n);
        let size = self.n + independent.len();
        let mut rhs = Mat::<f64>::zeros(size, 1);
        for eq in &self.energy {
            let row: Row = eq
                .row
                .iter()
                .copied()
                .filter(|c| c.0 < self.n && c.1 != 0.)
                .collect();
            add_normal(&mut entries, &row, eq.weight, false);
            for (i, a) in row {
                rhs[(i, 0)] += eq.weight * a * eq.rhs
            }
        }
        regularize(&mut entries, self.n);
        for (k, eq) in independent.into_iter().enumerate() {
            let j = self.n + k;
            rhs[(j, 0)] = eq.rhs;
            for &(i, a) in &eq.row {
                if i >= self.n || a == 0. {
                    continue;
                }
                entries.push(Entry::new(i, j, a));
                entries.push(Entry::new(j, i, a));
            }
        }
        let matrix =
            SparseColMat::<usize, f64>::try_new_from_triplets(size, size, &entries).ok()?;
        matrix.sp_lu().ok()?.solve_in_place(&mut rhs);
        if !(0..size).all(|i| rhs[(i, 0)].is_finite()) {
            return None;
        }
        let x: Vec<_> = (0..self.n).map(|i| rhs[(i, 0)]).collect();
        Some(x)
    }

    pub(crate) fn solve(&mut self) -> Result<Vec<f64>, Error> {
        if self.n == 0 || self.energy.is_empty() {
            return Err(Error::Stage("Empty least squares system".into()));
        }
        if self.energy.iter().chain(&self.constraints).any(|eq| {
            !eq.rhs.is_finite()
                || !eq.weight.is_finite()
                || eq.row.iter().any(|c| c.0 >= self.n || !c.1.is_finite())
        }) {
            return Err(Error::Stage("Invalid least squares equation".into()));
        }
        if self.cache.is_none() {
            self.cache = self.reduce()
        }
        self.cache
            .as_ref()
            .and_then(|cache| self.solve_reduced(cache))
            .or_else(|| self.solve_general())
            .ok_or_else(|| Error::Stage("Sparse least squares solve failed".into()))
    }
}

// Incremental sparse QR. Apply Givens rotations to the incoming row against
// occupied columns of R. A new pivot identifies an independent original row;
// keep the original coefficients (not the transformed row) in the KKT matrix.
fn independent_constraints(rows: &[Equation], n: usize) -> Vec<&Equation> {
    use std::collections::BTreeMap;
    let mut pivots: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n];
    let mut selected = Vec::new();
    for eq in rows {
        let mut row = BTreeMap::<usize, f64>::new();
        for &(i, a) in &eq.row {
            if i < n {
                *row.entry(i).or_default() += a
            }
        }
        while let Some((i, b)) = row.pop_first() {
            if b.abs() <= 1e-10 {
                continue;
            }
            let pivot = &mut pivots[i];
            if pivot.is_empty() {
                row.insert(i, b);
                *pivot = row;
                selected.push(eq);
                break;
            }
            let a = pivot[&i];
            let norm = a.hypot(b);
            let (c, s) = (a / norm, b / norm);
            pivot.insert(i, norm);
            for &j in row.keys() {
                pivot.entry(j).or_default();
            }
            for (&j, x) in pivot.range_mut(i + 1..) {
                let y = row.entry(j).or_default();
                (*x, *y) = (c * *x + s * *y, c * *y - s * *x);
            }
        }
    }
    selected
}
