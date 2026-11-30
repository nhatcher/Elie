//! Exact linear algebra over ℚ and ℤ for the construction of
//! representations: incremental row spaces with coordinates, and lattice
//! (Hermite normal form) bases.

use crate::integer::Integer;
use crate::rational::Rational;

/// The row space of a growing list of integer vectors, kept in reduced row
/// echelon form over ℚ. Vectors are added one at a time; only independent
/// ones are kept, and any vector of the span can be written in terms of the
/// kept ones.
#[derive(Clone, Debug)]
pub struct RowSpace {
    width: usize,
    /// Reduced rows: (pivot column, row with 1 at the pivot, the row as a
    /// combination of the kept vectors).
    rows: Vec<(usize, Vec<Rational>, Vec<Rational>)>,
}

impl RowSpace {
    /// An empty row space of vectors of length `width`.
    pub fn new(width: usize) -> RowSpace {
        RowSpace { width, rows: Vec::new() }
    }

    /// Number of kept (independent) vectors.
    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    /// Reduce `v` against the current rows: returns the remainder and the
    /// combination of kept vectors that was subtracted.
    fn reduce(&self, v: &[Integer]) -> (Vec<Rational>, Vec<Rational>) {
        assert_eq!(v.len(), self.width, "vector of the wrong length");
        let mut rem: Vec<Rational> = v.iter().map(|x| Rational::from(x.clone())).collect();
        let mut comb = vec![Rational::ZERO; self.rows.len()];
        for (p, row, c) in &self.rows {
            let f = rem[*p].clone();
            if f.is_zero() {
                continue;
            }
            for (x, y) in rem.iter_mut().zip(row) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
            for (x, y) in comb.iter_mut().zip(c) {
                if !y.is_zero() {
                    *x = x.add(&f.mul(y));
                }
            }
        }
        (rem, comb)
    }

    /// Add `v` if it is independent of the kept vectors; returns whether it
    /// was kept.
    pub fn try_add(&mut self, v: &[Integer]) -> bool {
        let (rem, comb) = self.reduce(v);
        let Some(p) = rem.iter().position(|x| !x.is_zero()) else {
            return false;
        };
        let k = self.rows.len();
        // The new row: (v - comb·kept) / rem[p], expressed in kept vectors.
        let piv = rem[p].clone();
        let row: Vec<Rational> = rem.iter().map(|x| x.div(&piv).unwrap()).collect();
        let mut c: Vec<Rational> = comb.iter().map(|x| x.neg().div(&piv).unwrap()).collect();
        c.push(Rational::ONE.div(&piv).unwrap());
        // Keep the form reduced: clear column p in the other rows.
        for (_, r, rc) in &mut self.rows {
            rc.push(Rational::ZERO);
            let f = r[p].clone();
            if f.is_zero() {
                continue;
            }
            for (x, y) in r.iter_mut().zip(&row) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
            for (x, y) in rc.iter_mut().zip(&c) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
        }
        debug_assert_eq!(c.len(), k + 1);
        self.rows.push((p, row, c));
        true
    }

    /// The coefficients `x` with `v = Σ x_k·kept_k`, or `None` if `v` is not
    /// in the span.
    pub fn coords(&self, v: &[Integer]) -> Option<Vec<Rational>> {
        let (rem, comb) = self.reduce(v);
        rem.iter().all(Rational::is_zero).then_some(comb)
    }

    /// Like [`RowSpace::coords`], but the coefficients must be integers.
    pub fn integer_coords(&self, v: &[Integer]) -> Option<Vec<Integer>> {
        self.coords(v)?.iter().map(Rational::to_integer).collect()
    }
}

/// A basis of the lattice spanned by integer vectors (all of the same
/// length), in Hermite normal form: pivots positive, entries above each
/// pivot reduced into `0..pivot`.
pub fn lattice_basis(vectors: &[Vec<Integer>]) -> Vec<Vec<Integer>> {
    let Some(width) = vectors.first().map(Vec::len) else {
        return Vec::new();
    };
    let mut m: Vec<Vec<Integer>> = vectors.iter().filter(|v| v.iter().any(|x| !x.is_zero())).cloned().collect();
    let mut r = 0;
    for col in 0..width {
        loop {
            // The row (from r on) with the smallest non-zero entry in `col`.
            let best = (r..m.len()).filter(|&i| !m[i][col].is_zero()).min_by(|&a, &b| m[a][col].abs().cmp(&m[b][col].abs()));
            let Some(best) = best else { break };
            m.swap(r, best);
            let mut done = true;
            for i in r + 1..m.len() {
                if m[i][col].is_zero() {
                    continue;
                }
                let q = m[i][col].div_trunc(&m[r][col]).unwrap();
                let pivot_row = m[r].clone();
                for (x, y) in m[i].iter_mut().zip(&pivot_row) {
                    *x -= &q * y;
                }
                if !m[i][col].is_zero() {
                    done = false;
                }
            }
            if done {
                if m[r][col].is_negative() {
                    for x in m[r].iter_mut() {
                        *x = -&*x;
                    }
                }
                // Reduce the rows above into 0..pivot.
                for i in 0..r {
                    let q = floor_div(&m[i][col], &m[r][col]);
                    if !q.is_zero() {
                        let pivot_row = m[r].clone();
                        for (x, y) in m[i].iter_mut().zip(&pivot_row) {
                            *x -= &q * y;
                        }
                    }
                }
                r += 1;
                break;
            }
        }
        if r == m.len() {
            break;
        }
    }
    m.truncate(r);
    m
}

fn floor_div(a: &Integer, b: &Integer) -> Integer {
    let q = a.div_trunc(b).unwrap();
    if (&q * b) != *a && (a.is_negative() != b.is_negative()) { q - Integer::ONE } else { q }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: &[i64]) -> Vec<Integer> {
        x.iter().map(|&a| Integer::from(a)).collect()
    }

    #[test]
    fn row_space_coordinates() {
        let mut s = RowSpace::new(3);
        assert!(s.try_add(&v(&[1, 2, 0])));
        assert!(s.try_add(&v(&[0, 2, 2])));
        assert!(!s.try_add(&v(&[1, 4, 2])));
        assert_eq!(s.rank(), 2);
        let c = s.coords(&v(&[2, 3, -1])).unwrap();
        assert_eq!(c, vec![Rational::from(2), Rational::new((-1).into(), 2.into()).unwrap()]);
        assert!(s.integer_coords(&v(&[2, 3, -1])).is_none());
        assert_eq!(s.integer_coords(&v(&[3, 8, 2])).unwrap(), v(&[3, 1]));
        assert!(s.coords(&v(&[0, 0, 1])).is_none());
    }

    #[test]
    fn row_space_many_vectors() {
        // Random-ish independent vectors: coordinates reproduce the vector.
        let vs: Vec<Vec<Integer>> = (0..6).map(|i| v(&[(i * 7 % 5) - 2, i * i - 3, 1 - i, (i * 3) % 4, 2])).collect();
        let mut s = RowSpace::new(5);
        let kept: Vec<Vec<Integer>> = vs.iter().filter(|x| s.try_add(x)).cloned().collect();
        for x in &vs {
            let c = s.coords(x).unwrap();
            for col in 0..5 {
                let mut sum = Rational::ZERO;
                for (k, y) in kept.iter().enumerate() {
                    sum = sum.add(&c[k].mul(&Rational::from(y[col].clone())));
                }
                assert_eq!(sum, Rational::from(x[col].clone()));
            }
        }
    }

    #[test]
    fn hermite_basis() {
        // 2Z ⊕ 3Z spanned redundantly.
        let b = lattice_basis(&[v(&[2, 0]), v(&[0, 3]), v(&[4, 6]), v(&[-2, 3])]);
        assert_eq!(b, vec![v(&[2, 0]), v(&[0, 3])]);
        // (6,4) and (4,6) span a lattice of index 20 in Z^2.
        let b = lattice_basis(&[v(&[6, 4]), v(&[4, 6])]);
        assert_eq!(b, vec![v(&[2, 8]), v(&[0, 10])]);
        // gcd behaviour: 6 and 10 span 2Z.
        assert_eq!(lattice_basis(&[v(&[6]), v(&[10])]), vec![v(&[2])]);
        assert_eq!(lattice_basis(&[v(&[0, 0])]), Vec::<Vec<Integer>>::new());
        assert_eq!(lattice_basis(&[v(&[0, -3]), v(&[0, 5])]), vec![v(&[0, 1])]);
    }
}
