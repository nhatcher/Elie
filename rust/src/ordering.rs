//! Monomial orderings, sorting and `unique` (port of `box/sorting.c`).
//!
//! LiE has one global ordering (`cmpfn`, changed with `on lex`, `on deg`,
//! `on height`) that decides how polynomial terms and matrix rows are sorted.
//! Here an [`Order`] is an explicit value. Internally a [`crate::Poly`] is
//! always kept in [`Order::LexDecr`]; other orders are applied on demand.

use crate::matrix::Matrix;
use crate::Entry;
use std::cmp::Ordering;

/// An ordering of exponent vectors. "Decr" orders put the largest vector
/// first, "Incr" orders the smallest.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Order {
    /// Lexicographically decreasing.
    LexDecr,
    /// Lexicographically increasing.
    LexIncr,
    /// By decreasing total degree, ties broken by `LexDecr`.
    DegDecr,
    /// By increasing total degree, ties broken by `LexIncr`.
    DegIncr,
    /// By decreasing height `Σ v[i]*level[i]`, ties broken by `LexDecr`.
    /// The level vector comes from a group (see `Group::level_vector`).
    HeightDecr(Vec<Entry>),
    /// By increasing height, ties broken by `LexIncr`.
    HeightIncr(Vec<Entry>),
}

fn lex(v: &[Entry], w: &[Entry]) -> Ordering {
    v.cmp(w)
}

fn weighted(v: &[Entry], w: &[Entry], f: impl Fn(usize) -> i128) -> Ordering {
    let d: i128 = v.iter().zip(w).enumerate().map(|(i, (&a, &b))| (a as i128 - b as i128) * f(i)).sum();
    d.cmp(&0)
}

impl Order {
    /// Compare two vectors in the natural sense of the order: the result is
    /// `Greater` when `v` must come *before* `w` in a sorted list.
    /// (This is LiE's `cmp_tp` convention, where a positive value means
    /// "goes first".)
    pub fn rank(&self, v: &[Entry], w: &[Entry]) -> Ordering {
        match self {
            Order::LexDecr => lex(v, w),
            Order::LexIncr => lex(w, v),
            Order::DegDecr => weighted(v, w, |_| 1).then_with(|| lex(v, w)),
            Order::DegIncr => weighted(w, v, |_| 1).then_with(|| lex(w, v)),
            Order::HeightDecr(l) => weighted(v, w, |i| l.get(i).copied().unwrap_or(0) as i128).then_with(|| lex(v, w)),
            Order::HeightIncr(l) => weighted(w, v, |i| l.get(i).copied().unwrap_or(0) as i128).then_with(|| lex(w, v)),
        }
    }

    /// A comparator suitable for `sort_by`: `Less` means `v` comes first.
    pub fn sort_cmp(&self, v: &[Entry], w: &[Entry]) -> Ordering {
        self.rank(v, w).reverse()
    }
}

/// Sort the components of a vector in decreasing order (LiE's `sort(v)`).
pub fn sort_vec(v: &[Entry]) -> Vec<Entry> {
    let mut r = v.to_vec();
    r.sort_unstable_by(|a, b| b.cmp(a));
    r
}

/// Sort the rows of a matrix according to `order` (LiE's `sort(m)`).
pub fn sort_rows(m: &Matrix, order: &Order) -> Matrix {
    let mut rows: Vec<&[Entry]> = m.iter_rows().collect();
    rows.sort_by(|a, b| order.sort_cmp(a, b));
    Matrix::from_rows_with_cols(m.cols(), &rows).expect("rows have equal length")
}

/// Sort the rows of a matrix and remove duplicates (LiE's `unique(m)`).
pub fn unique_rows(m: &Matrix, order: &Order) -> Matrix {
    let mut rows: Vec<&[Entry]> = m.iter_rows().collect();
    rows.sort_by(|a, b| order.sort_cmp(a, b));
    rows.dedup();
    Matrix::from_rows_with_cols(m.cols(), &rows).expect("rows have equal length")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orders() {
        let m = Matrix::from_rows(&[[0, 2], [1, 0], [2, 1], [1, 0]]).unwrap();
        assert_eq!(unique_rows(&m, &Order::LexDecr).to_rows(), vec![vec![2, 1], vec![1, 0], vec![0, 2]]);
        assert_eq!(sort_rows(&m, &Order::DegIncr).to_rows(), vec![vec![1, 0], vec![1, 0], vec![0, 2], vec![2, 1]]);
        // A2 level vector is [2,2]: height of [0,2] = 4 > [1,0] = 2.
        let h = Order::HeightDecr(vec![2, 2]);
        assert_eq!(unique_rows(&m, &h).to_rows(), vec![vec![2, 1], vec![0, 2], vec![1, 0]]);
        assert_eq!(sort_vec(&[3, 1, 4, 1, 5]), vec![5, 4, 3, 1, 1]);
    }
}
