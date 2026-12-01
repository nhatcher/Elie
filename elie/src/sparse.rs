//! Sparse integer matrices, used for the matrices of representations
//! (most of their entries are zero).
//!
//! Rows are stored as sorted lists of `(column, value)` with non-zero values.
//! Arithmetic is checked, like everywhere in the library.

use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::matrix::Matrix;
use crate::Entry;
use std::fmt;

/// A sparse `rows × cols` matrix of machine integers.
#[derive(Clone, PartialEq, Eq)]
pub struct SparseMatrix {
    rows: usize,
    cols: usize,
    data: Vec<Vec<(usize, Entry)>>,
}

impl SparseMatrix {
    /// The zero matrix.
    pub fn zero(rows: usize, cols: usize) -> SparseMatrix {
        SparseMatrix { rows, cols, data: vec![Vec::new(); rows] }
    }

    /// The identity matrix.
    pub fn identity(n: usize) -> SparseMatrix {
        SparseMatrix::diagonal(&vec![1; n])
    }

    /// The diagonal matrix with the given diagonal.
    pub fn diagonal(d: &[Entry]) -> SparseMatrix {
        let data = d.iter().enumerate().map(|(i, &x)| if x == 0 { Vec::new() } else { vec![(i, x)] }).collect();
        SparseMatrix { rows: d.len(), cols: d.len(), data }
    }

    /// Build from `(row, column, value)` triples; repeated positions are added.
    pub fn from_triples(rows: usize, cols: usize, triples: impl IntoIterator<Item = (usize, usize, Entry)>) -> Result<SparseMatrix> {
        let mut m = SparseMatrix::zero(rows, cols);
        for (i, j, x) in triples {
            if i >= rows || j >= cols {
                return invalid(format!("Position ({i},{j}) outside a {rows}x{cols} matrix."));
            }
            m.add_at(i, j, x)?;
        }
        Ok(m)
    }

    /// Convert a dense matrix.
    pub fn from_dense(m: &Matrix) -> SparseMatrix {
        let data = m.iter_rows().map(|r| r.iter().enumerate().filter(|(_, x)| **x != 0).map(|(j, &x)| (j, x)).collect()).collect();
        SparseMatrix { rows: m.rows(), cols: m.cols(), data }
    }

    /// Convert to a dense matrix.
    pub fn to_dense(&self) -> Matrix {
        let mut m = Matrix::zero(self.rows, self.cols);
        for (i, row) in self.data.iter().enumerate() {
            for &(j, x) in row {
                m.set(i, j, x);
            }
        }
        m
    }

    /// Number of rows.
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Number of columns.
    pub fn cols(&self) -> usize {
        self.cols
    }

    /// Number of non-zero entries.
    pub fn nnz(&self) -> usize {
        self.data.iter().map(Vec::len).sum()
    }

    /// Whether every entry is zero.
    pub fn is_zero(&self) -> bool {
        self.data.iter().all(Vec::is_empty)
    }

    /// The non-zero entries of row `i`, by increasing column.
    pub fn row(&self, i: usize) -> &[(usize, Entry)] {
        &self.data[i]
    }

    /// All non-zero entries as `(row, column, value)`, row by row.
    pub fn triples(&self) -> impl Iterator<Item = (usize, usize, Entry)> + '_ {
        self.data.iter().enumerate().flat_map(|(i, r)| r.iter().map(move |&(j, x)| (i, j, x)))
    }

    /// The entry at `(i, j)`.
    pub fn get(&self, i: usize, j: usize) -> Entry {
        match self.data[i].binary_search_by_key(&j, |e| e.0) {
            Ok(k) => self.data[i][k].1,
            Err(_) => 0,
        }
    }

    /// Add `x` to the entry at `(i, j)`.
    pub fn add_at(&mut self, i: usize, j: usize, x: Entry) -> Result<()> {
        if x == 0 {
            return Ok(());
        }
        let row = &mut self.data[i];
        match row.binary_search_by_key(&j, |e| e.0) {
            Ok(k) => {
                let v = entry::add(row[k].1, x)?;
                if v == 0 {
                    row.remove(k);
                } else {
                    row[k].1 = v;
                }
            }
            Err(k) => row.insert(k, (j, x)),
        }
        Ok(())
    }

    /// The diagonal, if the matrix is square and has no other entries.
    pub fn as_diagonal(&self) -> Option<Vec<Entry>> {
        if self.rows != self.cols {
            return None;
        }
        let mut d = vec![0; self.rows];
        for (i, j, x) in self.triples() {
            if i != j {
                return None;
            }
            d[i] = x;
        }
        Some(d)
    }

    /// The transpose.
    pub fn transpose(&self) -> SparseMatrix {
        let mut data = vec![Vec::new(); self.cols];
        for (i, j, x) in self.triples() {
            data[j].push((i, x));
        }
        SparseMatrix { rows: self.cols, cols: self.rows, data }
    }

    fn check_same_shape(&self, other: &SparseMatrix) -> Result<()> {
        check_len(self.rows, other.rows)?;
        check_len(self.cols, other.cols)
    }

    /// `a·self + b·other`, entrywise.
    fn combine(&self, a: Entry, other: &SparseMatrix, b: Entry) -> Result<SparseMatrix> {
        self.check_same_shape(other)?;
        let mut data = Vec::with_capacity(self.rows);
        for (r1, r2) in self.data.iter().zip(&other.data) {
            let mut row = Vec::with_capacity(r1.len() + r2.len());
            let (mut p, mut q) = (0, 0);
            while p < r1.len() || q < r2.len() {
                let (j, x) = if q == r2.len() || (p < r1.len() && r1[p].0 < r2[q].0) {
                    p += 1;
                    (r1[p - 1].0, entry::mul(a, r1[p - 1].1)?)
                } else if p == r1.len() || r2[q].0 < r1[p].0 {
                    q += 1;
                    (r2[q - 1].0, entry::mul(b, r2[q - 1].1)?)
                } else {
                    p += 1;
                    q += 1;
                    (r1[p - 1].0, entry::add(entry::mul(a, r1[p - 1].1)?, entry::mul(b, r2[q - 1].1)?)?)
                };
                if x != 0 {
                    row.push((j, x));
                }
            }
            data.push(row);
        }
        Ok(SparseMatrix { rows: self.rows, cols: self.cols, data })
    }

    /// `self + other`.
    pub fn add(&self, other: &SparseMatrix) -> Result<SparseMatrix> {
        self.combine(1, other, 1)
    }

    /// `self - other`.
    pub fn sub(&self, other: &SparseMatrix) -> Result<SparseMatrix> {
        self.combine(1, other, -1)
    }

    /// `f · self`.
    pub fn scale(&self, f: Entry) -> Result<SparseMatrix> {
        if f == 0 {
            return Ok(SparseMatrix::zero(self.rows, self.cols));
        }
        let data = self.data.iter().map(|r| r.iter().map(|&(j, x)| Ok((j, entry::mul(f, x)?))).collect::<Result<Vec<_>>>()).collect::<Result<_>>()?;
        Ok(SparseMatrix { rows: self.rows, cols: self.cols, data })
    }

    /// `self / d`, which must be exact.
    pub fn div_exact(&self, d: Entry) -> Result<SparseMatrix> {
        if d == 0 {
            return Err(LieError::DivisionByZero);
        }
        let data = self
            .data
            .iter()
            .map(|r| {
                r.iter()
                    .map(|&(j, x)| if x % d == 0 { Ok((j, x / d)) } else { invalid(format!("Entry {x} is not divisible by {d}.")) })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<_>>()?;
        Ok(SparseMatrix { rows: self.rows, cols: self.cols, data })
    }

    /// The matrix product `self · other`.
    pub fn mul(&self, other: &SparseMatrix) -> Result<SparseMatrix> {
        check_len(self.cols, other.rows)?;
        let mut acc = vec![0 as Entry; other.cols];
        let mut touched: Vec<usize> = Vec::new();
        let mut data = Vec::with_capacity(self.rows);
        for r in &self.data {
            for &(k, x) in r {
                for &(j, y) in &other.data[k] {
                    if acc[j] == 0 {
                        touched.push(j);
                    }
                    // A column that cancels to zero and becomes non-zero
                    // again is pushed twice; duplicates are removed below.
                    acc[j] = entry::add(acc[j], entry::mul(x, y)?)?;
                }
            }
            touched.sort_unstable();
            touched.dedup();
            let row: Vec<(usize, Entry)> = touched.iter().filter(|&&j| acc[j] != 0).map(|&j| (j, acc[j])).collect();
            for &j in &touched {
                acc[j] = 0;
            }
            touched.clear();
            data.push(row);
        }
        Ok(SparseMatrix { rows: self.rows, cols: other.cols, data })
    }

    /// The commutator `self·other - other·self`.
    pub fn commutator(&self, other: &SparseMatrix) -> Result<SparseMatrix> {
        self.mul(other)?.sub(&other.mul(self)?)
    }

    /// `self · v` for a column vector `v`.
    pub fn mul_vec(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        check_len(self.cols, v.len())?;
        self.data.iter().map(|r| r.iter().try_fold(0, |a, &(j, x)| entry::add(a, entry::mul(x, v[j])?))).collect()
    }

    /// The Kronecker product `self ⊗ other`: the entry at
    /// `(i·r' + k, j·c' + l)` is `self[i][j] · other[k][l]`, where `other`
    /// is `r' × c'`.
    pub fn kron(&self, other: &SparseMatrix) -> Result<SparseMatrix> {
        let rows = self.rows.checked_mul(other.rows).ok_or(LieError::Overflow)?;
        let cols = self.cols.checked_mul(other.cols).ok_or(LieError::Overflow)?;
        let mut data = vec![Vec::new(); rows];
        for (i, a) in self.data.iter().enumerate() {
            for (k, b) in other.data.iter().enumerate() {
                let row = &mut data[i * other.rows + k];
                for &(j, x) in a {
                    for &(l, y) in b {
                        row.push((j * other.cols + l, entry::mul(x, y)?));
                    }
                }
            }
        }
        Ok(SparseMatrix { rows, cols, data })
    }

    /// The trace.
    pub fn trace(&self) -> Result<Entry> {
        (0..self.rows.min(self.cols)).try_fold(0, |a, i| entry::add(a, self.get(i, i)))
    }
}

impl fmt::Debug for SparseMatrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_dense())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense(rows: &[&[Entry]]) -> SparseMatrix {
        SparseMatrix::from_dense(&Matrix::from_rows(rows).unwrap())
    }

    #[test]
    fn matches_dense_arithmetic() {
        let a = dense(&[&[1, 0, 2], &[0, 0, 0], &[-1, 3, 0]]);
        let b = dense(&[&[0, 1, 0], &[2, 0, -2], &[1, 1, 1]]);
        let (da, db) = (a.to_dense(), b.to_dense());
        assert_eq!(a.mul(&b).unwrap().to_dense(), da.mul(&db).unwrap());
        assert_eq!(a.add(&b).unwrap().to_dense(), da.add(&db).unwrap());
        assert_eq!(a.sub(&b).unwrap().to_dense(), da.sub(&db).unwrap());
        assert_eq!(a.scale(3).unwrap().to_dense(), da.scale(3).unwrap());
        assert_eq!(a.transpose().to_dense(), da.transpose());
        assert_eq!(a.mul_vec(&[1, 2, 3]).unwrap(), da.mul_vec(&[1, 2, 3]).unwrap());
        assert_eq!(a.trace().unwrap(), 1);
        assert_eq!(a.nnz(), 4);
        assert_eq!(a.get(2, 1), 3);
    }

    #[test]
    fn cancellation_and_commutators() {
        // [E12, E21] = E11 - E22 in gl(2)
        let e = dense(&[&[0, 1], &[0, 0]]);
        let f = dense(&[&[0, 0], &[1, 0]]);
        let h = e.commutator(&f).unwrap();
        assert_eq!(h.as_diagonal(), Some(vec![1, -1]));
        assert!(e.mul(&e).unwrap().is_zero());
        assert!(e.sub(&e).unwrap().is_zero());
        // products that cancel leave no stored zeros
        let a = dense(&[&[1, 1]]);
        let b = dense(&[&[1], &[-1]]);
        let p = a.mul(&b).unwrap();
        assert!(p.is_zero() && p.nnz() == 0);
        assert_eq!(dense(&[&[4, 0], &[0, -6]]).div_exact(2).unwrap().as_diagonal(), Some(vec![2, -3]));
        assert!(dense(&[&[3]]).div_exact(2).is_err());
        let t = SparseMatrix::from_triples(2, 2, [(0, 1, 2), (0, 1, -2), (1, 0, 5)]).unwrap();
        assert_eq!(t.nnz(), 1);
        assert!(SparseMatrix::from_triples(1, 1, [(1, 0, 1)]).is_err());
    }

    #[test]
    fn kronecker_product() {
        let a = dense(&[&[1, 2], &[0, -1]]);
        let b = dense(&[&[0, 3, 1]]);
        let k = a.kron(&b).unwrap();
        assert_eq!(k.to_dense(), Matrix::from_rows(&[[0, 3, 1, 0, 6, 2], [0, 0, 0, 0, -3, -1]]).unwrap());
        // (A ⊗ B)(C ⊗ D) = AC ⊗ BD
        let c = dense(&[&[2, 0], &[1, 1]]);
        let d = dense(&[&[1], &[0], &[-2]]);
        assert_eq!(k.mul(&c.kron(&d).unwrap()).unwrap(), a.mul(&c).unwrap().kron(&b.mul(&d).unwrap()).unwrap());
    }

    #[test]
    fn overflow_is_reported() {
        let a = SparseMatrix::diagonal(&[Entry::MAX]);
        assert!(a.add(&a).is_err());
        assert!(a.mul(&a).is_err());
    }
}
