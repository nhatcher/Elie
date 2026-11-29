//! Integer matrices (port of `box/matrix.c` and the matrix built-ins of
//! `static/static1.c`, `static/static2.c`).
//!
//! A [`Matrix`] is stored row-major. LiE uses matrices both as linear maps
//! (Cartan matrices, restriction matrices) and as lists of vectors (roots,
//! orbits, weights), so rows are the primary access path.

use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::integer::Integer;
use crate::Entry;
use std::fmt;

/// A dense matrix of machine integers, row-major.
#[derive(Clone, PartialEq, Eq, Hash, Default)]
pub struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<Entry>,
}

impl Matrix {
    /// The `rows`×`cols` zero matrix (LiE's `null(r,c)`).
    pub fn zero(rows: usize, cols: usize) -> Matrix {
        Matrix { rows, cols, data: vec![0; rows * cols] }
    }

    /// The `rows`×`cols` matrix with all entries 1 (LiE's `all_one(r,c)`).
    pub fn all_one(rows: usize, cols: usize) -> Matrix {
        Matrix { rows, cols, data: vec![1; rows * cols] }
    }

    /// The `n`×`n` identity matrix (LiE's `id(n)`).
    pub fn identity(n: usize) -> Matrix {
        let mut m = Matrix::zero(n, n);
        for i in 0..n {
            m.data[i * n + i] = 1;
        }
        m
    }

    /// Build from a flat row-major buffer.
    pub fn from_flat(rows: usize, cols: usize, data: Vec<Entry>) -> Result<Matrix> {
        check_len(rows * cols, data.len())?;
        Ok(Matrix { rows, cols, data })
    }

    /// Build from rows, which must all have length `cols`. The column count is
    /// explicit so that matrices with zero rows keep their width.
    pub fn from_rows_with_cols<R: AsRef<[Entry]>>(cols: usize, rows: &[R]) -> Result<Matrix> {
        let mut data = Vec::with_capacity(rows.len() * cols);
        for r in rows {
            let r = r.as_ref();
            if r.len() != cols {
                return invalid("Matrix: Rows of unequal length.");
            }
            data.extend_from_slice(r);
        }
        Ok(Matrix { rows: rows.len(), cols, data })
    }

    /// Build from a non-empty list of rows of equal length.
    pub fn from_rows<R: AsRef<[Entry]>>(rows: &[R]) -> Result<Matrix> {
        let cols = rows.first().map_or(0, |r| r.as_ref().len());
        Matrix::from_rows_with_cols(cols, rows)
    }

    /// Cut a vector into rows of length `cols` (LiE's `mat_vec(v,n)`).
    pub fn from_vec_rows(v: &[Entry], cols: usize) -> Result<Matrix> {
        if cols == 0 {
            return invalid("Number of columns should be positive.");
        }
        if !v.len().is_multiple_of(cols) {
            return invalid("Number of columns should divide size of vector.");
        }
        Ok(Matrix { rows: v.len() / cols, cols, data: v.to_vec() })
    }

    /// Number of rows (LiE's `n_rows`).
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Number of columns (LiE's `n_cols`).
    pub fn cols(&self) -> usize {
        self.cols
    }

    /// Whether the matrix has no rows.
    pub fn is_empty(&self) -> bool {
        self.rows == 0
    }

    /// Row `i`.
    pub fn row(&self, i: usize) -> &[Entry] {
        &self.data[i * self.cols..(i + 1) * self.cols]
    }

    /// Mutable row `i`.
    pub fn row_mut(&mut self, i: usize) -> &mut [Entry] {
        &mut self.data[i * self.cols..(i + 1) * self.cols]
    }

    /// Entry at row `i`, column `j`.
    pub fn get(&self, i: usize, j: usize) -> Entry {
        self.data[i * self.cols + j]
    }

    /// Set the entry at row `i`, column `j`.
    pub fn set(&mut self, i: usize, j: usize, v: Entry) {
        self.data[i * self.cols + j] = v;
    }

    /// Iterator over the rows.
    pub fn iter_rows(&self) -> impl ExactSizeIterator<Item = &[Entry]> + '_ {
        (0..self.rows).map(move |i| self.row(i))
    }

    /// The rows as owned vectors.
    pub fn to_rows(&self) -> Vec<Vec<Entry>> {
        self.iter_rows().map(|r| r.to_vec()).collect()
    }

    /// The flat row-major data (LiE's `vec_mat`).
    pub fn as_flat(&self) -> &[Entry] {
        &self.data
    }

    /// Consume into the flat row-major data.
    pub fn into_flat(self) -> Vec<Entry> {
        self.data
    }

    /// Append a row (LiE's `m+v`).
    pub fn push_row(&mut self, row: &[Entry]) -> Result<()> {
        if row.len() != self.cols {
            return invalid("Number of vector components unequal number of columns.");
        }
        self.data.extend_from_slice(row);
        self.rows += 1;
        Ok(())
    }

    /// Remove row `i` (LiE's `m-i`, 0-based here).
    pub fn remove_row(&mut self, i: usize) -> Result<Vec<Entry>> {
        if i >= self.rows {
            return invalid(format!("Index {} out of range.", i + 1));
        }
        let r: Vec<Entry> = self.data.drain(i * self.cols..(i + 1) * self.cols).collect();
        self.rows -= 1;
        Ok(r)
    }

    /// Swap rows `i` and `j`.
    pub fn swap_rows(&mut self, i: usize, j: usize) {
        if i != j {
            for k in 0..self.cols {
                self.data.swap(i * self.cols + k, j * self.cols + k);
            }
        }
    }

    /// Keep only the first `n` rows.
    pub fn truncate_rows(&mut self, n: usize) {
        if n < self.rows {
            self.rows = n;
            self.data.truncate(n * self.cols);
        }
    }

    /// Transpose.
    pub fn transpose(&self) -> Matrix {
        let mut t = Matrix::zero(self.cols, self.rows);
        for i in 0..self.rows {
            for j in 0..self.cols {
                t.data[j * self.rows + i] = self.data[i * self.cols + j];
            }
        }
        t
    }

    /// Matrix product `self * other`.
    pub fn mul(&self, other: &Matrix) -> Result<Matrix> {
        if self.cols != other.rows {
            return invalid("Number columns arg1 unequal number of rows arg2.");
        }
        let mut m = Matrix::zero(self.rows, other.cols);
        for i in 0..self.rows {
            let a = self.row(i);
            let out = &mut m.data[i * other.cols..(i + 1) * other.cols];
            for (j, &aij) in a.iter().enumerate() {
                if aij != 0 {
                    entry::add_scaled_to(out, aij, other.row(j))?;
                }
            }
        }
        Ok(m)
    }

    /// Matrix times column vector, `M v` (LiE's `m*v`).
    pub fn mul_vec(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        if self.cols != v.len() {
            return invalid("Number columns arg1 unequal number of components arg2.");
        }
        self.iter_rows().map(|r| entry::inner(r, v)).collect()
    }

    /// Row vector times matrix, `v M` (LiE's `v*m`).
    pub fn vec_mul(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        if self.rows != v.len() {
            return invalid("Number rows arg2 unequal number of components arg1.");
        }
        let mut out = vec![0; self.cols];
        for (i, &vi) in v.iter().enumerate() {
            if vi != 0 {
                entry::add_scaled_to(&mut out, vi, self.row(i))?;
            }
        }
        Ok(out)
    }

    /// Like [`Matrix::vec_mul`] writing into a provided buffer (hot loops).
    pub fn vec_mul_into(&self, v: &[Entry], out: &mut [Entry]) -> Result<()> {
        check_len(self.rows, v.len())?;
        check_len(self.cols, out.len())?;
        out.iter_mut().for_each(|x| *x = 0);
        for (i, &vi) in v.iter().enumerate() {
            if vi != 0 {
                entry::add_scaled_to(out, vi, self.row(i))?;
            }
        }
        Ok(())
    }

    fn zip_with(&self, other: &Matrix, f: impl Fn(Entry, Entry) -> Result<Entry>) -> Result<Matrix> {
        if self.rows != other.rows || self.cols != other.cols {
            return invalid("Matrices of unequal size.");
        }
        let data = self.data.iter().zip(&other.data).map(|(&a, &b)| f(a, b)).collect::<Result<_>>()?;
        Ok(Matrix { rows: self.rows, cols: self.cols, data })
    }

    fn map(&self, f: impl Fn(Entry) -> Result<Entry>) -> Result<Matrix> {
        let data = self.data.iter().map(|&a| f(a)).collect::<Result<_>>()?;
        Ok(Matrix { rows: self.rows, cols: self.cols, data })
    }

    /// Sum of two matrices of equal size.
    pub fn add(&self, other: &Matrix) -> Result<Matrix> {
        self.zip_with(other, entry::add)
    }

    /// Difference of two matrices of equal size.
    pub fn sub(&self, other: &Matrix) -> Result<Matrix> {
        self.zip_with(other, entry::sub)
    }

    /// `-M`.
    pub fn neg(&self) -> Result<Matrix> {
        self.map(entry::neg)
    }

    /// `f * M`.
    pub fn scale(&self, f: Entry) -> Result<Matrix> {
        self.map(|a| entry::mul(f, a))
    }

    /// `M / d`, entry-wise truncating division.
    pub fn div_entry(&self, d: Entry) -> Result<Matrix> {
        self.map(|a| entry::div(a, d))
    }

    /// `M % n`, entry-wise LiE `mod`.
    pub fn mod_entry(&self, n: Entry) -> Result<Matrix> {
        self.map(|a| entry::modulo(a, n))
    }

    /// `self` raised to a non-negative power (LiE's `m^n`).
    pub fn pow(&self, exp: &Integer) -> Result<Matrix> {
        if self.rows != self.cols {
            return invalid("Number of columns unequal number of rows.");
        }
        if exp.is_negative() {
            return invalid("Matrix raised to negative power.");
        }
        let mut e = exp.to_i64().ok_or(LieError::Overflow)? as u64;
        let mut result = Matrix::identity(self.rows);
        let mut base = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                result = result.mul(&base)?;
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base)?;
            }
        }
        Ok(result)
    }

    /// Block diagonal matrix `[[a,0],[0,b]]` (LiE's `block_mat`).
    pub fn block_diag(a: &Matrix, b: &Matrix) -> Matrix {
        let mut c = Matrix::zero(a.rows + b.rows, a.cols + b.cols);
        for i in 0..a.rows {
            c.row_mut(i)[..a.cols].copy_from_slice(a.row(i));
        }
        for i in 0..b.rows {
            c.row_mut(a.rows + i)[a.cols..].copy_from_slice(b.row(i));
        }
        c
    }

    /// Vertical concatenation (LiE's `a^b` on matrices).
    pub fn append_rows(&self, other: &Matrix) -> Result<Matrix> {
        if self.cols != other.cols {
            return invalid(format!("Unequal number of columns. ({} <-> {})", self.cols, other.cols));
        }
        let mut data = self.data.clone();
        data.extend_from_slice(&other.data);
        Ok(Matrix { rows: self.rows + other.rows, cols: self.cols, data })
    }

    /// The diagonal (LiE's `diag`).
    pub fn diag(&self) -> Vec<Entry> {
        (0..self.rows.min(self.cols)).map(|i| self.get(i, i)).collect()
    }

    /// Index of the first row equal to `v` (LiE's `m|v`, 0-based here).
    pub fn find_row(&self, v: &[Entry]) -> Option<usize> {
        if v.len() != self.cols {
            return None;
        }
        self.iter_rows().position(|r| r == v)
    }

    /// Determinant, by fraction-free Gaussian elimination (Bareiss), exact.
    pub fn det(&self) -> Result<Integer> {
        if self.rows != self.cols {
            return invalid("Determinant of non-square matrix.");
        }
        let n = self.rows;
        let mut a: Vec<Vec<Integer>> =
            self.iter_rows().map(|r| r.iter().map(|&x| Integer::from(x)).collect()).collect();
        let mut sign = Integer::ONE;
        let mut prev = Integer::ONE;
        for k in 0..n {
            if a[k][k].is_zero() {
                match (k + 1..n).find(|&i| !a[i][k].is_zero()) {
                    Some(i) => {
                        a.swap(i, k);
                        sign = -sign;
                    }
                    None => return Ok(Integer::ZERO),
                }
            }
            for i in k + 1..n {
                for j in k + 1..n {
                    let v = &a[i][j] * &a[k][k] - &a[i][k] * &a[k][j];
                    a[i][j] = v.div_trunc(&prev)?;
                }
            }
            prev = a[k][k].clone();
        }
        Ok(if n == 0 { Integer::ONE } else { sign * &a[n - 1][n - 1] })
    }
}

impl fmt::Debug for Matrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// Prints like LiE: `[[1,0],[0,1]]`, or `null(r,c)` when there are no rows.
impl fmt::Display for Matrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.rows == 0 {
            return write!(f, "null(0,{})", self.cols);
        }
        write!(f, "[")?;
        for (i, r) in self.iter_rows().enumerate() {
            if i > 0 {
                write!(f, ",")?;
            }
            write_vec(f, r)?;
        }
        write!(f, "]")
    }
}

/// Write a vector in LiE notation `[1,2,3]`.
pub fn write_vec(f: &mut impl fmt::Write, v: &[Entry]) -> fmt::Result {
    write!(f, "[")?;
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            write!(f, ",")?;
        }
        write!(f, "{x}")?;
    }
    write!(f, "]")
}

/// Format a vector in LiE notation `[1,2,3]`.
pub fn vec_to_string(v: &[Entry]) -> String {
    let mut s = String::new();
    write_vec(&mut s, v).unwrap();
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(rows: &[&[Entry]]) -> Matrix {
        Matrix::from_rows(rows).unwrap()
    }

    #[test]
    fn products() {
        let a = m(&[&[1, 2], &[3, 4]]);
        let b = m(&[&[0, 1], &[1, 0]]);
        assert_eq!(a.mul(&b).unwrap(), m(&[&[2, 1], &[4, 3]]));
        assert_eq!(a.mul_vec(&[1, 1]).unwrap(), vec![3, 7]);
        assert_eq!(a.vec_mul(&[1, 1]).unwrap(), vec![4, 6]);
        assert_eq!(a.pow(&Integer::from(3)).unwrap(), m(&[&[37, 54], &[81, 118]]));
        assert_eq!(a.pow(&Integer::ZERO).unwrap(), Matrix::identity(2));
        assert_eq!(a.transpose(), m(&[&[1, 3], &[2, 4]]));
        let big = m(&[&[i64::MAX, 0], &[0, 1]]);
        assert_eq!(big.mul(&big), Err(LieError::Overflow));
    }

    #[test]
    fn determinant() {
        assert_eq!(m(&[&[2, -1, 0], &[-1, 2, -2], &[0, -1, 2]]).det().unwrap(), 2);
        assert_eq!(m(&[&[0, 1], &[1, 0]]).det().unwrap(), -1);
        assert_eq!(m(&[&[1, 2], &[2, 4]]).det().unwrap(), 0);
    }

    #[test]
    fn display() {
        assert_eq!(m(&[&[1, 0], &[0, 1]]).to_string(), "[[1,0],[0,1]]");
        assert_eq!(Matrix::zero(0, 3).to_string(), "null(0,3)");
    }
}
