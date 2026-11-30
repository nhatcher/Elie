//! Laurent polynomials with integer coefficients (port of `poly.c` and the
//! polynomial built-ins of `static/static2.c`).
//!
//! A [`Poly`] in `n` variables is a finite sum of terms `c X[e_1,...,e_n]`
//! with [`Integer`] coefficients `c` and machine-integer exponents. In LiE,
//! polynomials represent characters and (virtual) representations, with the
//! exponent vectors being weights.
//!
//! Invariant: terms are sorted lexicographically decreasing by exponent, the
//! exponents are distinct and all coefficients are non-zero. Therefore the
//! zero polynomial has no terms (LiE prints it as `0X[0,...,0]`), and derived
//! equality is mathematical equality.

use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::integer::Integer;
use crate::matrix::{write_vec, Matrix};
use crate::ordering::Order;
use crate::Entry;
use std::collections::HashMap;
use std::fmt;

/// A Laurent polynomial in a fixed number of variables.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Poly {
    nvars: usize,
    exps: Vec<Entry>,
    coefs: Vec<Integer>,
}

impl Poly {
    /// The zero polynomial in `nvars` variables (LiE's `poly_null`).
    pub fn zero(nvars: usize) -> Poly {
        Poly { nvars, exps: Vec::new(), coefs: Vec::new() }
    }

    /// The constant polynomial 1 in `nvars` variables (LiE's `poly_one`).
    pub fn one(nvars: usize) -> Poly {
        Poly::monomial(Integer::ONE, &vec![0; nvars])
    }

    /// The single term `c X[exps]`.
    pub fn monomial(c: Integer, exps: &[Entry]) -> Poly {
        if c.is_zero() {
            return Poly::zero(exps.len());
        }
        Poly { nvars: exps.len(), exps: exps.to_vec(), coefs: vec![c] }
    }

    /// The term `1 X[exps]` (LiE's `X v`).
    pub fn x(exps: &[Entry]) -> Poly {
        Poly::monomial(Integer::ONE, exps)
    }

    /// The constant polynomial `c` in zero variables.
    pub fn constant(c: Integer) -> Poly {
        Poly::monomial(c, &[])
    }

    /// Build from arbitrary terms: sorts, merges equal exponents and drops
    /// zero coefficients (LiE's `Reduce_pol`).
    pub fn from_terms<I, E>(nvars: usize, terms: I) -> Result<Poly>
    where
        I: IntoIterator<Item = (E, Integer)>,
        E: AsRef<[Entry]>,
    {
        let mut v: Vec<(Vec<Entry>, Integer)> = Vec::new();
        for (e, c) in terms {
            let e = e.as_ref();
            check_len(nvars, e.len())?;
            v.push((e.to_vec(), c));
        }
        Ok(Poly::from_vec_terms(nvars, v))
    }

    /// Build from owned terms of the right length (no length check).
    fn from_vec_terms(nvars: usize, mut v: Vec<(Vec<Entry>, Integer)>) -> Poly {
        v.sort_by(|a, b| b.0.cmp(&a.0));
        let mut p = Poly::zero(nvars);
        let mut it = v.into_iter();
        let Some((mut cur_e, mut cur_c)) = it.next() else { return p };
        for (e, c) in it {
            if e == cur_e {
                cur_c += c;
            } else {
                p.push_unchecked(&cur_e, std::mem::replace(&mut cur_c, c));
                cur_e = e;
            }
        }
        p.push_unchecked(&cur_e, cur_c);
        p
    }

    /// Append a term known to come after all present terms; zero
    /// coefficients are skipped.
    fn push_unchecked(&mut self, e: &[Entry], c: Integer) {
        if !c.is_zero() {
            debug_assert!(self.coefs.is_empty() || self.exponent(self.len() - 1) > e);
            self.exps.extend_from_slice(e);
            self.coefs.push(c);
        }
    }

    /// Each row of `m` with coefficient `c` (LiE's `polynom(m)` / `c X m`).
    pub fn from_matrix(m: &Matrix, c: &Integer) -> Poly {
        Poly::from_vec_terms(m.cols(), m.iter_rows().map(|r| (r.to_vec(), c.clone())).collect())
    }

    /// Number of variables (LiE's `n_vars`).
    pub fn nvars(&self) -> usize {
        self.nvars
    }

    /// Number of terms (LiE's `length`).
    pub fn len(&self) -> usize {
        self.coefs.len()
    }

    /// Whether this is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.coefs.is_empty()
    }

    /// Whether there are no terms (same as [`Poly::is_zero`]).
    pub fn is_empty(&self) -> bool {
        self.coefs.is_empty()
    }

    /// Exponent vector of term `i`.
    pub fn exponent(&self, i: usize) -> &[Entry] {
        &self.exps[i * self.nvars..(i + 1) * self.nvars]
    }

    /// Coefficient of term `i`.
    pub fn coef(&self, i: usize) -> &Integer {
        &self.coefs[i]
    }

    /// Iterator over `(exponent, coefficient)` in lexicographically
    /// decreasing order of exponents.
    pub fn terms(&self) -> impl ExactSizeIterator<Item = (&[Entry], &Integer)> + '_ {
        (0..self.len()).map(move |i| (self.exponent(i), &self.coefs[i]))
    }

    /// Terms sorted according to an arbitrary order (for display, or for
    /// algorithms processing terms by height).
    pub fn terms_in_order(&self, order: &Order) -> Vec<(&[Entry], &Integer)> {
        let mut t: Vec<_> = self.terms().collect();
        if *order != Order::LexDecr {
            t.sort_by(|a, b| order.sort_cmp(a.0, b.0));
        }
        t
    }

    /// Index of the term with exponent `e`, by binary search.
    pub fn find(&self, e: &[Entry]) -> Option<usize> {
        if e.len() != self.nvars {
            return None;
        }
        let (mut lo, mut hi) = (0, self.len());
        while lo < hi {
            let mid = (lo + hi) / 2;
            match self.exponent(mid).cmp(e) {
                std::cmp::Ordering::Greater => lo = mid + 1,
                std::cmp::Ordering::Less => hi = mid,
                std::cmp::Ordering::Equal => return Some(mid),
            }
        }
        None
    }

    /// Coefficient of `X[e]`, zero if absent (LiE's `p|v`).
    pub fn coef_of(&self, e: &[Entry]) -> Result<Integer> {
        check_len(self.nvars, e.len())?;
        Ok(self.find(e).map_or(Integer::ZERO, |i| self.coefs[i].clone()))
    }

    /// Matrix of the exponents (LiE's `support`).
    pub fn support(&self) -> Matrix {
        Matrix::from_flat(self.len(), self.nvars, self.exps.clone()).expect("consistent sizes")
    }

    /// Maximal total degree of a term; 0 for the zero polynomial
    /// (LiE's `degree`).
    pub fn degree(&self) -> Result<Entry> {
        let mut max: Option<Entry> = None;
        for (e, _) in self.terms() {
            let d = entry::sum(e)?;
            max = Some(max.map_or(d, |m| m.max(d)));
        }
        Ok(max.unwrap_or(0))
    }

    /// `self + c * other` (LiE's `Addmul_pol_pol_bin`), by merging.
    pub fn add_scaled(&self, other: &Poly, c: &Integer) -> Result<Poly> {
        check_len(self.nvars, other.nvars)?;
        if c.is_zero() || other.is_zero() {
            return Ok(self.clone());
        }
        let mut r = Poly::zero(self.nvars);
        r.exps.reserve(self.exps.len() + other.exps.len());
        let (mut i, mut j) = (0, 0);
        let scaled = |k: usize| if c.is_one() { other.coefs[k].clone() } else { c * &other.coefs[k] };
        while i < self.len() && j < other.len() {
            match self.exponent(i).cmp(other.exponent(j)) {
                std::cmp::Ordering::Greater => {
                    r.push_unchecked(self.exponent(i), self.coefs[i].clone());
                    i += 1;
                }
                std::cmp::Ordering::Less => {
                    r.push_unchecked(other.exponent(j), scaled(j));
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    r.push_unchecked(self.exponent(i), &self.coefs[i] + scaled(j));
                    i += 1;
                    j += 1;
                }
            }
        }
        for k in i..self.len() {
            r.push_unchecked(self.exponent(k), self.coefs[k].clone());
        }
        for k in j..other.len() {
            r.push_unchecked(other.exponent(k), scaled(k));
        }
        Ok(r)
    }

    /// `self + other`.
    pub fn add(&self, other: &Poly) -> Result<Poly> {
        self.add_scaled(other, &Integer::ONE)
    }

    /// `self - other`.
    pub fn sub(&self, other: &Poly) -> Result<Poly> {
        self.add_scaled(other, &Integer::from(-1))
    }

    /// `-self`.
    pub fn neg(&self) -> Poly {
        Poly { nvars: self.nvars, exps: self.exps.clone(), coefs: self.coefs.iter().map(|c| -c).collect() }
    }

    /// `c * self` (LiE's `Mul_bin_pol`).
    pub fn scale(&self, c: &Integer) -> Poly {
        if c.is_zero() {
            return Poly::zero(self.nvars);
        }
        Poly { nvars: self.nvars, exps: self.exps.clone(), coefs: self.coefs.iter().map(|x| c * x).collect() }
    }

    /// Product of polynomials (LiE's `Mul_pol_pol`).
    pub fn mul(&self, other: &Poly) -> Result<Poly> {
        check_len(self.nvars, other.nvars)?;
        let mut acc = PolyAccumulator::new(self.nvars);
        let mut e = vec![0; self.nvars];
        for (a, ca) in self.terms() {
            for (b, cb) in other.terms() {
                for k in 0..self.nvars {
                    e[k] = entry::add(a[k], b[k])?;
                }
                acc.add_term(&e, &(ca * cb));
            }
        }
        Ok(acc.into_poly())
    }

    /// `self` raised to a non-negative power (LiE's `p^n`).
    pub fn pow(&self, exp: &Integer) -> Result<Poly> {
        if exp.is_negative() {
            return invalid("Negative exponent; I cannot compute that power.");
        }
        let mut e = exp.to_i64().ok_or(LieError::Overflow)? as u64;
        let mut result = Poly::one(self.nvars);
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

    /// Product of polynomials in disjoint sets of variables: the result has
    /// `self.nvars() + other.nvars()` variables (LiE's `p^q`,
    /// `Disjunct_mul_pol_pol`).
    pub fn disjoint_mul(&self, other: &Poly) -> Poly {
        let n = self.nvars + other.nvars;
        let mut p = Poly::zero(n);
        // Concatenations of decreasing sequences stay decreasing.
        for (a, ca) in self.terms() {
            for (b, cb) in other.terms() {
                p.exps.extend_from_slice(a);
                p.exps.extend_from_slice(b);
                p.coefs.push(ca * cb);
            }
        }
        p
    }

    /// Coefficient-wise truncating division (LiE's `p/n`).
    pub fn div_integer(&self, d: &Integer) -> Result<Poly> {
        let terms = self.terms().map(|(e, c)| Ok((e.to_vec(), c.div_trunc(d)?))).collect::<Result<Vec<_>>>()?;
        Ok(Poly::from_vec_terms(self.nvars, terms))
    }

    /// Coefficient-wise LiE `mod` (LiE's `p%n`).
    pub fn mod_integer(&self, d: &Integer) -> Result<Poly> {
        let terms = self.terms().map(|(e, c)| Ok((e.to_vec(), c.modulo(d)?))).collect::<Result<Vec<_>>>()?;
        Ok(Poly::from_vec_terms(self.nvars, terms))
    }

    fn map_exponents(&self, f: impl Fn(&[Entry]) -> Result<Vec<Entry>>, nvars: usize) -> Result<Poly> {
        let terms = self.terms().map(|(e, c)| Ok((f(e)?, c.clone()))).collect::<Result<Vec<_>>>()?;
        Ok(Poly::from_vec_terms(nvars, terms))
    }

    /// Multiply every exponent by `k` (LiE's `p*k` with `k` an integer,
    /// `Mul_pol_int`).
    pub fn scale_exponents(&self, k: Entry) -> Result<Poly> {
        self.map_exponents(|e| entry::scale_vec(k, e), self.nvars)
    }

    /// Divide exponents component-wise by `v` (LiE's `p/v`).
    pub fn div_exponents(&self, v: &[Entry]) -> Result<Poly> {
        if v.len() != self.nvars {
            return invalid("Size of vector should equal number of indeterminates.");
        }
        if v.contains(&0) {
            return Err(LieError::DivisionByZero);
        }
        self.map_exponents(|e| e.iter().zip(v).map(|(&a, &d)| entry::div(a, d)).collect(), self.nvars)
    }

    /// Reduce exponents component-wise modulo `|v[i]|`; components with
    /// `v[i] == 0` are left alone (LiE's `p%v`).
    pub fn mod_exponents(&self, v: &[Entry]) -> Result<Poly> {
        if v.len() != self.nvars {
            return invalid("Size of vector should equal number of indeterminates.");
        }
        self.map_exponents(
            |e| e.iter().zip(v).map(|(&a, &d)| if d == 0 { Ok(a) } else { entry::modulo(a, d.checked_abs().ok_or(LieError::Overflow)?) }).collect(),
            self.nvars,
        )
    }

    /// Replace every exponent `e` by `e * m` (LiE's `p*m`): a linear change
    /// of variables, e.g. restriction of weights to a subgroup.
    pub fn mul_matrix(&self, m: &Matrix) -> Result<Poly> {
        if self.nvars != m.rows() {
            return invalid("Number variables arg1 unequal number of rows arg2.");
        }
        self.map_exponents(|e| m.vec_mul(e), m.cols())
    }

    /// Apply `f` to each exponent, keeping coefficients and merging terms.
    pub fn map_terms(&self, nvars: usize, mut f: impl FnMut(&[Entry]) -> Result<Vec<Entry>>) -> Result<Poly> {
        let mut acc = PolyAccumulator::new(nvars);
        for (e, c) in self.terms() {
            acc.add_term(&f(e)?, c);
        }
        Ok(acc.into_poly())
    }
}

impl fmt::Debug for Poly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// Prints like LiE: `1X[0,2] +3X[1,0]`, `0X[0,0]` for zero.
impl fmt::Display for Poly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            write!(f, "0X")?;
            return write_vec(f, &vec![0; self.nvars]);
        }
        for (i, (e, c)) in self.terms().enumerate() {
            if i > 0 {
                write!(f, " {}", if c.is_negative() { "" } else { "+" })?;
            }
            write!(f, "{c}X")?;
            write_vec(f, e)?;
        }
        Ok(())
    }
}

/// Accumulates terms of a polynomial with hashing, for algorithms that add
/// many terms in arbitrary order. Finish with [`PolyAccumulator::into_poly`].
#[derive(Clone, Debug)]
pub struct PolyAccumulator {
    nvars: usize,
    map: HashMap<Vec<Entry>, Integer>,
}

impl PolyAccumulator {
    /// An empty accumulator for polynomials in `nvars` variables.
    pub fn new(nvars: usize) -> Self {
        PolyAccumulator { nvars, map: HashMap::new() }
    }

    /// Number of variables.
    pub fn nvars(&self) -> usize {
        self.nvars
    }

    /// Add `c X[e]`.
    pub fn add_term(&mut self, e: &[Entry], c: &Integer) {
        debug_assert_eq!(e.len(), self.nvars);
        if c.is_zero() {
            return;
        }
        match self.map.get_mut(e) {
            Some(x) => *x += c,
            None => {
                self.map.insert(e.to_vec(), c.clone());
            }
        }
    }

    /// Add `c * p`.
    pub fn add_poly(&mut self, p: &Poly, c: &Integer) {
        for (e, x) in p.terms() {
            self.add_term(e, &(c * x));
        }
    }

    /// Current coefficient of `X[e]`.
    pub fn get(&self, e: &[Entry]) -> Integer {
        self.map.get(e).cloned().unwrap_or(Integer::ZERO)
    }

    /// Whether no non-zero term is present.
    pub fn is_zero(&self) -> bool {
        self.map.values().all(|c| c.is_zero())
    }

    /// Normalise into a [`Poly`].
    pub fn into_poly(self) -> Poly {
        Poly::from_vec_terms(self.nvars, self.map.into_iter().collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(terms: &[(i64, &[Entry])]) -> Poly {
        let n = terms.first().map_or(0, |t| t.1.len());
        Poly::from_terms(n, terms.iter().map(|(c, e)| (e.to_vec(), Integer::from(*c)))).unwrap()
    }

    #[test]
    fn normalisation() {
        let a = p(&[(1, &[0, 1]), (2, &[1, 0]), (3, &[0, 1]), (-2, &[1, 0])]);
        assert_eq!(a, p(&[(4, &[0, 1])]));
        assert_eq!(a.len(), 1);
        assert!(p(&[(1, &[1]), (-1, &[1])]).is_zero());
    }

    #[test]
    fn arithmetic() {
        let x = Poly::x(&[1, 0]);
        let y = Poly::x(&[0, 1]);
        let s = x.add(&y).unwrap();
        let sq = s.mul(&s).unwrap();
        assert_eq!(sq, p(&[(1, &[2, 0]), (2, &[1, 1]), (1, &[0, 2])]));
        assert_eq!(s.pow(&Integer::from(2)).unwrap(), sq);
        assert_eq!(sq.sub(&sq).unwrap(), Poly::zero(2));
        assert_eq!(sq.coef_of(&[1, 1]).unwrap(), 2);
        assert_eq!(sq.coef_of(&[3, 1]).unwrap(), 0);
        assert_eq!(sq.degree().unwrap(), 2);
        assert_eq!(sq.to_string(), "1X[2,0] +2X[1,1] +1X[0,2]");
        assert_eq!(Poly::zero(2).to_string(), "0X[0,0]");
        let d = x.disjoint_mul(&y);
        assert_eq!(d, Poly::x(&[1, 0, 0, 1]));
        let m = Matrix::from_rows(&[[1, 1], [1, 1]]).unwrap();
        assert_eq!(s.mul_matrix(&m).unwrap(), p(&[(2, &[1, 1])]));
    }
}
