//! Restriction of modules to sub-superalgebras `t ⊂ s`.
//!
//! An [`Embedding`] is given by the linear map from weights of `s` to weights
//! of `t`. A module of `s` is restricted to the even part of `s`, from there
//! to the even part of `t`, and the result is decomposed into characters of
//! irreducible modules of `t`. As for tensor products, these are composition
//! factors, not always summands.
//!
//! **Degrees.** [`SuperAlgebra::composition_factors`] wants graded weights.
//! For type II that is the parity, which comes from `s`. For type I it is the
//! number of odd simple roots below some weight. For `t ≠ sl(n|n)` the weight
//! determines it, up to a constant for each coset of the root lattice, which
//! does not matter. For `sl(n|n)` it does not, because the simple roots are
//! dependent as weights, and the images of the simple roots are needed.

use super::{coordinates, dot, label_factor, rationals, Ambient, Family, QueerAlgebra, SuperAlgebra};
use crate::error::{check_len, invalid, LieError, Result};
use crate::group::Group;
use crate::integer::Integer;
use crate::matrix::{vec_to_string, Matrix};
use crate::poly::{Poly, PolyAccumulator};
use crate::rational::Rational;
use crate::rep;
use crate::Entry;
use std::collections::BTreeMap;

/// An embedding of a superalgebra `sub` in `whole`.
#[derive(Clone, Debug)]
pub struct Embedding {
    sub: SuperAlgebra,
    whole: SuperAlgebra,
    /// Row `k`: the restriction to `sub` of the `k`-th unit weight of `whole`.
    rows: Vec<Vec<Rational>>,
    /// For `sub = sl(n|n)`: the degree as a function of graded weights of
    /// `whole`.
    degree: Option<Vec<Rational>>,
}

/// The images of the simple roots, and the embedding they define.
pub type RegularEmbedding = (Vec<Vec<Entry>>, Embedding);

/// Largest number of embeddings looked at by [`Embedding::search`].
const MAX_SEARCH: usize = 200_000;

fn floor(x: &Rational) -> Result<Entry> {
    x.numer().div_trunc(x.denom()).and_then(|q| if x.numer().is_negative() && !x.is_integer() { q - Integer::ONE } else { q }.to_entry())
}

/// `y` with `(y, b_i) = c_i` for independent `b_i`.
fn functional(b: &[Vec<Rational>], c: &[Rational]) -> Vec<Rational> {
    // y = Σ z_j b_j, with the Gram matrix of the b_i.
    let gram: Vec<Vec<Rational>> = b.iter().map(|x| b.iter().map(|y| dot(x, y)).collect()).collect();
    let z = coordinates(&gram, c).expect("independent vectors");
    (0..b[0].len()).map(|k| b.iter().zip(&z).fold(Rational::ZERO, |s, (x, z)| s.add(&x[k].mul(z)))).collect()
}

impl Embedding {
    /// The regular embedding that sends the `i`-th simple root of `sub` to
    /// the root `roots[i]` of `whole` (in its simple roots, positive or
    /// negative).
    pub fn regular(sub: &SuperAlgebra, whole: &SuperAlgebra, roots: &[Vec<Entry>]) -> Result<Embedding> {
        check_len(sub.rank(), roots.len())?;
        for (i, b) in roots.iter().enumerate() {
            check_len(whole.rank(), b.len())?;
            if !whole.is_root(b) {
                return invalid(format!("{} is not a root of {whole}.", vec_to_string(b)));
            }
            if whole.is_odd(b) != (i == sub.odd_node()) {
                return invalid(format!("Root {} of {sub} and its image {} have different parity.", i + 1, vec_to_string(b)));
            }
        }
        let Some(c) = scale_of_form(sub, whole, roots) else {
            return invalid(format!("These roots do not generate {sub}: their scalar products are not proportional to those of its simple roots."));
        };
        if !differences_are_no_roots(whole, roots) {
            return invalid("The difference of two of these roots is a root, so they are not simple roots of a subalgebra.");
        }
        // The labels of the restriction of a weight are (λ, β_i) with the
        // factors of `sub`.
        let r = whole.rank();
        let label_rows = sub.label_rows();
        let columns: Vec<Vec<Rational>> = (0..sub.rank()).map(|k| label_rows.iter().map(|x| x[k].clone()).collect()).collect();
        let mut rows = Vec::new();
        for k in 0..r {
            let p = whole.pairings(&crate::entry::unit_vec(r, k))?;
            let labels: Vec<Rational> = roots.iter().enumerate().map(|(i, b)| super::weights::pair(&p, b).div(&c).map(|x| x.mul(&label_factor(&sub.gram()[i][i])))).collect::<Result<_>>()?;
            rows.push(coordinates(&columns, &labels).expect("the labels determine the weight"));
        }
        let degree = if sub.is_degenerate() {
            let graded = |b: &Vec<Entry>| -> Result<Vec<Rational>> {
                let mut w = rationals(&whole.root_weight(b)?);
                w.push(if whole.is_type_one() { Rational::from(-b[whole.odd_node()]) } else { Rational::ZERO });
                Ok(w)
            };
            let b: Vec<Vec<Rational>> = roots.iter().map(graded).collect::<Result<_>>()?;
            let c: Vec<Rational> = (0..roots.len()).map(|i| if i == sub.odd_node() { Rational::from(-1) } else { Rational::ZERO }).collect();
            Some(functional(&b, &c))
        } else {
            None
        };
        Ok(Embedding { sub: sub.clone(), whole: whole.clone(), rows, degree })
    }

    /// The standard embedding: of `sl(p|q)` or `osp(p|2q)` in the larger
    /// superalgebra of the same kind, as the first coordinates; of
    /// `osp(m|2n)` in `sl(m|2n)`; of `sl(m|n)` in `osp(2m|2n)`; and
    /// combinations of these. Otherwise the regular embedding, if all of them
    /// restrict the adjoint module in the same way.
    pub fn standard(sub: &SuperAlgebra, whole: &SuperAlgebra) -> Result<Embedding> {
        let none = || LieError::InvalidArgument(format!("There is no standard embedding of {sub} in {whole}."));
        match (sub.family(), whole.family()) {
            (Family::Sl { m: p, n: q }, Family::Sl { m, n }) if p <= m && q <= n => Embedding::by_coordinates(sub, whole, *p, *m),
            (Family::Sl { m: p, n: q }, Family::Osp { m, n }) if 2 * p <= *m && q <= n => Embedding::by_coordinates(sub, whole, *p, *m / 2),
            (Family::Osp { m: p, n: q }, Family::Osp { m, n }) if p <= m && q <= n => {
                if p % 2 == 1 && m % 2 == 0 {
                    let middle = SuperAlgebra::osp(m - 1, 2 * n)?;
                    return Embedding::standard(sub, &middle)?.after(&Embedding::fold_even(&middle, whole)?);
                }
                Embedding::by_coordinates(sub, whole, *p / 2, *m / 2)
            }
            (Family::Osp { m: p, n: q }, Family::Sl { m, n }) if p <= m && 2 * q <= *n => {
                let even = SuperAlgebra::sl(*m, n - n % 2)?;
                let middle = SuperAlgebra::osp(*m, n - n % 2)?;
                Embedding::standard(sub, &middle)?.after(&Embedding::fold_sl(&middle, &even)?)?.after(&Embedding::standard(&even, whole)?)
            }
            (Family::Sl { .. } | Family::Osp { .. }, Family::Sl { .. } | Family::Osp { .. }) => Err(none()),
            _ => {
                let mut found = Embedding::search(sub, whole)?;
                match found.len() {
                    0 => Err(none()),
                    1 => Ok(found.remove(0).1),
                    n => {
                        let list: Vec<String> = found.iter().map(|(b, _)| format!("[{}]", b.iter().map(|x| vec_to_string(x)).collect::<Vec<_>>().join(","))).collect();
                        invalid(format!("{sub} has at least {n} different embeddings in {whole}. Choose one by the images of its simple roots, for example {}.", list.join(" or ")))
                    }
                }
            }
        }
    }

    /// `sub` on the first coordinates `ε` and `δ` of `whole`; `p` and `m` are
    /// the numbers of `ε`.
    fn by_coordinates(sub: &SuperAlgebra, whole: &SuperAlgebra, p: usize, m: usize) -> Result<Embedding> {
        let (a, b) = (Ambient::new(sub.family()), Ambient::new(whole.family()));
        let basis: Vec<Vec<Rational>> = b.simple.iter().map(|r| rationals(r)).collect();
        let d = b.simple[0].len();
        let roots = a.simple.iter().map(|r| {
            let mut x = vec![0; d];
            for (i, &c) in r.iter().enumerate() {
                x[if i < p { i } else { i - p + m }] = c;
            }
            let c = coordinates(&basis, &rationals(&x)).expect("a root");
            c.iter().map(|x| x.to_integer().expect("integral").to_entry()).collect::<Result<Vec<Entry>>>()
        });
        Embedding::regular(sub, whole, &roots.collect::<Result<Vec<_>>>()?)
    }

    /// `osp(2k+1|2n)` in `osp(2k+2|2n)`.
    fn fold_even(sub: &SuperAlgebra, whole: &SuperAlgebra) -> Result<Embedding> {
        let &Family::Osp { m, n } = sub.family() else { unreachable!() };
        let k = m / 2;
        let mut rows = vec![vec![0; k + n]; k + 1 + n];
        // Weights of so(2) come last, others of so(M) first.
        let sp = if k == 0 { 0 } else { k + 1 };
        for i in 0..n {
            rows[sp + i][k + i] = 1;
        }
        if k > 0 {
            (0..=k).for_each(|i| rows[i][i.min(k - 1)] = 1);
        }
        Ok(Embedding { sub: sub.clone(), whole: whole.clone(), rows: rows.iter().map(|r| rationals(r)).collect(), degree: None })
    }

    /// `osp(m|2n)` in `sl(m|2n)`.
    fn fold_sl(sub: &SuperAlgebra, whole: &SuperAlgebra) -> Result<Embedding> {
        let &Family::Osp { m, n } = sub.family() else { unreachable!() };
        let k = m / 2;
        let r = whole.rank();
        let mut rows = vec![vec![0; k + n]; r];
        // A weight (w_1, .., w_m) of sl(m) gives x_i = w_i - w_{m+1-i}; row
        // j is the j-th fundamental weight, w_1 = .. = w_{j+1} = 1.
        for j in 0..m - 1 {
            let x: Vec<Entry> = (0..k).map(|i| Entry::from(i <= j) - Entry::from(m - 1 - i <= j)).collect();
            for i in 0..k {
                rows[j][i] = match i {
                    _ if i + 1 < k => x[i] - x[i + 1],
                    _ if m % 2 == 1 => 2 * x[i],
                    0 => x[0],
                    _ => x[i - 1] + x[i],
                };
            }
            if m == 2 {
                // The charge is the last coordinate.
                rows[j].rotate_left(1);
                rows[j][k + n - 1] *= sub.charge_unit();
            }
        }
        let so = if m == 2 { 0 } else { k };
        for j in 0..2 * n - 1 {
            rows[m - 1 + j][so + j.min(2 * n - 2 - j)] = 1;
        }
        Ok(Embedding { sub: sub.clone(), whole: whole.clone(), rows: rows.iter().map(|r| rationals(r)).collect(), degree: None })
    }

    /// The composition of `self: t ⊂ u` with `outer: u ⊂ s`.
    fn after(&self, outer: &Embedding) -> Result<Embedding> {
        let image = |w: &Vec<Rational>| -> Vec<Rational> { (0..self.sub.rank()).map(|c| w.iter().zip(&self.rows).fold(Rational::ZERO, |s, (x, row)| s.add(&x.mul(&row[c])))).collect() };
        if self.degree.is_some() {
            return invalid("Internal error: the degree is lost.");
        }
        Ok(Embedding { sub: self.sub.clone(), whole: outer.whole.clone(), rows: outer.rows.iter().map(image).collect(), degree: None })
    }

    /// Regular embeddings of `sub` in `whole` that restrict the set of roots
    /// of `whole` in different ways, each with the images of the simple roots.
    pub fn search(sub: &SuperAlgebra, whole: &SuperAlgebra) -> Result<Vec<RegularEmbedding>> {
        let mut found: BTreeMap<Vec<Vec<String>>, RegularEmbedding> = BTreeMap::new();
        if sub.rank() > whole.rank() {
            return Ok(Vec::new());
        }
        let negative = |r: &Vec<Entry>| r.iter().map(|x| -x).collect::<Vec<Entry>>();
        let both = |v: &[Vec<Entry>]| -> Vec<Vec<Entry>> { v.iter().cloned().chain(v.iter().map(negative)).collect() };
        let (even, odd) = (both(whole.positive_even_roots()), both(whole.positive_odd_roots()));
        let weights: Vec<Vec<Rational>> = even.iter().chain(&odd).map(|b| Ok(rationals(&whole.root_weight(b)?))).collect::<Result<_>>()?;
        let mut count = 0;
        let mut stack: Vec<Vec<Vec<Entry>>> = vec![Vec::new()];
        while let Some(roots) = stack.pop() {
            count += 1;
            if count > MAX_SEARCH {
                return invalid(format!("There are too many embeddings of {sub} in {whole} to look at; give the images of the simple roots."));
            }
            let i = roots.len();
            if i == sub.rank() {
                let Ok(e) = Embedding::regular(sub, whole, &roots) else { continue };
                let mut key: Vec<Vec<String>> = weights.iter().map(|w| e.image(w).iter().map(Rational::to_string).collect()).collect();
                key.sort();
                // Prefer positive roots.
                let positive = |r: &[Vec<Entry>]| r.iter().filter(|b| b.iter().all(|&x| x >= 0)).count();
                match found.get(&key) {
                    Some((old, _)) if positive(old) >= positive(&roots) => {}
                    _ => drop(found.insert(key, (roots, e))),
                }
                continue;
            }
            for b in if i == sub.odd_node() { &odd } else { &even } {
                let next = [&roots[..], std::slice::from_ref(b)].concat();
                if scale_of_form(sub, whole, &next).is_some() && differences_are_no_roots(whole, &next) {
                    stack.push(next);
                }
            }
        }
        Ok(found.into_values().collect())
    }

    /// The smaller superalgebra.
    pub fn sub(&self) -> &SuperAlgebra {
        &self.sub
    }

    /// The larger superalgebra.
    pub fn whole(&self) -> &SuperAlgebra {
        &self.whole
    }

    fn image(&self, w: &[Rational]) -> Vec<Rational> {
        (0..self.sub.rank()).map(|c| w.iter().zip(&self.rows).fold(Rational::ZERO, |s, (x, row)| s.add(&x.mul(&row[c])))).collect()
    }

    fn fractional(&self, denominator: &Integer) -> LieError {
        LieError::InvalidArgument(format!(
            "The restriction to {} has charges that are fractions, not multiples of 1/{}. Use superalgebra(\"{}\", {}).",
            self.sub,
            self.sub.charge_unit(),
            self.sub,
            denominator * &Integer::from(self.sub.charge_unit())
        ))
    }

    /// The restriction matrix: a weight of `whole` times this matrix is its
    /// restriction. Fails if it is not integral.
    pub fn matrix(&self) -> Result<Matrix> {
        let mut m = Matrix::zero(self.whole.rank(), self.sub.rank());
        for (i, row) in self.rows.iter().enumerate() {
            for (j, x) in row.iter().enumerate() {
                let Some(x) = x.to_integer() else {
                    return Err(self.fractional(&super::common_denominator(self.rows.iter().flatten())));
                };
                m.set(i, j, x.to_entry()?);
            }
        }
        Ok(m)
    }

    /// The composition factors of the restriction of the irreducible module
    /// with highest weight `v`.
    pub fn restrict(&self, v: &[Entry]) -> Result<Poly> {
        let (s, t) = (&self.whole, &self.sub);
        let p = s.graded_restriction(v)?;
        let r = t.rank();
        // Only the charge and the degree can be fractions: take multiples.
        let charge = super::common_denominator(self.rows.iter().map(|x| &x[r - 1]));
        let degree = self.degree.as_deref().map_or(Integer::ONE, super::common_denominator);
        let mut m = Matrix::zero(s.rank() + 1, r + 1);
        let entry = |x: Rational| x.to_integer().ok_or_else(|| LieError::InvalidArgument("Internal error: a fractional label.".into()))?.to_entry();
        for (i, row) in self.rows.iter().enumerate() {
            for (j, x) in row.iter().enumerate() {
                m.set(i, j, entry(if j == r - 1 { x.mul(&Rational::from(charge.clone())) } else { x.clone() })?);
            }
        }
        match &self.degree {
            Some(d) => {
                for (i, x) in d.iter().enumerate() {
                    m.set(i, r, entry(x.mul(&Rational::from(degree.clone())))?);
                }
            }
            None => m.set(s.rank(), r, 1),
        }
        let h = t.even_part().product(&Group::torus(1));
        let p = rep::branch_poly(&s.graded_even_part(), &p, &h, &m)?;
        let height = t.degree_of_weights();
        let mut out = PolyAccumulator::new(r + 1);
        for (e, c) in p.terms() {
            let mut e = e.to_vec();
            let x = Rational::new(e[r - 1].into(), charge.clone())?;
            e[r - 1] = x.to_integer().ok_or_else(|| self.fractional(x.denom()))?.to_entry()?;
            e[r] = match (&self.degree, &height) {
                (Some(_), _) => floor(&Rational::new(e[r].into(), degree.clone())?)?,
                (None, Some(y)) => floor(&dot(y, &rationals(&e[..r])))?,
                (None, None) => e[r].rem_euclid(2),
            };
            out.add_term(&e, c);
        }
        t.forget_degree(&t.composition_factors(&out.into_poly())?)
    }

    /// The same for a module given by its composition factors.
    pub fn restrict_poly(&self, p: &Poly) -> Result<Poly> {
        check_len(self.whole.rank(), p.nvars())?;
        p.terms().try_fold(Poly::zero(self.sub.rank()), |t, (v, c)| t.add_scaled(&self.restrict(v)?, c))
    }
}

/// `c` with `(β_i, β_j) = c (α_i, α_j)` for the first simple roots of `sub`;
/// 1 when all these products are 0.
fn scale_of_form(sub: &SuperAlgebra, whole: &SuperAlgebra, roots: &[Vec<Entry>]) -> Option<Rational> {
    let mut c: Option<Rational> = None;
    for (i, a) in roots.iter().enumerate() {
        for (j, b) in roots.iter().enumerate().take(i + 1) {
            let (x, y) = (whole.form(a, b), &sub.gram()[i][j]);
            if x.is_zero() != y.is_zero() {
                return None;
            }
            if !y.is_zero() {
                let q = x.div(y).ok()?;
                if c.as_ref().is_some_and(|c| *c != q) {
                    return None;
                }
                c = Some(q);
            }
        }
    }
    Some(c.unwrap_or(Rational::ONE))
}

fn differences_are_no_roots(s: &SuperAlgebra, roots: &[Vec<Entry>]) -> bool {
    roots.iter().enumerate().all(|(i, a)| {
        roots[..i].iter().all(|b| {
            let d: Vec<Entry> = a.iter().zip(b).map(|(x, y)| x - y).collect();
            d.iter().any(|&x| x != 0) && !s.is_root(&d)
        })
    })
}

impl SuperAlgebra {
    /// Whether this combination of simple roots is a root.
    pub fn is_root(&self, r: &[Entry]) -> bool {
        let sign = r.iter().find(|&&x| x != 0).map_or(1, |x| x.signum());
        let r: Vec<Entry> = r.iter().map(|x| x * sign).collect();
        self.positive_even_roots().contains(&r) || self.positive_odd_roots().contains(&r)
    }

    /// For type I other than `sl(n|n)`: a function of weights that grows by 1
    /// when the odd simple root is subtracted, and does not change for the
    /// others.
    fn degree_of_weights(&self) -> Option<Vec<Rational>> {
        if !self.is_type_one() || self.is_degenerate() {
            return None;
        }
        let e = self.simple_root_weights();
        let b: Vec<Vec<Rational>> = (0..self.rank()).map(|i| rationals(e.row(i))).collect();
        let c: Vec<Rational> = (0..self.rank()).map(|i| if i == self.odd_node() { Rational::from(-1) } else { Rational::ZERO }).collect();
        Some(functional(&b, &c))
    }

    /// The composition factors of the restriction of the irreducible module
    /// with highest weight `v` to `sub`, embedded by a restriction matrix `m`
    /// with a row for each coordinate of weights. If it has more columns
    /// than weights of `sub` have coordinates, the others are weights of a
    /// torus commuting with `sub`; the terms of the result then have these
    /// coordinates, too.
    pub fn restrict_by_matrix(&self, v: &[Entry], sub: &SuperAlgebra, m: &Matrix) -> Result<Poly> {
        let (r, cols) = (sub.rank(), m.cols());
        if m.rows() != self.rank() || cols < r {
            return invalid(format!("The restriction matrix from {self} to {sub} must have {} rows and at least {r} columns.", self.rank()));
        }
        if sub.is_degenerate() {
            return invalid(format!("Weights do not determine the grading of {sub}. Give the images of its simple roots instead of a restriction matrix."));
        }
        let mut full = Matrix::zero(self.rank() + 1, cols + 1);
        for i in 0..self.rank() {
            (0..cols).for_each(|j| full.set(i, j, m.get(i, j)));
        }
        full.set(self.rank(), cols, 1);
        let h = sub.even_part().product(&Group::torus(cols - r + 1));
        let p = rep::branch_poly(&self.graded_even_part(), &self.graded_restriction(v)?, &h, &full)?;
        let height = sub.degree_of_weights();
        let mut parts: BTreeMap<Vec<Entry>, PolyAccumulator> = BTreeMap::new();
        for (e, c) in p.terms() {
            let degree = match &height {
                Some(y) => floor(&dot(y, &rationals(&e[..r])))?,
                None => e[cols].rem_euclid(2),
            };
            parts.entry(e[r..cols].to_vec()).or_insert_with(|| PolyAccumulator::new(r + 1)).add_term(&[&e[..r], &[degree]].concat(), c);
        }
        let mut out = PolyAccumulator::new(cols);
        for (extra, part) in parts {
            for (e, c) in sub.composition_factors(&part.into_poly())?.terms() {
                out.add_term(&[&e[..r], &extra[..]].concat(), c);
            }
        }
        Ok(out.into_poly())
    }
}

impl QueerAlgebra {
    /// The composition factors of the restriction to `q(m)`, on the first `m`
    /// coordinates, of a module given by its composition factors.
    pub fn restrict(&self, p: &Poly, sub: &QueerAlgebra) -> Result<Poly> {
        let (n, m) = (self.n(), sub.n());
        if m > n {
            return invalid(format!("{sub} is not contained in {self}."));
        }
        // The unit weights: fundamental ones with trace 0, then trace 1.
        // Traces are multiplied by n.
        let mut mat = Matrix::zero(n, m);
        for k in 0..n - 1 {
            if k + 1 < m {
                mat.set(k, k, 1);
            }
            mat.set(k, m - 1, n as Entry * (k + 1).min(m) as Entry - (m * (k + 1)) as Entry);
        }
        mat.set(n - 1, m - 1, m as Entry);
        let q = rep::branch_poly(self.even_part(), &self.branch_poly(p)?, sub.even_part(), &mat)?;
        let q = q.map_terms(m, |e| {
            let mut e = e.to_vec();
            debug_assert!(e[m - 1] % n as Entry == 0);
            e[m - 1] /= n as Entry;
            Ok(e)
        })?;
        sub.composition_factors(&q)
    }

    /// The composition factors of the restriction to `q(n)` of the
    /// irreducible module of `sl(n|n)` with highest weight `v`.
    pub fn restrict_from_sl(&self, s: &SuperAlgebra, v: &[Entry]) -> Result<Poly> {
        let n = self.n();
        if !matches!(s.family(), Family::Sl { m, n: k } if *m == n && *k == n) {
            return invalid(format!("{self} is a subalgebra of sl({n}|{n}), not of {s}."));
        }
        let mut mat = Matrix::zero(s.rank(), n);
        for k in 0..n - 1 {
            mat.set(k, k, 1);
            mat.set(n - 1 + k, k, 1);
        }
        mat.set(s.rank() - 1, n - 1, 1);
        let unit = s.charge_unit();
        let p = rep::branch_poly(s.even_part(), &s.branch(v)?, self.even_part(), &mat)?;
        let p = p.map_terms(n, |e| {
            let mut e = e.to_vec();
            if e[n - 1] % unit != 0 {
                return invalid(format!("Only integral weights of {self} are covered."));
            }
            e[n - 1] /= unit;
            Ok(e)
        })?;
        self.composition_factors(&p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::superalgebra::SuperModule;

    fn alg(s: &str) -> SuperAlgebra {
        s.parse().unwrap()
    }

    fn dim(s: &SuperAlgebra, p: &Poly) -> Integer {
        p.terms().fold(Integer::ZERO, |d, (v, c)| d + s.dim(v).unwrap() * c)
    }

    fn weights(s: &SuperAlgebra, max: Entry) -> Vec<Vec<Entry>> {
        let r = s.rank();
        let mut out = Vec::new();
        let mut v = vec![0; r];
        loop {
            if s.is_finite_dimensional(&v).unwrap() {
                out.push(v.clone());
            }
            let Some(i) = v.iter().position(|&x| x < max) else { return out };
            v[i] += 1;
            v[..i].fill(0);
        }
    }

    /// Root vectors for the images of the simple roots, in a constructed
    /// module: `[e_β, f_β]` acts on each weight vector by a multiple of the
    /// label of the restricted weight, always the same.
    fn check_labels(e: &Embedding, roots: &[Vec<Entry>], v: &[Entry]) {
        let (s, t) = (e.whole(), e.sub());
        let m = SuperModule::new(s, v, 500).unwrap();
        for (i, b) in roots.iter().enumerate() {
            let minus: Vec<Entry> = b.iter().map(|x| -x).collect();
            let (x, y) = (m.root_vector(b).unwrap().to_dense(), m.root_vector(&minus).unwrap().to_dense());
            let sign = if s.is_odd(b) { 1 } else { -1 };
            let mut factor: Option<Rational> = None;
            for k in 0..m.dim() {
                let h: Entry = (0..m.dim()).map(|j| x.get(k, j) * y.get(j, k) + sign * y.get(k, j) * x.get(j, k)).sum();
                let w = e.image(&rationals(m.weight(k)));
                let label = dot(&t.label_rows()[i], &w);
                assert_eq!(h == 0, label.is_zero(), "{t} in {s}");
                if h != 0 {
                    let q = Rational::from(h).div(&label).unwrap();
                    assert!(factor.as_ref().is_none_or(|f| *f == q), "{t} in {s}");
                    factor = Some(q);
                }
            }
        }
    }

    #[test]
    fn labels_are_eigenvalues() {
        for (t, s, v) in [("sl(2|1)", "osp(3|2)", &[0, 2][..]), ("osp(1|2)", "osp(3|2)", &[0, 2]), ("sl(2|1)", "osp(4|2)", &[0, 0, 1]), ("osp(1|2)", "G(3)", &[2, 0, 0]), ("sl(2|1)", "F(4)", &[2, 0, 0, 0]), ("sl(2|2)", "osp(4|4)", &[0, 0, 1, 0]), ("sl(2|1)", "D(2,1;1/2)", &[2, 0, 0])] {
            let (t, s) = (alg(t), alg(s));
            let found = Embedding::search(&t, &s).unwrap();
            assert!(!found.is_empty(), "{t} in {s}");
            for (roots, e) in found.iter().take(4) {
                check_labels(e, roots, v);
            }
        }
    }

    /// Adding or removing coordinates: `S^λ(V + 1) = Σ S^μ(V)` over `μ ⊂ λ`
    /// with `λ/μ` a horizontal strip, or a vertical one for an odd vector.
    #[test]
    fn strips() {
        let hook = |l: &[Entry], m: usize, n: usize| l.get(m).copied().unwrap_or(0) <= n as Entry;
        let weight = |s: &SuperAlgebra, l: &[Entry]| {
            let &Family::Sl { m, n } = s.family() else { panic!() };
            let mut w: Vec<Entry> = (0..m).map(|i| l.get(i).copied().unwrap_or(0)).collect();
            w.extend((0..n).map(|j| l.iter().skip(m).filter(|&&x| x > j as Entry).count() as Entry));
            let labels: Vec<Rational> = (0..m + n - 1).map(|i| Rational::from(if i + 1 == m { w[i] + w[i + 1] } else { w[i] - w[i + 1] })).collect();
            s.from_kac_labels(&labels)
        };
        // Partitions between the shifted λ and λ.
        fn inside(l: &[Entry]) -> Vec<Vec<Entry>> {
            l.iter().enumerate().fold(vec![vec![]], |acc, (i, &x)| {
                let low = l.get(i + 1).copied().unwrap_or(0);
                acc.iter().flat_map(|m: &Vec<Entry>| (low..=x).map(|y| [&m[..], &[y]].concat()).collect::<Vec<_>>()).collect()
            })
        }
        let mut done = 0;
        for (m, n) in [(2, 2), (3, 2), (2, 3), (3, 1), (3, 3)] {
            for odd in [false, true] {
                let (p, q) = if odd { (m, n - 1) } else { (m - 1, n) };
                if q == 0 {
                    continue;
                }
                let s = SuperAlgebra::sl(m, n).unwrap();
                let t = SuperAlgebra::sl(p, q).unwrap();
                let e = Embedding::standard(&t, &s).unwrap();
                for size in 1..=5 {
                    for l in crate::symmetric::partitions(size).unwrap().to_rows() {
                        let l: Vec<Entry> = l.into_iter().filter(|&x| x > 0).collect();
                        if !hook(&l, m, n) {
                            continue;
                        }
                        let columns = |l: &[Entry]| crate::symmetric::transpose_partition(l).into_iter().filter(|&x| x > 0).collect::<Vec<_>>();
                        let smaller = if odd { inside(&columns(&l)).iter().map(|x| columns(x)).collect() } else { inside(&l) };
                        let mut want = Poly::zero(t.rank());
                        for mu in smaller.iter().filter(|x| hook(x, p, q)) {
                            want = want.add(&Poly::x(&weight(&t, mu).unwrap())).unwrap();
                        }
                        assert_eq!(e.restrict(&weight(&s, &l).unwrap()).unwrap(), want, "{t} in {s}: {l:?}");
                        done += 1;
                    }
                }
            }
        }
        assert!(done > 100, "{done}");
    }

    #[test]
    fn standard_embeddings() {
        let list = [
            ("sl(2|1)", "sl(3|2)"), ("sl(2|2)", "sl(3|2)"), ("sl(2|2)", "sl(3|3)"), ("sl(1|2)", "sl(2|2)"), ("sl(2|1)", "osp(4|2)"), ("sl(2|1)", "osp(5|4)"), ("sl(2|2)", "osp(4|4)"), ("sl(1|2)", "osp(2|4)"),
            ("sl(1|2)", "osp(3|4)"), ("osp(1|2)", "osp(2|2)"), ("osp(1|4)", "osp(2|4)"), ("osp(1|2)", "osp(3|4)"), ("osp(2|2)", "osp(3|2)"), ("osp(2|2)", "osp(4|2)"), ("osp(3|2)", "osp(4|2)"), ("osp(3|2)", "osp(6|4)"), ("osp(4|2)", "osp(5|2)"),
            ("osp(5|2)", "osp(6|2)"), ("osp(1|2)", "sl(1|2)"), ("osp(1|2)", "sl(3|2)"), ("osp(2|2)", "sl(2|2)"), ("osp(3|2)", "sl(3|2)"), ("osp(4|2)", "sl(4|3)"), ("osp(5|2)", "sl(5|2)"), ("osp(2|4)", "sl(2|4)"), ("osp(1|4)", "sl(2|5)"),
        ];
        let mut done = 0;
        for (t, s) in list {
            let (t, s) = (alg(t), alg(s));
            let e = Embedding::standard(&t, &s).unwrap();
            for v in weights(&s, 1).into_iter().filter(|v| v.iter().sum::<Entry>() <= 2).chain([s.adjoint()]) {
                match e.restrict(&v) {
                    Ok(p) => {
                        assert_eq!(dim(&t, &p), s.dim(&v).unwrap(), "{t} in {s}: {v:?}");
                        done += 1;
                    }
                    Err(x) => assert!(x.to_string().contains("charges"), "{t} in {s}: {v:?}: {x}"),
                }
            }
            // The defining module contains the one of the subalgebra once.
            let (natural, rest) = (defining(&s), defining(&t));
            assert!(e.restrict(&natural).unwrap().coef_of(&rest).unwrap().is_one(), "{t} in {s}: {natural:?} {rest:?} {:?}", e.restrict(&natural));
        }
        assert!(done > 120, "{done}");
        for (t, s) in [("sl(3|1)", "sl(2|2)"), ("sl(2|1)", "osp(3|2)"), ("osp(5|2)", "osp(4|4)"), ("F(4)", "G(3)")] {
            assert!(Embedding::standard(&alg(t), &alg(s)).is_err());
        }
    }

    fn defining(s: &SuperAlgebra) -> Vec<Entry> {
        let mut v = vec![0; s.rank()];
        match s.family() {
            Family::Sl { m, n } => {
                let mut l = vec![Rational::ZERO; m + n - 1];
                l[0] = Rational::ONE;
                return s.from_kac_labels(&l).unwrap();
            }
            Family::Osp { m: 2, .. } => *v.last_mut().unwrap() = 1,
            Family::Osp { m, .. } => v[m / 2] = 1,
            _ => unreachable!(),
        }
        v
    }

    /// In steps or at once.
    #[test]
    fn transitivity() {
        for (a, b, c) in [("sl(2|1)", "sl(2|2)", "sl(3|2)"), ("osp(1|2)", "osp(3|2)", "osp(4|2)"), ("osp(3|2)", "osp(3|4)", "osp(5|4)"), ("osp(1|2)", "osp(1|4)", "sl(1|4)"), ("sl(2|1)", "osp(4|2)", "osp(5|2)"), ("osp(1|2)", "osp(3|2)", "sl(3|2)")] {
            let (a, b, c) = (alg(a), alg(b), alg(c));
            let (ab, bc, ac) = (Embedding::standard(&a, &b).unwrap(), Embedding::standard(&b, &c).unwrap(), Embedding::standard(&a, &c).unwrap());
            for v in weights(&c, 1).into_iter().chain([c.adjoint()]) {
                if let (Ok(x), Ok(y)) = (bc.restrict(&v).and_then(|p| ab.restrict_poly(&p)), ac.restrict(&v)) {
                    assert_eq!(x, y, "{a} {b} {c} {v:?}");
                }
            }
        }
    }

    /// The adjoint module of `osp(2m|2n)` is `gl(m|n)`, `Λ²` of its defining
    /// module, and the dual of that.
    #[test]
    fn gl_in_osp() {
        for (m, n) in [(2, 1), (2, 2), (3, 2), (1, 2), (3, 1)] {
            let (t, s) = (SuperAlgebra::sl(m, n).unwrap(), SuperAlgebra::osp(2 * m, 2 * n).unwrap());
            let p = Embedding::standard(&t, &s).unwrap().restrict(&s.adjoint()).unwrap();
            let v = Poly::x(&defining(&t));
            let square = t.sym_alt_tensor(true, 2, &v).unwrap();
            for (w, _) in square.terms().chain(Poly::x(&t.adjoint()).terms()) {
                assert!(p.coef_of(w).unwrap().is_one(), "{t} {w:?}: {p:?}");
            }
            assert_eq!(p.terms().map(|(_, c)| c.to_i64().unwrap()).sum::<i64>(), if m == n { 5 } else { 4 }, "{t}: {p:?}");
        }
    }

    #[test]
    fn exceptional_algebras() {
        for (t, s) in [("sl(2|1)", "D(2,1;1/2)"), ("osp(3|2)", "G(3)"), ("D(2,1;3)", "G(3)"), ("sl(3|1)", "G(3)"), ("D(2,1;2)", "F(4)"), ("sl(4|1)", "F(4)"), ("osp(2|4)", "F(4)"), ("osp(1|2)", "G(3)")] {
            let (t, s) = (alg(t), alg(s));
            let found = Embedding::search(&t, &s).unwrap();
            println!("{t} in {s}: {} classes {:?}", found.len(), found.iter().map(|x| (&x.0, x.1.restrict(&s.adjoint()).map(|p| p.to_string()).map_err(|e| e.to_string()))).collect::<Vec<_>>());
            for (_, e) in &found {
                if let Ok(p) = e.restrict(&s.adjoint()) {
                    assert_eq!(dim(&t, &p), s.dim(&s.adjoint()).unwrap());
                }
            }
        }
    }

    #[test]
    fn matrices() {
        let (t, s) = (alg("osp(3|2)"), alg("osp(5|2)"));
        let e = Embedding::standard(&t, &s).unwrap();
        let m = e.matrix().unwrap();
        for v in weights(&s, 2) {
            assert_eq!(s.restrict_by_matrix(&v, &t, &m).unwrap(), e.restrict(&v).unwrap());
        }
        // With the torus that acts on the first vector of osp(3|2)'s complement.
        let (t, s) = (alg("osp(1|2)"), alg("osp(3|2)"));
        let m = Matrix::from_rows(&[[0, 1], [1, 0]]).unwrap();
        let p = s.restrict_by_matrix(&[0, 1], &t, &m).unwrap();
        assert_eq!(p, Poly::from_terms(2, [(vec![1, 0], 1), (vec![0, 2], 1), (vec![0, -2], 1)].map(|(e, c)| (e, Integer::from(c)))).unwrap());
        assert!(s.restrict_by_matrix(&[0, 1], &t, &Matrix::from_rows(&[[1]]).unwrap()).is_err());
        assert!(alg("sl(3|2)").restrict_by_matrix(&[0, 0, 0, 0], &alg("sl(2|2)"), &Matrix::zero(4, 3)).is_err());
        assert!(s.restrict_by_matrix(&[0, 1], &t, &Matrix::from_rows(&[[1], [0]]).unwrap()).is_err());
        assert!(Embedding::regular(&t, &s, &[vec![1, 0]]).is_err());
        assert!(Embedding::regular(&t, &s, &[vec![1, 1], vec![0, 1]]).is_err());
        assert!(Embedding::regular(&t, &s, &[vec![1, 1]]).is_ok());
    }

    #[test]
    fn queer() {
        let count = |s: &QueerAlgebra, p: &Poly| p.terms().fold(Integer::ZERO, |d, (v, c)| d + s.dim(v).unwrap() * c);
        for n in 2..=4 {
            let s = QueerAlgebra::new(n).unwrap();
            for l in [&[1][..], &[2], &[2, 1], &[3, 1], &[4, 2], &[1, -1], &[3, 2]] {
                let mut l = l.to_vec();
                l.resize(n, 0);
                l.sort_by(|a, b| b.cmp(a));
                let v = Poly::x(&s.from_partition(&l).unwrap());
                let mut steps = v.clone();
                for m in (1..n).rev() {
                    let (u, t) = (QueerAlgebra::new(m + 1).unwrap(), QueerAlgebra::new(m).unwrap());
                    steps = u.restrict(&steps, &t).unwrap();
                    assert_eq!(steps, s.restrict(&v, &t).unwrap());
                    assert_eq!(count(&t, &steps), count(&s, &v));
                }
            }
        }
        // Schur P-functions of [2] in one variable less: P_2 + 2 x P_1 + 2 x².
        let (s, t) = (QueerAlgebra::new(3).unwrap(), QueerAlgebra::new(2).unwrap());
        let p = s.restrict(&Poly::x(&s.from_partition(&[2]).unwrap()), &t).unwrap();
        let two = Integer::from(2);
        let want = Poly::x(&t.from_partition(&[2]).unwrap()).add(&Poly::monomial(two.clone(), &t.from_partition(&[1]).unwrap())).unwrap().add(&Poly::monomial(two, &[0, 0])).unwrap();
        assert_eq!(p, want);
        // S^λ of the defining module of sl(n|n).
        for n in 2..=3 {
            let (s, t) = (SuperAlgebra::sl(n, n).unwrap(), QueerAlgebra::new(n).unwrap());
            let (v, w) = (Poly::x(&defining(&s)), Poly::x(&t.from_partition(&[1]).unwrap()));
            for l in [&[1][..], &[2], &[1, 1], &[2, 1], &[3], &[2, 2]] {
                let p = s.plethysm(l, &v).unwrap();
                let (top, _) = p.terms().next().unwrap();
                assert_eq!(t.restrict_from_sl(&s, top).unwrap(), t.plethysm(l, &w).unwrap(), "{n} {l:?}");
            }
        }
    }
}
