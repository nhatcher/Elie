//! Characters of irreducible modules, as modules of the even part.
//!
//! A module is described by its decomposition under `G0`, graded by parity:
//! a polynomial in the weights of `G0` with one more coordinate, the
//! *degree*. For type I this is the number of odd simple roots below the
//! highest weight (the ℤ-grading of the algebra); for type II only its parity
//! is preserved by `G0`, and the degree is 0 or 1.

use super::module::SuperModule;
use super::{Family, SuperAlgebra};
use crate::error::{invalid, Result};
use crate::group::Group;
use crate::integer::Integer;
use crate::poly::{Poly, PolyAccumulator};
use crate::rep;
use crate::Entry;

/// Largest dimension of a module constructed in order to find its character.
pub const MAX_CONSTRUCTED_DIM: usize = 20_000;

/// Largest number of terms of the product over the odd roots.
const MAX_PRODUCT_TERMS: usize = 2_000_000;

impl SuperAlgebra {
    /// The even part times a one-dimensional torus, whose weight is the
    /// degree.
    pub(crate) fn graded_even_part(&self) -> Group {
        self.even_part().product(&Group::torus(1))
    }

    pub(crate) fn degree(&self, n: Entry) -> Entry {
        if self.is_type_one() { n } else { n.rem_euclid(2) }
    }

    /// The irreducible module with highest weight `v` as a module of the even
    /// part: the terms are its highest weights followed by the degree (even
    /// for even vectors; the highest weight vector has degree 0).
    pub fn graded_restriction(&self, v: &[Entry]) -> Result<Poly> {
        self.check_highest_weight(v)?;
        if let Family::Sl { .. } = self.family() {
            return self.sl_restriction(v);
        }
        let atypical = self.atypical_roots(v)?;
        if atypical.is_empty() || (atypical.len() == 1 && self.is_type_one()) {
            return self.formula_restriction(v, atypical.first().map(Vec::as_slice));
        }
        if matches!(self.family(), Family::Osp { .. }) {
            return self.osp_restriction(v);
        }
        self.module_restriction(&SuperModule::new(self, v, MAX_CONSTRUCTED_DIM)?)
    }

    /// `alt_dom(X^v ∏_β (1 + X^{-β}))` over the positive odd roots other than
    /// `omit`: the character of a typical module or, for type I, of a singly
    /// atypical one with `omit` its atypical root.
    pub(crate) fn formula_restriction(&self, v: &[Entry], omit: Option<&[Entry]>) -> Result<Poly> {
        let mut p = Poly::x(&[v, &[0]].concat());
        for b in self.positive_odd_roots().iter().filter(|b| Some(b.as_slice()) != omit) {
            let w = self.root_weight(b)?;
            let lowered = p.map_terms(p.nvars(), |e| {
                let mut x: Vec<Entry> = e.iter().zip(&w).map(|(a, b)| a - b).collect();
                x.push(self.degree(e[e.len() - 1] + 1));
                Ok(x)
            })?;
            p = p.add(&lowered)?;
            if p.len() > MAX_PRODUCT_TERMS {
                return invalid(format!("{self} has too many odd roots to compute this character."));
            }
        }
        rep::alt_dom(&self.graded_even_part(), &p)
    }

    /// The restriction of a constructed module.
    pub fn module_restriction(&self, m: &SuperModule) -> Result<Poly> {
        let odd = self.odd_node();
        let mut acc = PolyAccumulator::new(self.rank() + 1);
        for sp in m.weight_spaces().iter().filter(|sp| self.even_part().is_dominant(&sp.weight)) {
            acc.add_term(&[sp.weight.as_slice(), &[self.degree(sp.below[odd])]].concat(), &Integer::from(sp.dim));
        }
        rep::decomp(&self.graded_even_part(), &acc.into_poly())
    }

    /// Forget the degree of a graded polynomial.
    pub(crate) fn forget_degree(&self, p: &Poly) -> Result<Poly> {
        p.map_terms(self.rank(), |e| Ok(e[..e.len() - 1].to_vec()))
    }

    /// The irreducible module with highest weight `v` restricted to the even
    /// part.
    pub fn branch(&self, v: &[Entry]) -> Result<Poly> {
        self.forget_degree(&self.graded_restriction(v)?)
    }

    /// The even (`odd = false`) or odd vectors of the irreducible module, as
    /// a module of the even part; the highest weight vector is even.
    pub fn branch_parity(&self, v: &[Entry], odd: bool) -> Result<Poly> {
        let p = self.graded_restriction(v)?;
        let part = p.terms().filter(|(e, _)| (e[e.len() - 1].rem_euclid(2) == 1) == odd).map(|(e, c)| (e.to_vec(), c.clone()));
        self.forget_degree(&Poly::from_terms(self.rank() + 1, part.collect::<Vec<_>>())?)
    }

    /// Dimensions of the even and odd vectors of a graded module.
    pub(crate) fn graded_dims(&self, p: &Poly) -> Result<(Integer, Integer)> {
        let (mut even, mut odd) = (Integer::ZERO, Integer::ZERO);
        for (e, c) in p.terms() {
            let d = rep::dim(self.even_part(), &e[..e.len() - 1])? * c;
            if e[e.len() - 1].rem_euclid(2) == 0 { even += d } else { odd += d }
        }
        Ok((even, odd))
    }

    /// The dimension of the irreducible module with highest weight `v`.
    pub fn dim(&self, v: &[Entry]) -> Result<Integer> {
        self.check_highest_weight(v)?;
        if self.is_typical(v)? {
            return self.typical_dim(v);
        }
        let (even, odd) = self.graded_dims(&self.graded_restriction(v)?)?;
        Ok(even + odd)
    }

    /// The superdimension of the irreducible module with highest weight `v`,
    /// the highest weight vector being even. It is 0 for typical modules,
    /// except those of `osp(1|2n)`.
    pub fn sdim(&self, v: &[Entry]) -> Result<Integer> {
        self.check_highest_weight(v)?;
        if self.is_typical(v)? && self.positive_odd_roots().iter().any(|b| self.form(b, b).is_zero()) {
            return Ok(Integer::ZERO);
        }
        let (even, odd) = self.graded_dims(&self.graded_restriction(v)?)?;
        Ok(even - odd)
    }
}
