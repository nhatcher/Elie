//! Composition factors of tensor products.
//!
//! Except for `osp(1|2n)`, finite-dimensional modules need not be sums of
//! irreducible ones. A character still determines the composition factors
//! with their multiplicities, and that is what is computed here.

use super::{coordinates, SuperAlgebra};
use crate::entry;
use crate::error::{invalid, LieError, Result};
use crate::integer::Integer;
use crate::poly::{Poly, PolyAccumulator};
use crate::rational::Rational;
use crate::rep;
use crate::Entry;
use std::collections::{BTreeMap, HashMap};

/// A linear function on graded weights (weight, degree) that decreases when
/// a positive root is subtracted.
struct Height {
    coefficients: Vec<Entry>,
    degree: Entry,
}

impl Height {
    fn new(s: &SuperAlgebra) -> Result<Height> {
        let e = s.simple_root_weights();
        let r = s.rank();
        if s.is_type_one() {
            // The level for the even part, plus enough of the degree: it is
            // the only thing that sees the odd root when m = n.
            let mut coefficients = s.even_part().level_vector();
            coefficients.resize(r, 0);
            let odd = entry::inner(&coefficients, e.row(s.odd_node()))?;
            return Ok(Height { coefficients, degree: -(odd.abs() + 1) });
        }
        // The function with value 1 on every simple root, made integral.
        let columns: Vec<Vec<Rational>> = (0..r).map(|k| (0..r).map(|i| Rational::from(e.get(i, k))).collect()).collect();
        let y = coordinates(&columns, &vec![Rational::ONE; r]).expect("the simple roots are independent");
        let d = Rational::from(super::common_denominator(&y));
        let coefficients = y.iter().map(|x| x.mul(&d).to_integer().expect("integral").to_entry()).collect::<Result<_>>()?;
        Ok(Height { coefficients, degree: 0 })
    }

    fn of(&self, e: &[Entry]) -> i128 {
        let (w, d) = e.split_at(e.len() - 1);
        w.iter().zip(&self.coefficients).map(|(&x, &c)| x as i128 * c as i128).sum::<i128>() + d[0] as i128 * self.degree as i128
    }
}

impl SuperAlgebra {
    /// The composition factors of a module given as a graded module of the
    /// even part (see [`SuperAlgebra::graded_restriction`]), graded by the
    /// degree of their highest weight vectors. Fails if it is not the
    /// restriction of a module.
    pub fn composition_factors(&self, p: &Poly) -> Result<Poly> {
        let height = Height::new(self)?;
        let not_a_module = || LieError::InvalidArgument(format!("This is not the restriction of a module of {self}."));
        let r = self.rank();
        let mut todo: BTreeMap<(i128, Vec<Entry>), Integer> = p.terms().map(|(e, c)| ((height.of(e), e.to_vec()), c.clone())).collect();
        let mut known: HashMap<Vec<Entry>, Poly> = HashMap::new();
        let mut out = Vec::new();
        while let Some(((h, top), c)) = todo.pop_last() {
            if c.is_negative() {
                return Err(not_a_module());
            }
            let (v, degree) = (&top[..r], top[r]);
            if !known.contains_key(v) {
                if !self.is_finite_dimensional(v)? {
                    return Err(not_a_module());
                }
                known.insert(v.to_vec(), self.graded_restriction(v)?);
            }
            for (e, m) in known[v].terms() {
                let mut e = e.to_vec();
                e[r] = self.degree(e[r] + degree);
                if e == top {
                    continue;
                }
                let k = height.of(&e);
                debug_assert!(k < h);
                let key = (k, e);
                let x = todo.remove(&key).unwrap_or(Integer::ZERO) - &c * m;
                if !x.is_zero() {
                    todo.insert(key, x);
                }
            }
            out.push((top, c));
        }
        Poly::from_terms(r + 1, out)
    }

    /// The composition factors of `V(v) ⊗ V(w)`, graded: the last coordinate
    /// of each term is even when the highest weight vector of the factor is
    /// even in the tensor product.
    pub fn graded_tensor(&self, v: &[Entry], w: &[Entry]) -> Result<Poly> {
        let (p, q) = (self.graded_restriction(v)?, self.graded_restriction(w)?);
        let t = rep::tensor(&self.graded_even_part(), &p, &q)?;
        let r = self.rank();
        let t = t.map_terms(r + 1, |e| Ok([&e[..r], &[self.degree(e[r])]].concat()))?;
        self.composition_factors(&t)
    }

    /// The composition factors of the tensor product of two modules, each
    /// given by its own composition factors `Σ c X^λ`.
    pub fn tensor(&self, p: &Poly, q: &Poly) -> Result<Poly> {
        let mut acc = PolyAccumulator::new(self.rank());
        for (v, a) in p.terms() {
            for (w, b) in q.terms() {
                acc.add_poly(&self.forget_degree(&self.graded_tensor(v, w)?)?, &(a * b));
            }
        }
        Ok(acc.into_poly())
    }

    /// Whether a module with these composition factors is certainly their
    /// direct sum: when at most one factor, counted
    /// with multiplicity, is atypical. (Typical modules are projective, so they
    /// split off.)
    pub fn splits(&self, factors: &Poly) -> Result<bool> {
        if factors.nvars() != self.rank() {
            return invalid(format!("Expected a polynomial in {} variables.", self.rank()));
        }
        let mut atypical = Integer::ZERO;
        for (v, c) in factors.terms() {
            if !self.is_typical(v)? {
                atypical += c;
            }
        }
        Ok(atypical <= Integer::ONE)
    }
}
