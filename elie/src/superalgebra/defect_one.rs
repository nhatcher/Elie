//! Characters of atypical modules of `D(2,1;α)`, `F(4)` and `G(3)`.
//!
//! In these superalgebras isotropic roots are never orthogonal to each
//! other, unless proportional, so the atypicality is at most 1. Let
//! `(λ+ρ, β) = 0` for the positive odd root `β`, and
//!
//! `E = alt_dom(X^λ ∏_γ (1 + X^{-γ}))`, over all positive odd roots,
//! `F = alt_dom(X^λ ∏_{γ≠β} (1 + X^{-γ}))`.
//!
//! The even part has a factor `sl(2)` whose root is not a simple root of the
//! superalgebra; let `s` be its reflection. Some highest weights come in pairs
//! `λ' < λ` with `λ+ρ = s(λ'+ρ)`. Then `E = L(λ) - L(λ')`,
//! `F = L(λ) + L(λ')` for `λ`, and `F = 2 L(λ')` for `λ'`. For all other
//! weights `F = L(λ)`. See L. Martirosyan, arXiv:1309.0418, theorem 2.6, and
//! `SUPERALGEBRAS.md` for a correction.

use super::weights::pair;
use super::SuperAlgebra;
use crate::error::{LieError, Result};
use crate::poly::Poly;
use crate::rep;
use crate::Entry;

impl SuperAlgebra {
    /// `alt_dom(X^λ ∏ (1 + X^{-γ}))` over the given odd roots, graded.
    fn odd_product(&self, v: &[Entry], roots: &[&Vec<Entry>]) -> Result<Poly> {
        let mut p = Poly::x(&[v, &[0]].concat());
        for b in roots {
            let w = self.root_weight(b)?;
            let lowered = p.map_terms(p.nvars(), |e| {
                let mut x: Vec<Entry> = e.iter().zip(&w).map(|(a, b)| a - b).collect();
                x.push(1 - e[e.len() - 1]);
                Ok(x)
            })?;
            p = p.add(&lowered)?;
        }
        rep::alt_dom(&self.graded_even_part(), &p)
    }

    /// The highest weight `λ'` with `λ'+ρ = s(λ+ρ)`, if there is one.
    pub(super) fn mirror_weight(&self, v: &[Entry]) -> Result<Option<Vec<Entry>>> {
        // The label of ρ is 1 - (sum over the odd roots)/2.
        let mut sum = 0;
        for b in self.positive_odd_roots() {
            sum += self.root_weight(b)?[0];
        }
        let mut w = v.to_vec();
        w[0] = sum - 2 - v[0];
        Ok((w[0] >= 0 && self.is_finite_dimensional(&w)?).then_some(w))
    }

    /// [`SuperAlgebra::graded_restriction`] for an atypical module of
    /// `D(2,1;α)`, `F(4)` or `G(3)`.
    pub(crate) fn defect_one_restriction(&self, v: &[Entry]) -> Result<Poly> {
        let error = || LieError::InvalidArgument("Internal error: the formula for this character fails.".into());
        let shifted = self.shifted_pairings(v)?;
        let odd: Vec<&Vec<Entry>> = self.positive_odd_roots().iter().collect();
        let beta = *odd.iter().find(|b| self.form(b, b).is_zero() && pair(&shifted, b).is_zero()).ok_or_else(error)?;
        let rest: Vec<&Vec<Entry>> = odd.iter().filter(|b| **b != beta).copied().collect();
        let mut p = self.odd_product(v, &rest)?;
        if self.mirror_weight(v)?.is_some_and(|w| w[0] < v[0]) {
            p = p.add(&self.odd_product(v, &odd)?)?;
        }
        // The highest weight occurs once.
        let j = p.coef_of(&[v, &[0]].concat())?;
        if j.is_zero() || p.terms().any(|(_, c)| !c.rem_trunc(&j).is_ok_and(|r| r.is_zero())) {
            return Err(error());
        }
        p.div_integer(&j)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::superalgebra::SuperModule;

    /// The atypical weights with labels up to `max`.
    fn atypical_weights(s: &SuperAlgebra, max: Entry) -> Vec<Vec<Entry>> {
        let mut out = Vec::new();
        let mut v = vec![0; s.rank()];
        loop {
            if s.is_finite_dimensional(&v).unwrap() && s.atypicality(&v).unwrap() == 1 {
                out.push(v.clone());
            }
            let Some(i) = v.iter().position(|&x| x < max) else { return out };
            v[i] += 1;
            v[..i].fill(0);
        }
    }

    fn check(s: &SuperAlgebra, v: &[Entry], dim: usize) {
        let p = s.defect_one_restriction(v).unwrap();
        let (a, b) = s.graded_dims(&p).unwrap();
        assert_eq!((a + b).to_i64(), Some(dim as i64), "{s} {v:?}");
        let m = SuperModule::new(s, v, dim).unwrap();
        assert_eq!(s.module_restriction(&m).unwrap(), p, "{s} {v:?}");
    }

    #[test]
    fn formula_matches_constructed_modules() {
        std::thread::scope(|t| {
            for (name, max, limit, count) in [("D(2,1;1/2)", 5, 300, 14), ("D(2,1;2/3)", 6, 300, 10), ("D(2,1;-3/2)", 5, 300, 12), ("D(2,1;3)", 5, 300, 10), ("D(2,1;1)", 5, 300, 27), ("F(4)", 4, 600, 4), ("G(3)", 5, 400, 5)] {
                t.spawn(move || {
                    let s: SuperAlgebra = name.parse().unwrap();
                    let mut n = 0;
                    for v in atypical_weights(&s, max) {
                        let (a, b) = s.graded_dims(&s.defect_one_restriction(&v).unwrap()).unwrap();
                        let dim = (a + b).to_i64().unwrap() as usize;
                        if dim <= limit {
                            check(&s, &v, dim);
                            n += 1;
                        }
                    }
                    assert!(n >= count, "{name}: {n}");
                });
            }
        });
    }

    /// Weights in pairs and others, with their dimensions.
    fn check_larger(name: &str, list: &[(&[Entry], usize)]) {
        let s: SuperAlgebra = name.parse().unwrap();
        std::thread::scope(|t| {
            for &(v, d) in list {
                let s = &s;
                t.spawn(move || {
                    check(s, v, d);
                    println!("{s} {v:?}: dimension {d}");
                });
            }
        });
    }

    #[test]
    #[ignore = "slow"]
    fn larger_constructed_modules_f4() {
        check_larger("F(4)", &[(&[6, 0, 0, 0], 769), (&[3, 0, 0, 1], 756), (&[4, 1, 0, 0], 1036), (&[2, 0, 2, 0], 3392), (&[4, 0, 1, 0], 5883)]);
    }

    /// (`[3,0,2]`, dimension 6335, overflows in the construction.)
    #[test]
    #[ignore = "slow"]
    fn larger_constructed_modules_g3() {
        check_larger("G(3)", &[(&[3, 0, 1], 1185), (&[2, 0, 2], 1407), (&[5, 1, 0], 2114), (&[6, 1, 0], 2814), (&[4, 2, 0], 3710)]);
    }

    /// The product over all odd roots is `L(λ) - L(λ')` for two weights in a
    /// pair, in either order, and 0 for a weight equal to its mirror image.
    /// So the formula (2) of Martirosyan fails for the smaller weight.
    #[test]
    fn euler_characteristics_of_pairs() {
        for (name, max) in [("D(2,1;1/2)", 5), ("D(2,1;1)", 5), ("F(4)", 6), ("G(3)", 6)] {
            let s: SuperAlgebra = name.parse().unwrap();
            let odd: Vec<&Vec<Entry>> = s.positive_odd_roots().iter().collect();
            let mut pairs = 0;
            for v in atypical_weights(&s, max) {
                let Some(w) = s.mirror_weight(&v).unwrap() else { continue };
                // The parity of the highest weight vector of L(λ') in L(λ).
                let shift = (v[0] - w[0]).rem_euclid(2);
                let other = s.defect_one_restriction(&w).unwrap();
                let flip = |x: Entry| {
                    other.map_terms(other.nvars(), |e| {
                        let mut e = e.to_vec();
                        let last = e.len() - 1;
                        e[last] = (e[last] + x) % 2;
                        Ok(e)
                    })
                };
                let expected = s.defect_one_restriction(&v).unwrap().sub(&flip(shift).unwrap()).unwrap();
                assert_eq!(s.odd_product(&v, &odd).unwrap(), expected, "{name} {v:?}");
                pairs += (w != v) as usize;
            }
            assert!(pairs >= 2, "{name}: {pairs}");
        }
    }

    /// `D(2,1;1)` is `osp(4|2)`, whose characters are computed in another way.
    #[test]
    fn agrees_with_osp() {
        let s: SuperAlgebra = "D(2,1;1)".parse().unwrap();
        let osp: SuperAlgebra = "osp(4|2)".parse().unwrap();
        let weights = atypical_weights(&s, 14);
        assert!(weights.len() > 100);
        for v in weights {
            let p = s.defect_one_restriction(&v).unwrap();
            let p = p.map_terms(4, |e| Ok(vec![e[1], e[2], e[0], e[3]])).unwrap();
            assert_eq!(p, osp.graded_restriction(&[v[1], v[2], v[0]]).unwrap(), "{v:?}");
        }
    }

    /// Martirosyan, theorems 2.3 and 2.4: the superdimension is, up to sign,
    /// the dimension of a module of `sl(3)` or `sl(2)` for the weights in
    /// pairs, and twice that for the others.
    #[test]
    fn superdimensions() {
        for (name, max) in [("F(4)", 6), ("G(3)", 7)] {
            let s: SuperAlgebra = name.parse().unwrap();
            let weights = atypical_weights(&s, max);
            assert!(weights.len() > 40);
            for v in weights {
                let p = s.defect_one_restriction(&v).unwrap();
                assert!(p.terms().all(|(_, c)| c.is_positive()), "{name} {v:?}");
                let (a, b) = s.graded_dims(&p).unwrap();
                let d = (a - b).to_i64().unwrap().abs();
                let paired = s.mirror_weight(&v).unwrap().filter(|w| *w != v);
                if let Some(w) = &paired {
                    let (a, b) = s.graded_dims(&s.defect_one_restriction(w).unwrap()).unwrap();
                    assert_eq!((a - b).to_i64().unwrap().abs(), d, "{name} {v:?}");
                }
                let good = match (name, paired.is_some()) {
                    ("F(4)", true) => (1..60).any(|a| a * a * a == d),
                    ("F(4)", false) => (1..200).any(|a| (1..200).any(|b| a * b * (a + b) == d)),
                    (_, true) => d % 2 == 1,
                    _ => d > 0 && d % 4 == 2,
                };
                assert!(good, "{name} {v:?}: {d}");
            }
        }
    }
}
