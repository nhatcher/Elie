//! Weights: Kac–Dynkin labels, finite-dimensionality, atypicality and the
//! dimension of typical modules.

use super::{coordinates, label_factor, SuperAlgebra};
use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::integer::Integer;
use crate::matrix::vec_to_string;
use crate::rational::Rational;
use crate::Entry;

impl SuperAlgebra {
    /// Check the length of a weight.
    pub fn check_weight(&self, v: &[Entry]) -> Result<()> {
        check_len(self.rank(), v.len())
    }

    /// The Kac–Dynkin labels of a weight in the distinguished system:
    /// `2(λ, α_i)/(α_i, α_i)` for the even (and non-isotropic odd) nodes,
    /// `(λ, α_i)` for the isotropic one.
    pub fn kac_labels(&self, v: &[Entry]) -> Result<Vec<Rational>> {
        self.check_weight(v)?;
        let v = super::rationals(v);
        Ok(self.label_rows().iter().map(|row| super::dot(row, &v)).collect())
    }

    /// The weight with the given Kac–Dynkin labels. Fails when its
    /// coordinates are not integers.
    pub fn from_kac_labels(&self, labels: &[Rational]) -> Result<Vec<Entry>> {
        check_len(self.rank(), labels.len())?;
        let rows = self.label_rows();
        let columns: Vec<Vec<Rational>> = (0..self.rank()).map(|k| rows.iter().map(|r| r[k].clone()).collect()).collect();
        let v = coordinates(&columns, labels).expect("the labels determine the weight");
        if let Some(x) = v.iter().find(|x| !x.is_integer()) {
            let toral = self.is_type_one() && v.iter().take(self.rank() - 1).all(Rational::is_integer);
            return Err(LieError::InvalidArgument(if toral {
                format!("These labels have charge {x}/{}; use a charge unit that is a multiple of {}.", self.charge_unit(), x.mul(&Rational::from(self.charge_unit())).denom())
            } else {
                format!("These labels are not those of an integral weight of the even part ({}).", v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", "))
            }));
        }
        v.iter().map(|x| x.to_integer().expect("checked").to_entry()).collect()
    }

    /// `(λ, α_i)` for the simple roots.
    pub(crate) fn pairings(&self, v: &[Entry]) -> Result<Vec<Rational>> {
        let labels = self.kac_labels(v)?;
        Ok(labels.iter().enumerate().map(|(i, a)| a.div(&label_factor(&self.gram()[i][i])).expect("non-zero")).collect())
    }

    /// `(λ+ρ, α_i)`, with `ρ = ρ_0 - ρ_1`, for which `(ρ, α_i) = (α_i, α_i)/2`.
    pub(crate) fn shifted_pairings(&self, v: &[Entry]) -> Result<Vec<Rational>> {
        let half = super::q(1, 2);
        Ok(self.pairings(v)?.iter().enumerate().map(|(i, x)| x.add(&self.gram()[i][i].mul(&half))).collect())
    }

    /// The highest weight, in the simple root system reached by the odd
    /// reflections `chain`, of the irreducible module with distinguished
    /// highest weight `v`.
    fn reflected_highest_weight(&self, v: &[Entry], chain: &[Vec<Entry>]) -> Result<Vec<Entry>> {
        let mut v = v.to_vec();
        for a in chain {
            if !pair(&self.pairings(&v)?, a).is_zero() {
                entry::sub_from(&mut v, &self.root_weight(a)?)?;
            }
        }
        Ok(v)
    }

    /// Whether the irreducible module with highest weight `v` is
    /// finite-dimensional.
    pub fn is_finite_dimensional(&self, v: &[Entry]) -> Result<bool> {
        self.check_weight(v)?;
        if !self.even_part().is_dominant(v) {
            return Ok(false);
        }
        // V(λ) is finite-dimensional when, for every simple root β of the
        // even part, f_β acts nilpotently; that is decided by the highest
        // weight for a system in which β or β/2 is simple.
        for (k, b) in self.even_simple_roots().iter().enumerate() {
            let (chain, _) = self.chain_to(b)?;
            if !chain.is_empty() && self.reflected_highest_weight(v, &chain)?[k] < 0 {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Check that `v` is the highest weight of a finite-dimensional module.
    pub fn check_highest_weight(&self, v: &[Entry]) -> Result<()> {
        if self.is_finite_dimensional(v)? {
            Ok(())
        } else {
            invalid(format!("{} is not the highest weight of a finite-dimensional module of {self}.", vec_to_string(v)))
        }
    }

    /// The isotropic positive roots `β` with `(λ+ρ, β) = 0`.
    pub fn atypical_roots(&self, v: &[Entry]) -> Result<Vec<Vec<Entry>>> {
        let p = self.shifted_pairings(v)?;
        Ok(self.positive_odd_roots().iter().filter(|b| self.form(b, b).is_zero() && pair(&p, b).is_zero()).cloned().collect())
    }

    /// The degree of atypicality: the largest number of mutually orthogonal
    /// roots among [`SuperAlgebra::atypical_roots`]. (The Dictionary counts
    /// all of those roots instead; both are 0 for the same weights.)
    pub fn atypicality(&self, v: &[Entry]) -> Result<usize> {
        fn largest(s: &SuperAlgebra, roots: &[Vec<Entry>]) -> usize {
            let Some((first, rest)) = roots.split_first() else { return 0 };
            let orthogonal: Vec<Vec<Entry>> = rest.iter().filter(|r| s.form(first, r).is_zero()).cloned().collect();
            let with = 1 + largest(s, &orthogonal);
            if orthogonal.len() == rest.len() { with } else { with.max(largest(s, rest)) }
        }
        Ok(largest(self, &self.atypical_roots(v)?))
    }

    /// Whether the module is typical.
    pub fn is_typical(&self, v: &[Entry]) -> Result<bool> {
        Ok(self.atypical_roots(v)?.is_empty())
    }

    /// Kac's dimension formula for a typical finite-dimensional module:
    /// `2^{|Δ1+|} ∏_{α even > 0} (λ+ρ, α)/(ρ_0, α)`.
    pub fn typical_dim(&self, v: &[Entry]) -> Result<Integer> {
        self.check_highest_weight(v)?;
        if !self.is_typical(v)? {
            return invalid(format!("{} is atypical.", vec_to_string(v)));
        }
        let p = self.shifted_pairings(v)?;
        let two_rho0 = self.positive_even_roots().iter().try_fold(vec![0; self.rank()], |s, r| entry::add_vec(&s, r))?;
        let mut d = Rational::from(Integer::from(2).pow(&Integer::from(self.positive_odd_roots().len() as Entry))?);
        for a in self.positive_even_roots() {
            d = d.mul(&pair(&p, a).mul(&Rational::from(2))).div(&self.form(&two_rho0, a))?;
        }
        d.to_integer().ok_or_else(|| LieError::InvalidArgument("Internal error: a dimension is not an integer.".into()))
    }

    /// The highest root as a weight: the highest weight of the adjoint
    /// module (for `sl(n|n)`, of its simple quotient by the centre).
    pub fn adjoint(&self) -> Vec<Entry> {
        let height = |r: &Vec<Entry>| r.iter().sum::<Entry>();
        let top = self.positive_even_roots().iter().chain(self.positive_odd_roots()).max_by_key(|r| height(r)).expect("there are roots");
        self.root_weight(top).expect("a root has small coordinates")
    }
}

/// `Σ r_i p_i`: the pairing of a root with a weight given by its pairings
/// with the simple roots.
pub(crate) fn pair(p: &[Rational], root: &[Entry]) -> Rational {
    p.iter().zip(root).filter(|&(_, &r)| r != 0).fold(Rational::ZERO, |s, (x, &r)| s.add(&x.mul(&Rational::from(r))))
}
