//! Root vectors, and verification of constructed modules.

use super::module::SuperModule;
use super::weights::pair;
use super::{common_denominator, SuperAlgebra};
use crate::entry;
use crate::error::{invalid, Result};
use crate::integer::Integer;
use crate::matrix::vec_to_string;
use crate::rational::Rational;
use crate::representation::Check;
use crate::sparse::SparseMatrix;
use crate::Entry;

/// Up to this dimension the Casimir element is computed as a matrix; beyond,
/// it is applied to two fixed vectors.
const CASIMIR_FULL_DIM: usize = 1000;

/// A matrix and whether it is odd.
type Graded<'a> = (&'a SparseMatrix, bool);

/// `xy - yx`, or `xy + yx` when both are odd.
fn bracket((x, px): Graded, (y, py): Graded) -> Result<SparseMatrix> {
    let (xy, yx) = (x.mul(y)?, y.mul(x)?);
    if px && py { xy.add(&yx) } else { xy.sub(&yx) }
}

impl SuperModule {
    /// The matrices `(e_α, f_α)` for the positive root `α`. For a simple root
    /// they are the generators; otherwise `e_α = [e_i, e_{α-α_i}]` and
    /// `f_α = [f_i, f_{α-α_i}]` for the smallest possible `i`, with the
    /// bracket of the superalgebra. (They are not normalised further: for
    /// non-simple roots `[e_α, f_α]` is a multiple of `h_α`.)
    fn root_vectors(&self, alpha: &[Entry]) -> Result<(SparseMatrix, SparseMatrix)> {
        let s = &self.algebra;
        if let Some(i) = (0..s.rank()).find(|&i| *alpha == entry::unit_vec(s.rank(), i)) {
            return Ok((self.e[i].clone(), self.f[i].clone()));
        }
        for i in 0..s.rank() {
            let mut rest = alpha.to_vec();
            rest[i] -= 1;
            if s.is_positive_root(&rest) {
                let (e, f) = self.root_vectors(&rest)?;
                let (p, q) = (i == s.odd_node(), s.is_odd(&rest));
                return Ok((bracket((&self.e[i], p), (&e, q))?, bracket((&self.f[i], p), (&f, q))?));
            }
        }
        invalid(format!("Internal error: {} is not a root of {s}.", vec_to_string(alpha)))
    }

    /// The matrix of a root vector for the root `alpha` (in simple roots,
    /// positive or negative), an iterated bracket of generators.
    pub fn root_vector(&self, alpha: &[Entry]) -> Result<SparseMatrix> {
        crate::error::check_len(self.algebra.rank(), alpha.len())?;
        let negative = alpha.iter().any(|&x| x < 0);
        let positive = if negative { entry::neg_vec(alpha)? } else { alpha.to_vec() };
        if !self.algebra.is_positive_root(&positive) {
            return invalid(format!("{} is not a root of {}.", vec_to_string(alpha), self.algebra));
        }
        let (e, f) = self.root_vectors(&positive)?;
        Ok(if negative { f } else { e })
    }

    /// Verify the module: the defining relations, the Serre relations and
    /// their analogues for superalgebras, the restriction to the even part,
    /// the supertraces and the Casimir element.
    pub fn verify(&self) -> Result<Vec<Check>> {
        let s = &self.algebra;
        let r = s.rank();
        let odd = s.odd_node();
        let mut checks = Vec::new();
        let mut check = |name: &str, passed: bool| checks.push(Check { name: name.to_string(), passed });

        // The dimension.
        if s.is_typical(&self.highest_weight)? {
            check("typical: the dimension is given by Kac's formula", s.typical_dim(&self.highest_weight)? == Integer::from(self.dim()));
        }
        let restriction = s.module_restriction(self)?;
        let (even, odd_dim) = s.graded_dims(&restriction)?;
        check("the even part acts with a consistent character", even == Integer::from((0..self.dim()).filter(|&v| !self.is_odd(v)).count()) && even + odd_dim == Integer::from(self.dim()));

        let h: Vec<SparseMatrix> = (0..r).map(|i| self.h(i)).collect::<Result<_>>()?;
        let mut ok = true;
        for i in 0..r {
            for j in 0..r {
                let c = bracket((&self.e[i], i == odd), (&self.f[j], j == odd))?;
                ok &= if i == j { c == h[i] } else { c.is_zero() };
            }
        }
        check("[e_i, f_j] = δ_ij h_i (an anticommutator for the odd node)", ok);

        // α_j(h_i), with the scaled h.
        let scale = super::module::scales(s, self.odd_scale);
        let cartan = s.cartan();
        let mut ok = true;
        for i in 0..r {
            for j in 0..r {
                let a = cartan[j][i].mul(&scale[i]).to_integer().expect("scaled to integers").to_entry()?;
                ok &= h[i].commutator(&self.e[j])? == self.e[j].scale(a)?;
                ok &= h[i].commutator(&self.f[j])? == self.f[j].scale(-a)?;
            }
        }
        check("[h_i, e_j] = α_j(h_i) e_j and [h_i, f_j] = -α_j(h_i) f_j", ok);
        check("Serre relations", self.serre_relations(&cartan)?);

        let mut ok = true;
        for x in &h {
            let str = x.triples().try_fold(0, |t, (v, _, c)| entry::add(t, if self.is_odd(v) { -c } else { c }))?;
            ok &= str == 0;
        }
        check("the h_i have supertrace 0", ok);

        let (brackets, casimir) = self.casimir()?;
        check("[e_α, f_α] is a multiple of h_α for every root α", brackets);
        check("the Casimir element is a scalar", casimir);
        Ok(checks)
    }

    /// The relations between the `e_i` alone, and between the `f_i` alone.
    fn serre_relations(&self, cartan: &[Vec<Rational>]) -> Result<bool> {
        let s = &self.algebra;
        let r = s.rank();
        let o = s.odd_node();
        let isotropic = s.gram()[o][o].is_zero();
        for x in [&self.e, &self.f] {
            let generator = |i: usize| (&x[i], i == o);
            for i in 0..r {
                if i == o && isotropic {
                    // e_o² = 0, and e_o commutes with its non-neighbours.
                    if !x[o].mul(&x[o])?.is_zero() {
                        return Ok(false);
                    }
                    for j in (0..r).filter(|&j| j != o && s.gram()[o][j].is_zero()) {
                        if !bracket(generator(o), generator(j))?.is_zero() {
                            return Ok(false);
                        }
                    }
                    continue;
                }
                for j in (0..r).filter(|&j| j != i) {
                    // (ad e_i)^{1 - α_j(h_i)} e_j = 0
                    let times = 1 - cartan[j][i].to_integer().expect("an integer").to_entry()?;
                    let (mut y, mut parity) = (x[j].clone(), j == o);
                    for _ in 0..times {
                        y = bracket(generator(i), (&y, parity))?;
                        parity ^= i == o;
                    }
                    if !y.is_zero() {
                        return Ok(false);
                    }
                }
            }
            // The relation of degree four around an isotropic node whose
            // neighbours j, k satisfy (α_j, α_o) = -(α_o, α_k):
            // [[e_j, e_o], [e_o, e_k]] = 0.
            for j in (0..r).filter(|_| isotropic) {
                for k in j + 1..r {
                    let (a, b) = (&s.gram()[j][o], &s.gram()[o][k]);
                    if j == o || k == o || a.is_zero() || !a.add(b).is_zero() || !s.gram()[j][k].is_zero() {
                        continue;
                    }
                    let (y, z) = (bracket(generator(j), generator(o))?, bracket(generator(o), generator(k))?);
                    if !bracket((&y, true), (&z, true))?.is_zero() {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }

    /// Let `c_α` be the number with `[e_α, f_α] = c_α t_α`, where `t_α` acts
    /// on weight `μ` as `(μ, α)`. The Casimir element is a scalar exactly
    /// when `Σ_{α>0} f_α e_α / c_α`, over even and odd roots, acts on
    /// weight `λ-ν` as `(λ+ρ, ν) - (ν, ν)/2`. Returns whether the `c_α`
    /// exist and whether this holds.
    fn casimir(&self) -> Result<(bool, bool)> {
        let s = &self.algebra;
        let n = self.dim();
        let pairings = self.spaces.iter().map(|sp| s.pairings(&sp.weight)).collect::<Result<Vec<_>>>()?;
        let mut terms: Vec<(Rational, SparseMatrix, SparseMatrix)> = Vec::new();
        for alpha in s.positive_even_roots().iter().chain(s.positive_odd_roots()) {
            let (e, f) = self.root_vectors(alpha)?;
            let p = s.is_odd(alpha);
            let Some(d) = bracket((&e, p), (&f, p))?.as_diagonal() else { return Ok((false, false)) };
            let t: Vec<Rational> = pairings.iter().map(|x| pair(x, alpha)).collect();
            let Some(v) = (0..n).find(|&v| !t[self.space_of[v]].is_zero()) else {
                // t_α = 0: only on the trivial module.
                if e.is_zero() && f.is_zero() {
                    continue;
                }
                return Ok((false, false));
            };
            let c = Rational::from(d[v]).div(&t[self.space_of[v]])?;
            if c.is_zero() || (0..n).any(|v| Rational::from(d[v]) != t[self.space_of[v]].mul(&c)) {
                return Ok((false, false));
            }
            terms.push((Rational::ONE.div(&c)?, e, f));
        }
        let top = s.shifted_pairings(&self.highest_weight)?;
        let scalars: Vec<Rational> = self.spaces.iter().map(|sp| pair(&top, &sp.below).sub(&s.form(&sp.below, &sp.below).mul(&super::q(1, 2)))).collect();
        // Everything times a common denominator.
        let m = Rational::from(common_denominator(terms.iter().map(|t| &t.0).chain(&scalars)));
        let int = |x: &Rational| x.mul(&m).to_integer().expect("a multiple of the denominator").to_entry();
        let expected = self.space_of.iter().map(|&u| int(&scalars[u])).collect::<Result<Vec<_>>>()?;
        if n <= CASIMIR_FULL_DIM {
            let mut sum = SparseMatrix::zero(n, n);
            for (c, e, f) in &terms {
                sum = sum.add(&f.mul(e)?.scale(int(c)?)?)?;
            }
            return Ok((true, sum == SparseMatrix::diagonal(&expected)));
        }
        let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
        for _ in 0..2 {
            let x: Vec<Entry> = (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                    ((seed >> 33) % 201) as Entry - 100
                })
                .collect();
            let mut sum = vec![0; n];
            for (c, e, f) in &terms {
                entry::add_scaled_to(&mut sum, int(c)?, &f.mul_vec(&e.mul_vec(&x)?)?)?;
            }
            for v in 0..n {
                if sum[v] != entry::mul(expected[v], x[v])? {
                    return Ok((true, false));
                }
            }
        }
        Ok((true, true))
    }
}

impl SuperAlgebra {
    /// Whether `v` is a positive root.
    pub fn is_positive_root(&self, v: &[Entry]) -> bool {
        self.positive_even_roots().iter().chain(self.positive_odd_roots()).any(|r| r == v)
    }

    /// The eigenvalue `(λ, λ+2ρ)` of the quadratic Casimir element on the
    /// irreducible module with highest weight `v`, for the form in which
    /// [`SuperAlgebra::gram`] is given. Not defined for `sl(n|n)`, whose form
    /// is degenerate.
    pub fn casimir(&self, v: &[Entry]) -> Result<Rational> {
        self.check_weight(v)?;
        if self.is_degenerate() {
            return invalid(format!("The invariant form of {self} is degenerate."));
        }
        // λ = Σ x_i α_i with (λ, α_i) known.
        let p = self.pairings(v)?;
        let x = super::coordinates(self.gram(), &p).expect("the form is non-degenerate");
        // (λ, λ+2ρ) = Σ x_i ((λ, α_i) + (α_i, α_i))
        Ok(x.iter().enumerate().fold(Rational::ZERO, |s, (i, xi)| s.add(&xi.mul(&p[i].add(&self.gram()[i][i])))))
    }
}
