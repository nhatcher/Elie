//! The queer superalgebra `q(n)`: the matrices `(A B; B A)` of `gl(n|n)`.
//!
//! It has no invariant even form and no Cartan matrix, and its odd part is a
//! second copy of `gl(n)`, so it does not fit [`SuperAlgebra`](super::SuperAlgebra).
//!
//! **Weights** are those of the even part `gl(n)` = `A(n-1) T1`, the last
//! coordinate being the trace. In the usual coordinates `(λ_1, .., λ_n)`
//! ([`QueerAlgebra::to_partition`]) the irreducible modules with integral
//! weights correspond to `λ_1 ≥ .. ≥ λ_n` in which only 0 may be repeated.
//!
//! **Parity.** The highest weight *space* has dimension `2^⌈l/2⌉`, where `l`
//! is the number of non-zero `λ_i`: it is an irreducible module of a Clifford
//! algebra. Modules that differ by exchanging even and odd are identified
//! here; for odd `l` they are isomorphic anyway.

use crate::error::{check_len, invalid, LieError, Result};
use crate::group::{Group, LieType};
use crate::integer::Integer;
use crate::poly::{Poly, PolyAccumulator};
use crate::rep;
use crate::Entry;
use std::collections::{BTreeMap, HashMap};
use std::fmt;

/// Largest `n`. The work grows like `2^n` times the number of terms.
pub const MAX_QUEER_N: usize = 12;

/// The superalgebra `q(n)`.
#[derive(Clone, PartialEq, Eq)]
pub struct QueerAlgebra {
    n: usize,
    even: Group,
}

/// A combination of irreducible characters of `gl(k)`.
type Schur = HashMap<Vec<Entry>, Integer>;

impl QueerAlgebra {
    pub fn new(n: usize) -> Result<QueerAlgebra> {
        if !(1..=MAX_QUEER_N).contains(&n) {
            return invalid(format!("q(n) is available for 1 <= n <= {MAX_QUEER_N}."));
        }
        let torus = Group::torus(1);
        let even = if n == 1 { torus } else { Group::simple(LieType::A, n - 1)?.product(&torus) };
        Ok(QueerAlgebra { n, even })
    }

    pub fn n(&self) -> usize {
        self.n
    }

    /// The even part `gl(n)`, as `A(n-1) T1`.
    pub fn even_part(&self) -> &Group {
        &self.even
    }

    /// Dimensions of the even and odd parts.
    pub fn dimensions(&self) -> (usize, usize) {
        (self.n * self.n, self.n * self.n)
    }

    /// The weight `(λ_1, .., λ_n)`, which need not be dominant; missing
    /// components are 0.
    pub fn from_partition(&self, lambda: &[Entry]) -> Result<Vec<Entry>> {
        if lambda.len() > self.n {
            return invalid(format!("{self} has weights with at most {} components.", self.n));
        }
        let mut l = lambda.to_vec();
        l.resize(self.n, 0);
        let mut v = l.windows(2).map(|w| w[0].checked_sub(w[1]).ok_or(LieError::Overflow)).collect::<Result<Vec<_>>>()?;
        v.push(l.iter().try_fold(0, |s: Entry, &x| s.checked_add(x)).ok_or(LieError::Overflow)?);
        Ok(v)
    }

    /// The components `(λ_1, .., λ_n)` of a weight. Fails if they are not
    /// integers.
    pub fn to_partition(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        check_len(self.n, v.len())?;
        // λ_k = λ_n + v_k + .. + v_{n-1}, with sum v_n.
        let mut l = vec![0i128; self.n];
        for k in (0..self.n - 1).rev() {
            l[k] = l[k + 1] + v[k] as i128;
        }
        let rest = v[self.n - 1] as i128 - l.iter().sum::<i128>();
        if rest % self.n as i128 != 0 {
            return invalid(format!("This is not a weight of gl({}): its components are not integers.", self.n));
        }
        l.iter().map(|x| Entry::try_from(x + rest / self.n as i128).map_err(|_| LieError::Overflow)).collect()
    }

    /// Whether the irreducible module with highest weight `v` is
    /// finite-dimensional.
    pub fn is_finite_dimensional(&self, v: &[Entry]) -> Result<bool> {
        Ok(self.to_partition(v)?.windows(2).all(|w| w[0] > w[1] || (w[0] == 0 && w[1] == 0)))
    }

    fn highest_weight(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        let l = self.to_partition(v)?;
        if !self.is_finite_dimensional(v)? {
            return invalid(format!("{l:?} is not the highest weight of a finite-dimensional representation of {self}: the components must decrease, and only 0 may be repeated."));
        }
        Ok(l)
    }

    /// Whether `λ_i + λ_j ≠ 0` for all `i < j`.
    pub fn is_typical(&self, v: &[Entry]) -> Result<bool> {
        Ok(is_typical(&self.highest_weight(v)?))
    }

    /// Dimension `2^⌈l/2⌉` of the highest weight space.
    pub fn highest_weight_space_dim(&self, v: &[Entry]) -> Result<Integer> {
        Ok(clifford_dim(&self.highest_weight(v)?))
    }

    /// Whether the module is isomorphic to itself with even and odd
    /// exchanged by an odd automorphism ("type Q"): `l` is odd.
    pub fn is_type_q(&self, v: &[Entry]) -> Result<bool> {
        Ok(self.highest_weight(v)?.iter().filter(|&&x| x != 0).count() % 2 == 1)
    }

    /// The irreducible module as a module of `gl(n)`, even and odd vectors
    /// together.
    ///
    /// Known for polynomial modules (all `λ_i ≥ 0`), whose character is
    /// `2^⌈l/2⌉` times the Schur P-function of `λ` (Sergeev), their duals (all
    /// `λ_i ≤ 0`), typical modules (Penkov), and the adjoint one.
    pub fn branch(&self, v: &[Entry]) -> Result<Poly> {
        let l = self.highest_weight(v)?;
        let c = clifford_dim(&l);
        let p = if l.iter().all(|&x| x >= 0) || is_typical(&l) {
            schur_p(&l)?
        } else if l.iter().all(|&x| x <= 0) {
            schur_p(&dual(&l))?.into_iter().map(|(e, c)| (dual(&e), c)).collect()
        } else if v == self.adjoint_weight() {
            Schur::from([(l, Integer::ONE)])
        } else {
            return invalid(format!("The character of the representation {l:?} of {self} is not implemented: it is atypical, and its components have both signs."));
        };
        let mut out = PolyAccumulator::new(self.n);
        for (e, m) in &p {
            out.add_term(&self.from_partition(e)?, &(m * &c));
        }
        Ok(out.into_poly())
    }

    /// Dimension of the irreducible module.
    pub fn dim(&self, v: &[Entry]) -> Result<Integer> {
        self.branch(v)?.terms().try_fold(Integer::ZERO, |d, (e, c)| Ok(d + rep::dim(&self.even, e)? * c))
    }

    /// Superdimension: 0 except for the trivial module. If `μ_i ≠ 0`, the odd
    /// partner of `h_i` is invertible on the weight space of `μ`, so only
    /// weight 0 could contribute. It does not occur in polynomial modules, and
    /// the character formula for typical ones is a multiple of the
    /// superdimension of the Clifford module, which is 0. In general this is a
    /// theorem of Cheng.
    pub fn sdim(&self, v: &[Entry]) -> Result<Integer> {
        let l = self.highest_weight(v)?;
        Ok(if l.iter().all(|&x| x == 0) { Integer::ONE } else { Integer::ZERO })
    }

    /// Composition factors of a module given by its restriction to the even
    /// part. Fails if it is not one, or if the character of a factor is not
    /// known (see [`QueerAlgebra::branch`]).
    pub fn composition_factors(&self, p: &Poly) -> Result<Poly> {
        let not_a_module = || LieError::InvalidArgument(format!("This is not the restriction of a representation of {self}."));
        // In lexicographic order of the λ, the largest is a highest weight.
        let mut todo = BTreeMap::new();
        for (e, c) in p.terms() {
            todo.insert(self.to_partition(e)?, c.clone());
        }
        let mut out = Vec::new();
        while let Some((top, c)) = todo.pop_last() {
            let v = self.from_partition(&top)?;
            let d = clifford_dim(&top);
            if c.is_negative() || !c.rem_trunc(&d)?.is_zero() || !self.is_finite_dimensional(&v)? {
                return Err(not_a_module());
            }
            let c = c.div_trunc(&d)?;
            for (e, m) in self.branch(&v)?.terms() {
                let e = self.to_partition(e)?;
                if e != top {
                    let x = todo.remove(&e).unwrap_or(Integer::ZERO) - &c * m;
                    if !x.is_zero() {
                        todo.insert(e, x);
                    }
                }
            }
            out.push((v, c));
        }
        Poly::from_terms(self.n, out)
    }

    /// Restriction to the even part of a sum of irreducible modules.
    pub fn branch_poly(&self, p: &Poly) -> Result<Poly> {
        p.terms().try_fold(Poly::zero(self.n), |t, (v, c)| t.add_scaled(&self.branch(v)?, c))
    }

    /// Composition factors of the tensor product of two modules given by
    /// theirs, up to exchange of even and odd. For polynomial modules, and
    /// for duals of polynomial ones, the product is their direct sum
    /// (Sergeev); in general it need not be.
    pub fn tensor(&self, p: &Poly, q: &Poly) -> Result<Poly> {
        self.composition_factors(&rep::tensor(&self.even, &self.branch_poly(p)?, &self.branch_poly(q)?)?)
    }

    /// The highest weight `(1, 0, .., 0, -1)`.
    fn adjoint_weight(&self) -> Vec<Entry> {
        let mut l = vec![0; self.n];
        l[0] += 1;
        l[self.n - 1] -= 1;
        self.from_partition(&l).expect("small")
    }

    /// Composition factors of the adjoint module: for `n ≥ 2` a module of
    /// dimension `2n²-2` and the trivial one twice (the identity, and the
    /// quotient by the kernel of the odd trace).
    pub fn adjoint(&self) -> Poly {
        let trivial = Poly::monomial(Integer::from(2), &vec![0; self.n]);
        if self.n == 1 { trivial } else { trivial.add(&Poly::x(&self.adjoint_weight())).expect("same length") }
    }
}

fn is_typical(l: &[Entry]) -> bool {
    l.iter().enumerate().all(|(i, &x)| l[i + 1..].iter().all(|&y| x as i128 + y as i128 != 0))
}

fn clifford_dim(l: &[Entry]) -> Integer {
    Integer::from(1i64 << l.iter().filter(|&&x| x != 0).count().div_ceil(2))
}

fn dual(l: &[Entry]) -> Vec<Entry> {
    l.iter().rev().map(|x| -x).collect()
}

/// `Σ_w w(x^λ ∏ (x_i + x_j)/(x_i - x_j))` in Schur functions, the product
/// being over `i < j` with `λ_i`, `λ_j` not both 0 and the sum over `S_n`
/// modulo permutations of the zeros. For `λ ≥ 0` this is the Schur
/// P-function.
///
/// The variables are added one at a time, from the last. With `x_1` new and
/// `g` symmetric in the others, `x_1^a ∏(1 + x_j/x_1) g` is the sum of
/// `x_1^{a-k} e_k g`; the product with `e_k` adds vertical strips, and the
/// symmetrisation of `x_1^b s_ν` is `s_{(b,ν)}`, straightened.
fn schur_p(l: &[Entry]) -> Result<Schur> {
    let mut zeros = 0;
    if l.last() == Some(&0) {
        zeros = l.iter().filter(|&&x| x == 0).count();
    }
    let mut p = Schur::from([(vec![0; zeros], Integer::ONE)]);
    for &a in l[..l.len() - zeros].iter().rev() {
        let mut next = Schur::new();
        for (mu, c) in &p {
            for strip in 0u32..1 << mu.len() {
                let nu: Vec<Entry> = mu.iter().enumerate().map(|(i, &x)| x + (strip >> i & 1) as Entry).collect();
                if nu.windows(2).any(|w| w[0] < w[1]) {
                    continue;
                }
                if let Some((e, negative)) = straighten(a.checked_sub(strip.count_ones() as Entry).ok_or(LieError::Overflow)?, nu) {
                    let x = next.entry(e).or_insert(Integer::ZERO);
                    *x = if negative { &*x - c } else { &*x + c };
                }
            }
        }
        next.retain(|_, c| !c.is_zero());
        p = next;
    }
    Ok(p)
}

/// `s_{(b,ν)} = ± s_e` with `e` dominant, or 0; `ν` is dominant.
fn straighten(mut b: Entry, nu: Vec<Entry>) -> Option<(Vec<Entry>, bool)> {
    let mut e = Vec::with_capacity(nu.len() + 1);
    let mut placed = false;
    let mut negative = false;
    for x in nu {
        if !placed {
            // s_(.., b, x, ..) = -s_(.., x-1, b+1, ..).
            if b >= x {
                e.push(b);
                placed = true;
            } else if b + 1 == x {
                return None;
            } else {
                e.push(x - 1);
                b += 1;
                negative = !negative;
                continue;
            }
        }
        e.push(x);
    }
    if !placed {
        e.push(b);
    }
    Some((e, negative))
}

impl fmt::Display for QueerAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "q({})", self.n)
    }
}

impl fmt::Debug for QueerAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

#[cfg(test)]
#[path = "queer_tests.rs"]
mod tests;
