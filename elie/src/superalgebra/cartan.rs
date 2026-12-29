//! The Lie superalgebras of Cartan type `W(n)`, `S(n)`, `S~(n)` and `H(n)`.
//!
//! `W(n)` consists of the derivations `Σ f_i D_i` of the Grassmann algebra
//! `Λ(n)` in `ξ_1, .., ξ_n`; `S(n)` of those with divergence 0, `S~(n)` (`n`
//! even) of those that preserve the volume form with density `1 + ξ_1..ξ_n`,
//! and `H(n)` of Hamiltonian ones. Except for `S~(n)` they are graded,
//! `g = g_{-1} + g_0 + g_1 + ..`, with `g_{-1}` spanned by the `D_i`. The even
//! part is not reductive; its place is taken by `g_0`: `gl(n)`, `sl(n)`,
//! `sl(n)` and `so(n)`.
//!
//! **Modules.** `L(λ)` is the irreducible module in which the vectors killed
//! by `g_1 + g_2 + ..` form the irreducible `g_0`-module with highest weight
//! `λ`. It is the quotient of the *Kac module* `K(λ) = Λ(g_{-1}) ⊗ V(λ)`, and
//! equal to it for *typical* `λ`. The composition factors of the others were
//! found by Bernstein and Leites, Shapovalov and Serganova. The *degree* of a
//! vector is the number of `D_i` below the top.
//!
//! For `S~(n)`, `K(0)` has two irreducible quotients, so the definition does
//! not work for the two chains of atypical weights. Its atypical modules are
//! those of `W(n)`, restricted, and they are labelled by the weights there:
//! see [`CartanAlgebra::graded_restriction`].

use super::powers::{graded_adams, Functor};
use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::group::{Group, LieType};
use crate::integer::Integer;
use crate::poly::{Poly, PolyAccumulator};
use crate::rep;
use crate::Entry;
use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::str::FromStr;

/// The series of algebras of Cartan type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CartanKind {
    W,
    S,
    /// `S~(n)`, a deformation of `S(n)` without grading.
    SDeformed,
    H,
}

/// Largest `n`.
pub const MAX_CARTAN_N: usize = 16;

/// Largest `a` for the atypical weights `a ε_1`, `-a ε_n`: their characters
/// are sums of `a` terms.
const MAX_CHAIN: Entry = 500;

/// A Lie superalgebra of Cartan type.
#[derive(Clone, PartialEq, Eq)]
pub struct CartanAlgebra {
    kind: CartanKind,
    n: usize,
    zero: Group,
}

/// Where a highest weight lies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Position {
    Typical,
    /// `a ε_1`, `a ≥ 0`; for `W(n)`, `a ε_1 + ε_1 + .. + ε_n`.
    Up(Entry),
    /// `-a ε_n`, `a ≥ 1`; for `W(n)` also `a = 0`.
    Down(Entry),
}

impl CartanAlgebra {
    pub fn new(kind: CartanKind, n: usize) -> Result<CartanAlgebra> {
        let (least, name) = match kind {
            CartanKind::W => (2, "W(n)"),
            CartanKind::S => (3, "S(n)"),
            CartanKind::SDeformed => (4, "S~(n)"),
            CartanKind::H => (5, "H(n)"),
        };
        if kind == CartanKind::SDeformed && n % 2 == 1 {
            return invalid("S~(n) exists for even n only.");
        }
        if kind == CartanKind::H && n == 4 {
            return invalid("H(4) is sl(2|2) modulo its centre; use sl(2|2), with weights of charge 0.");
        }
        if !(least..=MAX_CARTAN_N).contains(&n) {
            return invalid(format!("{name} is available for {least} <= n <= {MAX_CARTAN_N}."));
        }
        let zero = match kind {
            CartanKind::W => Group::simple(LieType::A, n - 1)?.product(&Group::torus(1)),
            CartanKind::S | CartanKind::SDeformed => Group::simple(LieType::A, n - 1)?,
            CartanKind::H => Group::simple(if n % 2 == 1 { LieType::B } else { LieType::D }, n / 2)?,
        };
        Ok(CartanAlgebra { kind, n, zero })
    }

    pub fn kind(&self) -> CartanKind {
        self.kind
    }

    pub fn n(&self) -> usize {
        self.n
    }

    /// The subalgebra `g_0`: `gl(n)` as `A(n-1) T1` (the last coordinate of
    /// weights is the trace), `sl(n)`, or `so(n)`.
    pub fn degree_zero(&self) -> &Group {
        &self.zero
    }

    /// The dimension of `g_j`, `j ≥ -1` (for `S~(n)`, of the associated
    /// graded algebra `S(n)`).
    pub fn component_dim(&self, j: Entry) -> usize {
        let n = self.n as Entry;
        let c = |k: Entry| if (0..=n).contains(&k) { (0..k).fold(1usize, |b, i| b * (n - i) as usize / (i + 1) as usize) } else { 0 };
        if j < -1 {
            return 0;
        }
        match self.kind {
            CartanKind::W => self.n * c(j + 1),
            CartanKind::S | CartanKind::SDeformed => self.n * c(j + 1) - if j < n { c(j) } else { 0 },
            CartanKind::H => if j <= n - 3 { c(j + 2) } else { 0 },
        }
    }

    /// Dimensions of the even and the odd part.
    pub fn dimensions(&self) -> (usize, usize) {
        let sum = |start: Entry| (start..self.n as Entry).step_by(2).map(|j| self.component_dim(j)).sum();
        (sum(0), sum(-1))
    }

    /// Check that `v` is the highest weight of a finite-dimensional module.
    pub fn check_highest_weight(&self, v: &[Entry]) -> Result<()> {
        check_len(self.zero.rank(), v.len())?;
        self.zero.check_dominant(v)?;
        if self.kind == CartanKind::W {
            self.last_component(v)?;
        }
        Ok(())
    }

    /// For `W(n)`: the component `λ_n`, when all are integers.
    fn last_component(&self, v: &[Entry]) -> Result<Entry> {
        let rest = v[..self.n - 1].iter().enumerate().try_fold(v[self.n - 1], |s, (i, &a)| entry::sub(s, entry::mul(a, i as Entry + 1)?))?;
        if rest % self.n as Entry != 0 {
            return invalid(format!("{} is not an integral weight of gl({}): the last coordinate is the trace.", crate::matrix::vec_to_string(v), self.n));
        }
        Ok(rest / self.n as Entry)
    }

    /// The weight of `W(n)` with components `λ_1, .., λ_n`; missing ones
    /// are 0.
    pub fn from_partition(&self, l: &[Entry]) -> Result<Vec<Entry>> {
        if self.kind != CartanKind::W {
            return invalid("Weights are given by n components for W(n) only.");
        }
        if l.len() > self.n {
            return invalid(format!("A weight of {self} has {} components.", self.n));
        }
        let mut l = l.to_vec();
        l.resize(self.n, 0);
        let mut v: Vec<Entry> = l.windows(2).map(|x| entry::sub(x[0], x[1])).collect::<Result<_>>()?;
        v.push(l.iter().try_fold(0, |s, &x| entry::add(s, x))?);
        Ok(v)
    }

    /// The components `λ_1, .., λ_n` of a weight of `W(n)`.
    pub fn to_partition(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        if self.kind != CartanKind::W {
            return invalid("Weights are given by n components for W(n) only.");
        }
        check_len(self.n, v.len())?;
        let mut l = vec![self.last_component(v)?; self.n];
        for i in (0..self.n - 1).rev() {
            l[i] = entry::add(l[i + 1], v[i])?;
        }
        Ok(l)
    }

    fn position(&self, v: &[Entry]) -> Result<Position> {
        self.check_highest_weight(v)?;
        // Labels of multiples of ε_1 and -ε_n.
        let semisimple = &v[..self.zero.ss_rank()];
        let r = semisimple.len();
        let up = semisimple[1..].iter().all(|&x| x == 0);
        let down = self.kind != CartanKind::H && semisimple[..r - 1].iter().all(|&x| x == 0);
        let a = if up { semisimple[0] } else { semisimple[r - 1] };
        let position = match self.kind {
            CartanKind::W => match self.last_component(v)? {
                // With n = 2, ε_1 is also -ε_n up to the trace.
                1 if up => Position::Up(semisimple[0]),
                l if down && l == -semisimple[r - 1] => Position::Down(-l),
                _ => Position::Typical,
            },
            _ if up => Position::Up(a),
            _ if down => Position::Down(a),
            _ => Position::Typical,
        };
        if let Position::Up(a) | Position::Down(a) = position
            && a > MAX_CHAIN
        {
            return invalid(format!("The character of this atypical representation is a sum of {a} terms; the limit is {MAX_CHAIN}."));
        }
        Ok(position)
    }

    /// Whether the Kac module `K(v)` is irreducible.
    pub fn is_typical(&self, v: &[Entry]) -> Result<bool> {
        Ok(self.position(v)? == Position::Typical)
    }

    /// `g_0` times a torus whose weight is the degree.
    fn graded_group(&self) -> Group {
        self.zero.product(&Group::torus(1))
    }

    /// `Λ^k(g_{-1})` as a module of `g_0`, for all `k`, graded by `k`.
    fn exterior(&self) -> Poly {
        let (n, r) = (self.n, self.zero.rank());
        let mut terms = Vec::new();
        for k in 0..=n {
            let mut w = vec![0; r + 1];
            w[r] = k as Entry;
            match self.kind {
                CartanKind::H => {
                    let j = k.min(n - k);
                    let half = n / 2;
                    if n % 2 == 1 {
                        if j == half { w[j - 1] = 2 } else if j > 0 { w[j - 1] = 1 }
                    } else if j == half {
                        // Two summands.
                        let mut other = w.clone();
                        other[half - 2] = 2;
                        terms.push((other, Integer::ONE));
                        w[half - 1] = 2;
                    } else if j == half - 1 {
                        w[half - 2] = 1;
                        w[half - 1] = 1;
                    } else if j > 0 {
                        w[j - 1] = 1;
                    }
                }
                _ => {
                    // Dual of Λ^k of the defining module.
                    if (1..n).contains(&k) {
                        w[n - k - 1] = 1;
                    }
                    if self.kind == CartanKind::W {
                        w[r - 1] = -(k as Entry);
                    }
                }
            }
            terms.push((w, Integer::ONE));
        }
        Poly::from_terms(r + 1, terms).expect("small")
    }

    /// The Kac module as a graded module of `g_0`: highest weights followed
    /// by the degree.
    pub fn kac_module(&self, v: &[Entry]) -> Result<Poly> {
        self.check_highest_weight(v)?;
        rep::tensor(&self.graded_group(), &self.exterior(), &Poly::x(&[v, &[0]].concat()))
    }

    /// `a ε_1` or `-a ε_n` as a weight of `g_0`; `shift` is the multiple of
    /// `ε_1 + .. + ε_n` to add for `W(n)`.
    fn multiple(&self, up: bool, a: Entry, shift: Entry) -> Vec<Entry> {
        let mut v = vec![0; self.zero.rank()];
        v[if up { 0 } else { self.zero.ss_rank() - 1 }] = a;
        if self.kind == CartanKind::W {
            v[self.n - 1] = if up { a } else { -a } + shift * self.n as Entry;
        }
        v
    }

    /// The irreducible module with highest weight `v` as a graded module of
    /// `g_0`.
    ///
    /// Composition factors of the Kac modules, with the degrees of their
    /// tops:
    ///
    /// * `W(n)`, with `Ξ = ε_1 + .. + ε_n`: `K(-a ε_n) = L(-a ε_n) +
    ///   L(-(a+1) ε_n)[1]` for `a ≥ 0`, `K(Ξ + a ε_1) = L(Ξ + a ε_1) +
    ///   L(Ξ + (a-1) ε_1)[1]` for `a ≥ 1`, and `K(Ξ) = L(Ξ) + L(0)[n]`.
    /// * `S(n)`: the same modulo `Ξ`, except that `L(Ξ)` and `L(-ε_n)` of
    ///   `W(n)`, of dimension `2^n - 1`, are not irreducible any more: each is
    ///   a trivial module and the module `L(-ε_n)` of `S(n)`.
    /// * `S~(n)`: modules of `W(n)` stay irreducible. `L(a ε_1)`, `a ≥ 1`, and
    ///   `L(-a ε_n)` are the restrictions of `L(Ξ + a ε_1)` and `L(-a ε_n)`.
    /// * `H(n)`: `K(0) = L(0) + L(ε_1)[1] + L(0)[n]`, and for `a ≥ 1`
    ///   `K(a ε_1) = L(a ε_1) + L((a+1) ε_1)[1] + L((a-1) ε_1)[1] + L(a ε_1)[2]`,
    ///   with `L(0)[1] + L(0)[n-1]` in place of the third for `a = 1`.
    pub fn graded_restriction(&self, v: &[Entry]) -> Result<Poly> {
        let r = self.zero.rank();
        let position = self.position(v)?;
        let trivial = |d: Entry| {
            let mut w = vec![0; r + 1];
            w[r] = d;
            Poly::x(&w)
        };
        let shift = |p: &Poly, d: Entry| -> Result<Poly> {
            p.map_terms(r + 1, |e| {
                let mut e = e.to_vec();
                e[r] += d;
                Ok(e)
            })
        };
        // The kernel of K(top) → L(top), with its top moved to degree 0.
        let below = |k: &Poly, l: &Poly| -> Result<Poly> { shift(&k.sub(l)?, -1) };
        let n = self.n as Entry;
        match (self.kind, position) {
            (_, Position::Typical) => self.kac_module(v),
            (CartanKind::W | CartanKind::SDeformed, Position::Down(a)) => {
                let mut l = trivial(0);
                for b in 0..a {
                    l = below(&self.kac_module(&self.multiple(false, b, 0))?, &l)?;
                }
                Ok(l)
            }
            (CartanKind::SDeformed, Position::Up(0)) => Ok(trivial(0)),
            (CartanKind::W | CartanKind::SDeformed, Position::Up(a)) => {
                let mut l = self.kac_module(&self.multiple(true, 0, 1))?.sub(&trivial(n))?;
                for b in 1..=a {
                    l = self.kac_module(&self.multiple(true, b, 1))?.sub(&shift(&l, 1)?)?;
                }
                Ok(l)
            }
            (CartanKind::S, Position::Up(0)) | (CartanKind::H, Position::Up(0)) => Ok(trivial(0)),
            (CartanKind::S, Position::Down(a)) => {
                // The middle of K(0).
                let middle = below(&self.kac_module(&self.multiple(false, 0, 0))?, &trivial(0).add(&trivial(n))?)?;
                let mut l = middle;
                for b in 1..a {
                    let mut k = self.kac_module(&self.multiple(false, b, 0))?;
                    if b == 1 {
                        k = k.sub(&trivial(n - 1))?;
                    }
                    l = below(&k, &l)?;
                }
                Ok(l)
            }
            (CartanKind::S, Position::Up(a)) => {
                let middle = below(&self.kac_module(&self.multiple(false, 0, 0))?, &trivial(0).add(&trivial(n))?)?;
                let mut l = self.kac_module(&self.multiple(true, 1, 0))?.sub(&trivial(1))?.sub(&shift(&middle, 2)?)?;
                for b in 2..=a {
                    l = self.kac_module(&self.multiple(true, b, 0))?.sub(&shift(&l, 1)?)?;
                }
                Ok(l)
            }
            (CartanKind::H, Position::Up(a)) => {
                let mut before = trivial(0);
                let mut l = below(&self.kac_module(&self.multiple(true, 0, 0))?, &trivial(0).add(&trivial(n))?)?;
                for b in 1..a {
                    let other = if b == 1 { trivial(1).add(&trivial(n - 1))? } else { shift(&before, 1)? };
                    let next = below(&self.kac_module(&self.multiple(true, b, 0))?, &l.add(&shift(&l, 2)?)?.add(&other)?)?;
                    before = std::mem::replace(&mut l, next);
                }
                Ok(l)
            }
            (CartanKind::H, Position::Down(_)) => unreachable!("so(n) has no such chain"),
        }
    }

    fn forget_degree(&self, p: &Poly) -> Result<Poly> {
        p.map_terms(self.zero.rank(), |e| Ok(e[..e.len() - 1].to_vec()))
    }

    /// The irreducible module as a module of `g_0`.
    pub fn branch(&self, v: &[Entry]) -> Result<Poly> {
        self.forget_degree(&self.graded_restriction(v)?)
    }

    /// Its vectors of degree `d` (for `S~(n)`, where only `d` modulo `n` is
    /// defined, the degree in the module of `W(n)`).
    pub fn branch_degree(&self, v: &[Entry], d: Entry) -> Result<Poly> {
        let p = self.graded_restriction(v)?;
        let part = p.terms().filter(|(e, _)| e[e.len() - 1] == d).map(|(e, c)| (e.to_vec(), c.clone()));
        self.forget_degree(&Poly::from_terms(p.nvars(), part.collect::<Vec<_>>())?)
    }

    fn graded_dims(&self, v: &[Entry]) -> Result<(Integer, Integer)> {
        let (mut even, mut odd) = (Integer::ZERO, Integer::ZERO);
        for (e, c) in self.graded_restriction(v)?.terms() {
            let d = rep::dim(&self.zero, &e[..e.len() - 1])? * c;
            if e[e.len() - 1] % 2 == 0 { even += d } else { odd += d }
        }
        Ok((even, odd))
    }

    /// Dimension of the irreducible module.
    pub fn dim(&self, v: &[Entry]) -> Result<Integer> {
        self.graded_dims(v).map(|(a, b)| a + b)
    }

    /// Its superdimension; the vectors of the top are even.
    pub fn sdim(&self, v: &[Entry]) -> Result<Integer> {
        self.graded_dims(v).map(|(a, b)| a - b)
    }

    /// The highest weight of the adjoint module.
    pub fn adjoint(&self) -> Vec<Entry> {
        match self.kind {
            CartanKind::W => {
                let mut l = vec![1; self.n];
                l[self.n - 1] = 0;
                self.from_partition(&l).expect("small")
            }
            CartanKind::S | CartanKind::SDeformed => self.multiple(false, 2, 0),
            CartanKind::H => self.multiple(true, 1, 0),
        }
    }

    /// The composition factors, with the degrees of their tops, of a graded
    /// module of `g_0` that is the restriction of a module. For `S~(n)` the
    /// degrees are ignored.
    pub fn composition_factors(&self, p: &Poly) -> Result<Poly> {
        if self.kind == CartanKind::SDeformed {
            return self.factors_without_degree(p);
        }
        let r = self.zero.rank();
        let not_a_module = || LieError::InvalidArgument(format!("This is not the restriction of a module of {self}."));
        // Vectors of the smallest degree belong to tops.
        let mut todo: BTreeMap<(Entry, Vec<Entry>), Integer> = p.terms().map(|(e, c)| ((e[r], e[..r].to_vec()), c.clone())).collect();
        let mut known: HashMap<Vec<Entry>, Poly> = HashMap::new();
        let mut out = Vec::new();
        while let Some(((d, v), c)) = todo.pop_first() {
            if c.is_negative() {
                return Err(not_a_module());
            }
            if !known.contains_key(&v) {
                known.insert(v.clone(), self.graded_restriction(&v)?);
            }
            for (e, m) in known[&v].terms().filter(|(e, _)| e[r] > 0) {
                let key = (e[r] + d, e[..r].to_vec());
                let x = todo.remove(&key).unwrap_or(Integer::ZERO) - &c * m;
                if !x.is_zero() {
                    todo.insert(key, x);
                }
            }
            out.push(([&v[..], &[d]].concat(), c));
        }
        Poly::from_terms(r + 1, out)
    }

    /// For `S~(n)`. Let `h` be the sum of the positive coroots. The largest
    /// value of `h` on `K(ν)` is taken at the weight `ν + ω`, `ω` the middle
    /// fundamental weight, only. It follows that `ν + ω` has the largest
    /// value in `L(ν)` for typical `ν` and `ν = a ε_1`, `a ≥ 1`, and in
    /// `L(-(a+1) ε_n)` for `ν = -a ε_n`, `a ≥ 0`. So the largest weights
    /// of the irreducible modules are all different.
    fn factors_without_degree(&self, p: &Poly) -> Result<Poly> {
        let r = self.zero.rank();
        let not_a_module = || LieError::InvalidArgument(format!("This is not the restriction of a module of {self}."));
        let level = self.zero.level_vector();
        let height = |v: &[Entry]| v.iter().zip(&level).map(|(&a, &b)| a as i128 * b as i128).sum::<i128>();
        let mut todo: BTreeMap<(i128, Vec<Entry>), Integer> = BTreeMap::new();
        for (e, c) in self.forget_degree(p)?.terms() {
            todo.insert((height(e), e.to_vec()), c.clone());
        }
        let mut out = Vec::new();
        while let Some(((_, top), c)) = todo.pop_last() {
            if c.is_negative() {
                return Err(not_a_module());
            }
            let mut v = top.clone();
            if v.iter().any(|&x| x != 0) {
                v[self.n / 2 - 1] -= 1;
                if v[self.n / 2 - 1] < 0 {
                    return Err(not_a_module());
                }
                if v[..r - 1].iter().all(|&x| x == 0) {
                    v[r - 1] += 1;
                }
            }
            for (e, m) in self.branch(&v)?.terms().filter(|(e, _)| *e != &top[..]) {
                let key = (height(e), e.to_vec());
                let x = todo.remove(&key).unwrap_or(Integer::ZERO) - &c * m;
                if !x.is_zero() {
                    todo.insert(key, x);
                }
            }
            v.push(0);
            out.push((v, c));
        }
        Poly::from_terms(r + 1, out)
    }

    /// A module given by its composition factors, as a graded module of
    /// `g_0`, with all tops in degree 0.
    fn graded_sum(&self, p: &Poly) -> Result<Poly> {
        check_len(self.zero.rank(), p.nvars())?;
        p.terms().try_fold(Poly::zero(self.zero.rank() + 1), |t, (v, c)| t.add_scaled(&self.graded_restriction(v)?, c))
    }

    /// Composition factors of the tensor product of two modules given by
    /// theirs.
    pub fn tensor(&self, p: &Poly, q: &Poly) -> Result<Poly> {
        let t = rep::tensor(&self.graded_group(), &self.graded_sum(p)?, &self.graded_sum(q)?)?;
        self.forget_degree(&self.composition_factors(&t)?)
    }

    fn functor(&self, f: Functor, p: &Poly) -> Result<Poly> {
        let (g, p) = (self.graded_group(), self.graded_sum(p)?);
        let result = f.apply(&g, |k| graded_adams(&g, k, &p))?;
        self.forget_degree(&self.composition_factors(&result)?)
    }

    /// Composition factors of the symmetric (`alt == false`) or exterior
    /// power of a module given by its own; the tops are even.
    pub fn sym_alt_tensor(&self, alt: bool, n: Entry, p: &Poly) -> Result<Poly> {
        self.functor(Functor::Power { alt, n }, p)
    }

    /// Composition factors of the Schur functor `S^λ` applied to a module.
    pub fn plethysm(&self, lambda: &[Entry], p: &Poly) -> Result<Poly> {
        self.functor(Functor::Schur(lambda), p)
    }

    /// Composition factors of `K(v)`.
    pub fn kac_factors(&self, v: &[Entry]) -> Result<Poly> {
        self.forget_degree(&self.composition_factors(&self.kac_module(v)?)?)
    }

    /// The dual of a module given by its composition factors.
    pub fn contragredient(&self, p: &Poly) -> Result<Poly> {
        let mut acc = PolyAccumulator::new(self.zero.rank() + 1);
        for (v, c) in p.terms() {
            let l = self.graded_restriction(v)?;
            let bottom = l.terms().map(|(e, _)| e[e.len() - 1]).max().unwrap_or(0);
            let dual = l.map_terms(l.nvars(), |e| {
                let (w, d) = e.split_at(e.len() - 1);
                Ok([rep::contragr(&self.zero, w)?, vec![bottom - d[0]]].concat())
            })?;
            acc.add_poly(&dual, c);
        }
        self.forget_degree(&self.composition_factors(&acc.into_poly())?)
    }
}

impl fmt::Display for CartanAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = match self.kind {
            CartanKind::W => "W",
            CartanKind::S => "S",
            CartanKind::SDeformed => "S~",
            CartanKind::H => "H",
        };
        write!(f, "{name}({})", self.n)
    }
}

impl fmt::Debug for CartanAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// Parse `W(3)`, `S(4)`, `S~(4)` or `H(5)`.
impl FromStr for CartanAlgebra {
    type Err = LieError;
    fn from_str(s: &str) -> Result<CartanAlgebra> {
        let bad = || LieError::InvalidArgument(format!("Unknown superalgebra of Cartan type {s:?}; write for example W(3), S(4), S~(4) or H(5)."));
        let t: String = s.chars().filter(|c| !c.is_whitespace()).collect();
        let (name, n) = t.strip_suffix(')').and_then(|t| t.split_once('(')).ok_or_else(bad)?;
        let kind = match name {
            "W" => CartanKind::W,
            "S" => CartanKind::S,
            "S~" => CartanKind::SDeformed,
            "H" => CartanKind::H,
            _ => return Err(bad()),
        };
        CartanAlgebra::new(kind, n.parse().map_err(|_| bad())?)
    }
}

#[cfg(test)]
#[path = "cartan_tests.rs"]
mod tests;
