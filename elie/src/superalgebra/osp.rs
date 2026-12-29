//! Characters of atypical modules of `osp(M|2n)`, `M ≥ 3`, by the algorithm
//! of C. Gruson and V. Serganova, *Cohomology of generalized
//! supergrassmannians and character formulae for basic classical Lie
//! superalgebras* (arXiv:0906.0918), "GS" below.
//!
//! The character of `L(λ)` is a combination of Euler characteristics `E(μ)`,
//! whose characters are known. The coefficients come from paths in a graph of
//! *weight diagrams*.
//!
//! Weights are written `Σ b_j δ_j + Σ a_i ε_i`, in this order. GS use a
//! *mixed* Borel subalgebra, in which the `δ` and `ε` alternate at the end,
//! instead of the distinguished one, in which all `δ` come first.

use super::{coordinates, Family, SuperAlgebra};
use crate::error::{invalid, LieError, Result};
use crate::integer::Integer;
use crate::poly::Poly;
use crate::rational::Rational;
use crate::rep;
use crate::Entry;
use std::collections::BTreeMap;

/// Largest number of terms of the product over the odd roots.
const MAX_PRODUCT_TERMS: usize = 2_000_000;

/// Largest number of steps in the graph of weight diagrams.
const MAX_STEPS: usize = 500_000;

/// A weight diagram without its core symbols outside the tail, which have no
/// effect: how many `×` are at the tail position, and the positions 1, 2, ..
/// of the others, in decreasing order.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Diagram {
    pub places: Vec<Entry>,
    pub tail: usize,
}

impl Diagram {
    /// The number of `×` minus the number of empty places strictly between
    /// two positions (`l_f(s,t)` in GS).
    fn balance(&self, s: Entry, t: Entry) -> Entry {
        2 * self.places.iter().filter(|&&x| s < x && x < t).count() as Entry - (t - s - 1)
    }

    fn has(&self, t: Entry) -> bool {
        self.places.contains(&t)
    }

    /// The diagram with the `×` at `from` moved to the tail or elsewhere.
    fn moved(&self, from: &[Entry], to: Option<Entry>) -> Diagram {
        let mut places: Vec<Entry> = self.places.iter().copied().filter(|x| !from.contains(x)).chain(to).collect();
        places.sort_unstable_by(|a, b| b.cmp(a));
        Diagram { tail: self.tail + from.len() - to.iter().count(), places }
    }

    /// The diagrams from which this one is obtained by a legal or exceptional
    /// move with end `t`, with the parity of the degree of the move (GS,
    /// definitions 5 and 6; the conditions printed there as `l_f(s,r) > 0`
    /// have to be `≥ 0`, as their propositions 2 and 3 show). `core` is the number of core symbols at the
    /// tail position.
    fn sources(&self, t: Entry, core: usize) -> Vec<(Diagram, bool)> {
        let mut out = Vec::new();
        let size = (2 * self.tail + core) as Entry;
        let legal = |s: Entry, extra: Entry| (s + 1..=t).all(|r| extra + self.balance(s, r) >= 0);
        for s in (1..t).filter(|&s| !self.has(s)) {
            if legal(s, 0) {
                out.push((self.moved(&[t], Some(s)), self.balance(s, t) % 2 != 0));
            }
        }
        // From the tail: of two kinds, which are one move if their degrees
        // agree.
        let tail = self.moved(&[t], None);
        if core == 0 && legal(0, 0) {
            out.push((tail.clone(), self.balance(0, t) % 2 != 0));
        }
        if (core > 0 || size > 0) && legal(0, size) {
            out.push((tail, (size + self.balance(0, t)) % 2 != 0));
        }
        // Two from the tail, to s < t. The conditions refer to the diagram
        // before the move, where both places are empty.
        for &s in self.places.iter().filter(|&&s| s < t) {
            let f = self.moved(&[s, t], None);
            let k = size + f.balance(0, s);
            if (0..s).all(|a| f.balance(a, s) <= 0) && k > 0 && k % 2 == 1 && (s + 1..=t).all(|b| f.balance(s, b) >= 0) {
                let odd = f.balance(s, t) % 2 != 0;
                out.push((f, odd));
            }
        }
        out
    }

    /// `[L(λ)] = Σ c_μ [E(μ)]`: `c_μ` is the sum of `(-1)^{length + degree}`
    /// over the paths from `μ` to `λ` whose moves have increasing ends (GS,
    /// theorem 4).
    pub(super) fn euler_expansion(&self, core: usize) -> Result<BTreeMap<Diagram, Integer>> {
        let mut out: BTreeMap<Diagram, Integer> = BTreeMap::new();
        // Backwards from λ. A move decreases the sum of the places, so
        // everything that leads to a state is seen before it.
        let state = |d: Diagram, bound: Entry| (d.places.iter().sum::<Entry>(), bound, d);
        let mut todo = BTreeMap::from([(state(self.clone(), Entry::MAX), Integer::ONE)]);
        let mut steps = 0;
        while let Some(((_, bound, d), c)) = todo.pop_last() {
            for &t in d.places.iter().filter(|&&t| t < bound) {
                for (f, odd) in d.sources(t, core) {
                    let x = todo.entry(state(f, t)).or_insert(Integer::ZERO);
                    *x = if odd { &*x + &c } else { &*x - &c };
                }
            }
            steps += 1;
            if steps > MAX_STEPS {
                return invalid(format!("This character needs more than {MAX_STEPS} steps in the graph of weight diagrams."));
            }
            *out.entry(d).or_insert(Integer::ZERO) += c;
        }
        out.retain(|_, c| !c.is_zero());
        Ok(out)
    }
}

/// `osp(2m+1|2n)` (`odd`) or `osp(2m|2n)`.
struct Osp<'a> {
    s: &'a SuperAlgebra,
    m: usize,
    n: usize,
    odd: bool,
}

/// What stays fixed in a block: the core, and how its diagrams are written.
struct Block {
    /// The `|a_i|` and `b_j` outside the pairs, as positions.
    core_a: Vec<Entry>,
    core_b: Vec<Entry>,
    /// Core symbols at the tail position in the diagrams.
    core: usize,
    /// `osp(2m+1|2n)` without core symbol at the tail position: diagrams are
    /// those of the equivalent block with one. The place 1 stands for a `×`
    /// at the tail with sign `+`, and the others are shifted by one.
    signed: bool,
    /// `osp(2m|2n)`: the last non-zero `a_i` is negative.
    negative: bool,
}

impl Osp<'_> {
    /// `δ_1, .., δ_n, ε_1, .., ε_m` coordinates of a weight.
    fn split(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        let r = self.m + self.n;
        let e = self.s.simple_root_weights();
        let columns: Vec<Vec<Rational>> = (0..r).map(|k| (0..r).map(|i| Rational::from(e.get(k, i))).collect()).collect();
        let c = coordinates(&columns, &super::rationals(v)).expect("the simple roots are a basis");
        let mut x = vec![Rational::ZERO; r];
        for (k, c) in c.iter().enumerate() {
            for (i, s) in self.simple_root(k) {
                x[i] = x[i].add(&c.mul(&Rational::from(s)));
            }
        }
        x.iter().map(|x| x.to_integer().ok_or_else(|| LieError::InvalidArgument("Internal error: an atypical weight is not integral.".into()))?.to_entry()).collect()
    }

    /// The distinguished simple roots in those coordinates.
    fn simple_root(&self, k: usize) -> Vec<(usize, Entry)> {
        let r = self.m + self.n;
        match (k + 1 == r, self.odd) {
            (false, _) => vec![(k, 1), (k + 1, -1)],
            (true, true) => vec![(k, 1)],
            (true, false) => vec![(k - 1, 1), (k, 1)],
        }
    }

    /// The inverse of [`Osp::split`].
    fn join(&self, x: &[Entry]) -> Vec<Entry> {
        let r = self.m + self.n;
        // Twice the coefficients of the simple roots.
        let mut c = Vec::with_capacity(r);
        let mut sum = 0;
        for &y in x {
            sum += 2 * y;
            c.push(sum);
        }
        if !self.odd {
            let (before, last) = (c[r - 2], 2 * x[r - 1]);
            c[r - 2] = (before - last) / 2;
            c[r - 1] = (before + last) / 2;
        }
        let e = self.s.simple_root_weights();
        (0..r).map(|i| (0..r).map(|k| c[k] * e.get(k, i)).sum::<Entry>() / 2).collect()
    }

    /// Whether `ε_i` comes before `δ_j` in the mixed order (0-based), which
    /// is `.. δ ε δ ε` for `osp(2m|2n)` and `.. ε δ ε δ` for
    /// `osp(2m+1|2n)`.
    fn before(&self, i: usize, j: usize) -> bool {
        let (from_end_e, from_end_d) = (self.m - i, self.n - j);
        if self.odd { from_end_e >= from_end_d } else { from_end_e > from_end_d }
    }

    /// Twice `ρ` for the distinguished (`mixed = false`) or mixed order.
    fn double_rho(&self, mixed: bool) -> Vec<Entry> {
        let (m, n) = (self.m as Entry, self.n as Entry);
        let mut x: Vec<Entry> = (0..n).map(|j| 2 * (n - j)).chain((0..m).map(|i| 2 * (m - i) - if self.odd { 1 } else { 2 })).collect();
        for j in 0..self.n {
            x[j] -= self.odd as Entry;
            for i in 0..self.m {
                x[if mixed && self.before(i, j) { self.n + i } else { j }] -= 2;
            }
        }
        x
    }

    /// Twice `λ + ρ` for the mixed order, from the distinguished highest
    /// weight. An odd reflection in `γ` adds `γ` if `(λ+ρ, γ) = 0`, and
    /// nothing otherwise.
    fn mixed(&self, x: &[Entry]) -> Vec<Entry> {
        let mut y: Vec<Entry> = x.iter().zip(self.double_rho(false)).map(|(x, r)| 2 * x + r).collect();
        for i in 0..self.m {
            for j in (0..self.n).rev().filter(|&j| self.before(i, j)) {
                // γ = δ_j - ε_i, with (δ_j, δ_j) = -1.
                if y[j] + y[self.n + i] == 0 {
                    y[j] += 2;
                    y[self.n + i] -= 2;
                }
            }
        }
        y
    }

    /// The diagram of a weight, given by twice `λ + ρ`.
    fn diagram(&self, y: &[Entry]) -> (Block, Diagram) {
        let place = |x: Entry| (x.abs() - self.odd as Entry) / 2;
        let mut core_a = Vec::new();
        let mut core_b: Vec<Entry> = y[..self.n].iter().map(|&x| place(x)).collect();
        let mut pairs = Vec::new();
        for &x in &y[self.n..] {
            match core_b.iter().position(|&b| b == place(x)) {
                Some(j) => pairs.push(core_b.remove(j)),
                None => core_a.push(place(x)),
            }
        }
        let at_tail = core_a.contains(&0) || core_b.contains(&0);
        let mut block = Block {
            core: (at_tail || self.odd) as usize,
            signed: self.odd && !at_tail,
            negative: !self.odd && y[self.n..].iter().any(|&x| x < 0),
            core_a,
            core_b,
        };
        let mut tail = pairs.iter().filter(|&&p| p == 0).count();
        let mut places: Vec<Entry> = pairs.iter().filter(|&&p| p > 0).map(|&p| block.compress(p)).collect();
        // Sign +: a pair (1/2, 1/2), where the others at the tail are
        // (-1/2, 1/2).
        if block.signed && tail > 0 && y[self.n..].contains(&1) {
            tail -= 1;
            places.push(1);
        }
        places.sort_unstable_by(|a, b| b.cmp(a));
        block.core_a.sort_unstable();
        (block, Diagram { places, tail })
    }

    /// Twice `λ + ρ` for a diagram.
    fn weight(&self, b: &Block, d: &Diagram) -> Vec<Entry> {
        let double = |p: Entry| 2 * p + self.odd as Entry;
        let mut minus = d.tail;
        let mut pairs = vec![0; d.tail];
        for &p in &d.places {
            pairs.push(if b.signed && p == 1 { 0 } else { b.expand(p) });
        }
        let mut delta: Vec<Entry> = pairs.iter().chain(&b.core_b).map(|&p| double(p)).collect();
        let mut eps: Vec<Entry> = pairs.iter().chain(&b.core_a).map(|&p| double(p)).collect();
        delta.sort_unstable_by(|a, b| b.cmp(a));
        eps.sort_unstable_by(|a, b| b.cmp(a));
        if self.odd {
            for x in eps.iter_mut().rev() {
                if minus > 0 {
                    *x = -*x;
                    minus -= 1;
                }
            }
        } else if b.negative && let Some(x) = eps.last_mut() {
            *x = -*x;
        }
        [delta, eps].concat()
    }

    /// The positive odd roots (mixed order) of the tail subalgebra with `s`
    /// of the `δ`, or of the whole algebra; only those not in `smaller`.
    fn odd_roots(&self, s: Option<usize>, core: usize) -> Vec<Vec<Entry>> {
        // osp(2s+1|2s), osp(2s|2s), or osp(2s+2|2s) if there is a core
        // symbol at the tail position of osp(2m|2n).
        let deltas = s.unwrap_or(self.n);
        let epsilons = s.map_or(self.m, |s| if s > 0 && !self.odd { s + core } else { s });
        let mut out = Vec::new();
        for j in self.n - deltas..self.n {
            let unit = |i: Option<(usize, Entry)>, sign: Entry| {
                let mut x = vec![0; self.n + self.m];
                x[j] = sign;
                if let Some((i, sign)) = i {
                    x[self.n + i] = sign;
                }
                x
            };
            if self.odd {
                out.push(unit(None, 1));
            }
            for i in self.m - epsilons..self.m {
                if self.before(i, j) {
                    out.extend([unit(Some((i, 1)), 1), unit(Some((i, 1)), -1)]);
                } else {
                    out.extend([unit(Some((i, 1)), 1), unit(Some((i, -1)), 1)]);
                }
            }
        }
        out
    }
}

impl Block {
    fn is_core(&self, p: Entry) -> bool {
        self.core_a.contains(&p) || self.core_b.contains(&p)
    }

    /// The number of a position `p > 0` when core symbols are left out.
    fn compress(&self, p: Entry) -> Entry {
        (1..=p).filter(|&q| !self.is_core(q)).count() as Entry + self.signed as Entry
    }

    fn expand(&self, k: Entry) -> Entry {
        (1..).filter(|&q| !self.is_core(q)).nth((k - self.signed as Entry - 1) as usize).expect("finitely many core symbols")
    }
}

impl SuperAlgebra {
    /// [`SuperAlgebra::graded_restriction`] for an atypical module of
    /// `osp(M|2n)`, `M ≥ 3`.
    pub(crate) fn osp_restriction(&self, v: &[Entry]) -> Result<Poly> {
        let &Family::Osp { m, n } = self.family() else { return invalid(format!("{self} is not osp(M|2n).")) };
        let g = Osp { s: self, m: m / 2, n, odd: m % 2 == 1 };
        let x = g.split(v)?;
        let (block, d) = g.diagram(&g.mixed(&x));
        let rho = g.double_rho(true);
        let parity: Entry = x[..n].iter().sum();
        // The highest weights μ by the length of their tails.
        let mut by_tail: BTreeMap<usize, Vec<(Vec<Entry>, Integer)>> = BTreeMap::new();
        for (d, c) in d.euler_expansion(block.core)? {
            let mu: Vec<Entry> = g.weight(&block, &d).iter().zip(&rho).map(|(y, r)| (y - r) / 2).collect();
            let degree = (parity - mu[..n].iter().sum::<Entry>()).rem_euclid(2);
            by_tail.entry(d.tail).or_default().push(([g.join(&mu), vec![degree]].concat(), c));
        }
        // E(μ) = alt_dom(X^μ ∏ (1 + X^{-β})) over the positive odd roots β
        // that are not roots of the tail subalgebra of μ (GS, proposition 1).
        // The products for all tails have most factors in common.
        let longest = *by_tail.keys().last().expect("contains λ");
        let mut p = Poly::zero(self.rank() + 1);
        let mut done: Vec<Vec<Entry>> = Vec::new();
        for s in 0..=longest + 1 {
            let roots = g.odd_roots((s <= longest).then_some(s), block.core);
            for b in roots.iter().filter(|b| !done.contains(b)) {
                let w = g.join(b);
                let odd = b[..n].iter().sum::<Entry>().rem_euclid(2);
                let lowered = p.map_terms(p.nvars(), |e| {
                    let mut y: Vec<Entry> = e.iter().zip(&w).map(|(a, b)| a - b).collect();
                    y.push((e[e.len() - 1] + odd) % 2);
                    Ok(y)
                })?;
                p = p.add(&lowered)?;
                if p.len() > MAX_PRODUCT_TERMS {
                    return invalid(format!("{self} has too many odd roots to compute this character."));
                }
            }
            done = roots;
            if let Some(terms) = by_tail.remove(&s) {
                p = p.add(&Poly::from_terms(self.rank() + 1, terms)?)?;
            }
        }
        rep::alt_dom(&self.graded_even_part(), &p)
    }
}

#[cfg(test)]
#[path = "osp_tests.rs"]
mod tests;
