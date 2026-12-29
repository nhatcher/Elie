//! Characters of all finite-dimensional irreducible modules of `sl(m|n)`.
//!
//! The character of a Kac module `K(ν)` is known, and so are its composition
//! factors: `[K(ν) : L(μ)]` is 0 or 1 (Brundan, *Kazhdan-Lusztig polynomials
//! and character formulae for the Lie superalgebra gl(m|n)*). Inverting that
//! gives `L(λ)` as an alternating sum of Kac modules.
//!
//! Weights are written `Σ A_i ε_i + Σ B_j δ_j` with `(ε_i, ε_i) = 1` and
//! `(δ_j, δ_j) = -1`. With `a_i = A_i + m - i` and `b_j = j - 1 - B_j`, the
//! root `ε_i - δ_j` is atypical when `a_i = b_j`. The numbers in both sets
//! are the *pairs*, the others the *core*. Changing a weight by its atypical
//! roots moves the pairs and leaves the core.

use super::queer::straighten;
use super::{Family, SuperAlgebra};
use crate::error::{invalid, LieError, Result};
use crate::integer::Integer;
use crate::poly::{Poly, PolyAccumulator};
use crate::Entry;
use std::collections::{HashMap, HashSet};

/// Largest number of Kac modules in the alternating sum.
const MAX_KAC_MODULES: usize = 200_000;

/// Largest number of terms at any time.
const MAX_TERMS: usize = 1_000_000;

/// `(A, B)` in one vector.
type Terms = HashMap<Vec<Entry>, Integer>;

impl SuperAlgebra {
    /// [`SuperAlgebra::graded_restriction`] for `sl(m|n)`.
    pub(crate) fn sl_restriction(&self, v: &[Entry]) -> Result<Poly> {
        let &Family::Sl { m, n } = self.family() else { return invalid(format!("{self} is not sl(m|n).")) };
        let labels = self.kac_labels(v)?;
        // B_1 = 0 and A_m is the odd label. If that is not an integer the
        // module is typical, and only differences matter.
        let odd = labels[m - 1].to_integer().map(|x| x.to_entry()).transpose()?;
        let mut w = vec![0; m + n];
        w[m - 1] = odd.unwrap_or(0);
        for i in (0..m - 1).rev() {
            w[i] = w[i + 1].checked_add(v[i]).ok_or(LieError::Overflow)?;
        }
        for j in 1..n {
            w[m + j] = w[m + j - 1].checked_sub(v[m + j - 2]).ok_or(LieError::Overflow)?;
        }
        let depth = lowest_degree(&w, m, odd.is_some());
        let sum = if odd.is_some() { kac_modules(&w, m, depth)? } else { Terms::from([(w.clone(), Integer::ONE)]) };
        let top: Entry = w[..m].iter().sum();
        // Fewer strips when the first set of variables is the smaller one:
        // exchange the two (`sl(m|n)` and `sl(n|m)` are isomorphic).
        let swap = |x: Vec<Entry>| -> Vec<Entry> { x.iter().rev().map(|x| -x).collect() };
        let sum = if m <= n {
            restrict(sum, m, n, top - depth)?
        } else {
            let total: Entry = w.iter().sum();
            restrict(sum.into_iter().map(|(x, c)| (swap(x), c)).collect(), n, m, top - depth - total)?.into_iter().map(|(x, c)| (swap(x), c)).collect()
        };
        let charge = self.simple_root_weights().get(self.odd_node(), m + n - 2);
        let mut out = PolyAccumulator::new(m + n);
        for (x, c) in &sum {
            let degree = top - x[..m].iter().sum::<Entry>();
            let mut e: Vec<Entry> = [&x[..m], &x[m..]].iter().flat_map(|y| y.windows(2).map(|y| y[0] - y[1])).collect();
            e.push(v[m + n - 2] - degree * charge);
            e.push(degree);
            out.add_term(&e, c);
        }
        Ok(out.into_poly())
    }
}

/// The degree of the lowest component of the module: how often an odd
/// reflection changes the highest weight on the way to the opposite odd
/// roots.
fn lowest_degree(w: &[Entry], m: usize, integral: bool) -> Entry {
    let mut w = w.to_vec();
    let mut degree = 0;
    for j in m..w.len() {
        for i in (0..m).rev() {
            if !integral || w[i] + w[j] != 0 {
                w[i] -= 1;
                w[j] += 1;
                degree += 1;
            }
        }
    }
    degree
}

/// `[L(λ)] = Σ c_ν [K(ν)]`, for the `ν` at most `depth` degrees below `λ`
/// (the sum is infinite, but the others have no part in `L(λ)`).
///
/// `[K(ν) : L(μ)] = 1` if the pairs of `ν` are those of `μ`, some of them
/// moved as in [`raised`], so `Σ_ν c_ν [K(ν) : L(μ)] = δ_{λμ}` gives `c_μ`
/// from larger weights.
fn kac_modules(w: &[Entry], m: usize, depth: Entry) -> Result<Terms> {
    let n = w.len() - m;
    let a: Vec<Entry> = (0..m).map(|i| w[i] + (m - 1 - i) as Entry).collect();
    let b: Vec<Entry> = (0..n).map(|j| j as Entry - w[m + j]).collect();
    let (pairs, core_a): (Vec<Entry>, Vec<Entry>) = a.iter().partition(|x| b.contains(x));
    let core_b: Vec<Entry> = b.iter().copied().filter(|x| !a.contains(x)).collect();
    let core: HashSet<Entry> = core_a.iter().chain(&core_b).copied().collect();
    let mut lower: Vec<(Entry, Vec<Entry>)> = vec![(0, Vec::new())];
    for &p in &pairs {
        let mut next = Vec::new();
        for (d, q) in &lower {
            let from = q.last().map_or(p, |&x| p.min(x - 1));
            for x in (p - (depth - d)..=from).filter(|x| !core.contains(x)) {
                next.push((d + p - x, [&q[..], &[x]].concat()));
            }
        }
        if next.len() > MAX_KAC_MODULES {
            return invalid(format!("This character needs a sum over more than {MAX_KAC_MODULES} Kac modules."));
        }
        lower = next;
    }
    lower.sort();
    let mut c: HashMap<Vec<Entry>, Integer> = HashMap::new();
    for (d, q) in lower {
        let mut x = if q == pairs { Integer::ONE } else { Integer::ZERO };
        for up in raised(&core, &q, d).iter().skip(1) {
            if let Some(y) = c.get(up) {
                x -= y;
            }
        }
        if !x.is_zero() {
            c.insert(q, x);
        }
    }
    let weight = |q: &[Entry]| {
        let mut a = [&core_a[..], q].concat();
        let mut b = [&core_b[..], q].concat();
        a.sort_unstable_by(|x, y| y.cmp(x));
        b.sort_unstable();
        let first = a.iter().enumerate().map(|(i, x)| x - (m - 1 - i) as Entry);
        first.chain(b.iter().enumerate().map(|(j, x)| j as Entry - x)).collect()
    };
    Ok(c.into_iter().map(|(q, x)| (weight(&q), x)).collect())
}

/// The sets of pairs obtained by moving some of `pairs` (decreasing), the
/// unmoved one first. From the largest on, each may move to the first number
/// above it that is not in the core, not a pair, and not taken by another.
/// Only those that move by at most `budget` in all.
fn raised(core: &HashSet<Entry>, pairs: &[Entry], budget: Entry) -> Vec<Vec<Entry>> {
    let mut used: HashSet<Entry> = pairs.iter().copied().collect();
    let mut out = vec![(budget, Vec::new())];
    for &a in pairs {
        let b = (a + 1..).find(|x| !core.contains(x) && !used.contains(x)).expect("finitely many are used");
        used.insert(b);
        out = [a, b].iter().flat_map(|&x| out.iter().map(move |(left, q)| (left - (x - a), [&q[..], &[x]].concat()))).filter(|(left, _)| *left >= 0).collect();
    }
    let sorted = |(_, mut q): (Entry, Vec<Entry>)| {
        q.sort_unstable_by(|a, b| b.cmp(a));
        q
    };
    out.into_iter().map(sorted).collect()
}

/// The sum of Kac modules with the given highest weights, as a module of the
/// even part; only terms with `Σ A_i ≥ least`.
///
/// `K(A, B)` is the symmetrisation of `s_A(x) y^B ∏(1 + y_j/x_i)`. The `y_j`
/// are treated from the last to the first: `∏_i (1 + y/x_i) s_A(x)` is the sum
/// of `y^k` times the `s_{A'}` with `A/A'` a vertical strip of size `k`, and
/// `y^b s_ν` is then straightened. Terms that agree in what is left to do
/// merge at each step.
fn restrict(mut terms: Terms, m: usize, n: usize, least: Entry) -> Result<Terms> {
    for j in (m..m + n).rev() {
        let mut next = Terms::new();
        for (x, c) in &terms {
            let sum: Entry = x[..m].iter().sum();
            for (k, a) in strips(&x[..m], sum - least) {
                let Some((tail, negative)) = straighten(x[j] + k, x[j + 1..].to_vec()) else { continue };
                let y = [&a[..], &x[m..j], &tail[..]].concat();
                let z = next.entry(y).or_insert(Integer::ZERO);
                *z = if negative { &*z - c } else { &*z + c };
            }
            if next.len() > MAX_TERMS {
                return invalid(format!("This character needs more than {MAX_TERMS} terms."));
            }
        }
        next.retain(|_, c| !c.is_zero());
        terms = next;
    }
    Ok(terms)
}

/// The decreasing sequences obtained from `a` by subtracting 1 from at most
/// `most` entries, with their number.
fn strips(a: &[Entry], most: Entry) -> Vec<(Entry, Vec<Entry>)> {
    let mut out = vec![(0, a.to_vec())];
    for i in (0..a.len()).rev() {
        for k in 0..out.len() {
            let (size, b) = &out[k];
            if *size < most && (i + 1 == a.len() || b[i + 1] < a[i]) {
                let mut b = b.clone();
                b[i] -= 1;
                out.push((size + 1, b));
            }
        }
    }
    out
}
