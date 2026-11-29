//! Dominant characters and dimensions (port of `box/domchar.c`).

use crate::entry;
use crate::error::{LieError, Result};
use crate::group::{Group, SimpleData};
use crate::integer::Integer;
use crate::matrix::Matrix;
use crate::poly::Poly;
use crate::Entry;
use std::collections::{HashMap, HashSet};

/// Weyl dimension formula for a simple component.
pub(crate) fn simple_dim(lambda: &[Entry], d: &SimpleData) -> Result<Integer> {
    let mut num = Integer::ONE;
    let mut den = Integer::ONE;
    for alpha in d.positive_roots.iter_rows() {
        let (mut a, mut b): (Entry, Entry) = (0, 0);
        for j in 0..alpha.len() {
            let an = entry::mul(alpha[j], d.root_norms[j])?;
            b = entry::add(b, an)?;
            a = entry::mul_add(an, entry::add(lambda[j], 1)?, a)?;
        }
        num *= Integer::from(a);
        den *= Integer::from(b);
    }
    num.div_trunc(&den)
}

/// The dominant weights below `lambda`, ordered by level (height
/// difference from `lambda`), with an index for lookups.
pub(crate) struct DomWeights {
    pub weights: Matrix,
    index: HashMap<Vec<Entry>, usize>,
}

impl DomWeights {
    /// Index of the dominant weight `mu`, if it lies below `lambda`.
    pub fn locate(&self, mu: &[Entry]) -> Option<usize> {
        self.index.get(mu).copied()
    }
}

/// The level of a weight below `lambda` in multiples of the determinant.
fn level_numerator(lambda: &[Entry], rho_hat: &[Entry]) -> Result<Entry> {
    entry::inner(lambda, rho_hat)
}

/// Dominant weights of the irreducible module with highest weight `lambda`
/// of a simple group (LiE's `simp_domw`).
pub(crate) fn simple_dom_weights(lambda: &[Entry], d: &SimpleData) -> Result<DomWeights> {
    let r = d.group.rank();
    let posroots = d.positive_roots.mul(&d.cartan)?; // roots in weight coordinates
    let det = d.group.det_cartan();
    let lev_total = level_numerator(lambda, &d.level_vector)? / det;
    let nlev = lev_total as usize + 2;
    let mut levels = vec![0usize; nlev];
    levels[1] = 1;
    let mut weights = Matrix::zero(0, r);
    weights.push_row(lambda)?;
    let mut x = vec![0; r];
    let mut lev = 1;
    while lev < nlev - 1 {
        let mut current: HashSet<Vec<Entry>> = HashSet::new();
        let mut dl = 1; // level (height) of root k
        for k in 0..posroots.rows() {
            if k == d.levels[dl] {
                dl += 1;
                if dl > lev {
                    break;
                }
            }
            for w in levels[lev - dl]..levels[lev - dl + 1] {
                let mut dominant = true;
                for i in 0..r {
                    x[i] = entry::sub(weights.get(w, i), posroots.get(k, i))?;
                    if x[i] < 0 {
                        dominant = false;
                        break;
                    }
                }
                if dominant && current.insert(x.clone()) {
                    weights.push_row(&x)?;
                }
            }
        }
        lev += 1;
        levels[lev] = weights.rows();
    }
    let index = weights.iter_rows().enumerate().map(|(i, w)| (w.to_vec(), i)).collect();
    Ok(DomWeights { weights, index })
}

/// `(mu+rho, mu+rho)` scaled by the determinant of the Cartan matrix
/// (LiE's `c`).
fn casimir(mu: &[Entry], d: &SimpleData) -> Result<Entry> {
    let r = mu.len();
    let ic = &d.inverse_cartan;
    let mut a: Entry = 0;
    for j in 0..r {
        let mut s: Entry = 0;
        for i in 0..r {
            s = entry::mul_add(entry::add(mu[i], 1)?, ic.get(i, j), s)?;
        }
        a = entry::add(a, entry::mul(entry::mul(s, d.root_norms[j])?, entry::add(mu[j], 1)?)?)?;
    }
    Ok(a)
}

/// Multiplicities with which positive roots are counted for a weight with
/// stabiliser `W_mu`: one representative per `W_mu`-orbit, carrying the
/// orbit size (LiE's `gather_roots`).
fn gather_roots(mu: &[Entry], posr_weight: &Matrix, d: &SimpleData, mults: &mut [Entry]) {
    let r = d.group.rank();
    mults.iter_mut().for_each(|m| *m = 1);
    let mut root = vec![0; r];
    for l in 1..d.levels.len() - 1 {
        for j in 0..r {
            if mu[j] != 0 {
                continue;
            }
            for i in d.levels[l - 1]..d.levels[l] {
                if mults[i] == 0 {
                    continue;
                }
                let e = -posr_weight.get(i, j);
                if e > 0 {
                    root.copy_from_slice(d.positive_roots.row(i));
                    root[j] += e;
                    let k = d.find_root(&root, l + e as usize).expect("reflected root exists");
                    mults[k] += mults[i];
                    mults[i] = 0;
                }
            }
        }
    }
}

/// Make a weight dominant for a simple group.
fn simple_make_dominant(g: &Group, w: &mut [Entry]) -> Result<usize> {
    g.make_dominant(w)
}

/// Freudenthal's formula for a simple group: the dominant character of the
/// irreducible module `lambda`, or (if `only` is given) just the
/// multiplicity of the dominant weight `only` (LiE's `simp_domchar`).
pub(crate) fn simple_dom_char(lambda: &[Entry], only: Option<&[Entry]>, d: &SimpleData) -> Result<Vec<(Vec<Entry>, Integer)>> {
    let r = d.group.rank();
    let g: Group = d.group.into();
    let dw = simple_dom_weights(lambda, d)?;
    let roots = d.positive_roots.mul(&d.cartan)?;
    let c_lambda = casimir(lambda, d)?;
    let det = d.group.det_cartan();
    let mut mults = vec![0 as Entry; roots.rows()];
    let last_row = match only {
        None => dw.weights.rows() as isize - 1,
        Some(mu) => dw.locate(mu).map_or(-1, |i| i as isize),
    };
    if last_row < 0 {
        return Ok(Vec::new());
    }
    let last_row = last_row as usize;
    let mut coef: Vec<Integer> = vec![Integer::ZERO; last_row + 1];
    coef[0] = Integer::ONE;
    let mut x = vec![0; r];
    let mut y = vec![0; r];
    for k in 1..=last_row {
        let mu = dw.weights.row(k);
        let mut sum = Integer::ZERO;
        let denominator = entry::sub(c_lambda, casimir(mu, d)?)? / (2 * det);
        gather_roots(mu, &roots, d, &mut mults);
        for i in 0..roots.rows() {
            if mults[i] <= 0 {
                continue;
            }
            let alpha = roots.row(i);
            let a = d.positive_roots.row(i);
            let (mut dd, mut inp): (Entry, Entry) = (0, 0);
            for t in 0..r {
                let na = entry::mul(d.root_norms[t], a[t])?;
                dd = entry::mul_add(alpha[t], na, dd)?;
                inp = entry::mul_add(mu[t], na, inp)?;
            }
            x.copy_from_slice(mu);
            loop {
                entry::add_to(&mut x, alpha)?;
                y.copy_from_slice(&x);
                simple_make_dominant(&g, &mut y)?;
                let Some(k2) = dw.locate(&y) else { break };
                inp = entry::add(inp, dd)?;
                if k2 < k {
                    sum += &coef[k2] * Integer::from(entry::mul(mults[i], inp)?);
                }
            }
        }
        coef[k] = sum.div_trunc(&Integer::from(denominator))?;
    }
    Ok(match only {
        None => dw.weights.iter_rows().map(|w| w.to_vec()).zip(coef).collect(),
        Some(mu) => vec![(mu.to_vec(), coef[last_row].clone())],
    })
}

/// Dimension of the irreducible module with highest weight `lambda`
/// (made dominant first) (LiE's `dim(v)`).
pub fn dim(g: &Group, lambda: &[Entry]) -> Result<Integer> {
    let lambda = g.dominant(lambda)?;
    dim_dominant(g, &lambda)
}

fn dim_dominant(g: &Group, lambda: &[Entry]) -> Result<Integer> {
    let data = g.data();
    let mut res = Integer::ONE;
    for (d, &off) in data.simple.iter().zip(&data.offsets) {
        res *= simple_dim(&lambda[off..off + d.group.rank()], d)?;
    }
    Ok(res)
}

/// Dimension of a virtual module given by its highest weights
/// (LiE's `dim(p)`).
pub fn dim_poly(g: &Group, p: &Poly) -> Result<Integer> {
    g.check_poly(p)?;
    let mut res = Integer::ZERO;
    for (e, c) in p.terms() {
        let mut lambda = e.to_vec();
        g.make_dominant(&mut lambda)?;
        res += c * dim_dominant(g, &lambda)?;
    }
    Ok(res)
}

/// The dominant weights of the irreducible module `lambda`, by level
/// (LiE's `dom_weights`). For composite groups the result is the cartesian
/// product of those of the components, the last component varying fastest.
pub fn dom_weights(g: &Group, lambda: &[Entry]) -> Result<Matrix> {
    g.check_weight(lambda)?;
    g.check_dominant(lambda)?;
    let data = g.data();
    let s = g.ss_rank();
    let mats: Vec<Matrix> = data
        .simple
        .iter()
        .zip(&data.offsets)
        .map(|(d, &off)| simple_dom_weights(&lambda[off..off + d.group.rank()], d).map(|w| w.weights))
        .collect::<Result<_>>()?;
    let total: usize = mats.iter().map(|m| m.rows()).product();
    let mut result = Matrix::zero(0, g.rank());
    let mut row = lambda.to_vec();
    let mut pos = vec![0usize; mats.len()];
    for _ in 0..total {
        let mut off = 0;
        for (k, m) in mats.iter().enumerate() {
            row[off..off + m.cols()].copy_from_slice(m.row(pos[k]));
            off += m.cols();
        }
        debug_assert_eq!(off, s);
        result.push_row(&row)?;
        for k in (0..mats.len()).rev() {
            pos[k] += 1;
            if pos[k] < mats[k].rows() {
                break;
            }
            pos[k] = 0;
        }
    }
    Ok(result)
}

/// The dominant character of the irreducible module with dominant highest
/// weight `lambda`: the dominant weights with their multiplicities
/// (LiE's `dom_char(v)`).
pub fn dom_char(g: &Group, lambda: &[Entry]) -> Result<Poly> {
    g.check_weight(lambda)?;
    g.check_dominant(lambda)?;
    dom_char_unchecked(g, lambda)
}

pub(crate) fn dom_char_unchecked(g: &Group, lambda: &[Entry]) -> Result<Poly> {
    let data = g.data();
    let s = g.ss_rank();
    let mut result = Poly::x(&lambda[s..]);
    for (d, &off) in data.simple.iter().zip(&data.offsets).rev() {
        let terms = simple_dom_char(&lambda[off..off + d.group.rank()], None, d)?;
        let p = Poly::from_terms(d.group.rank(), terms)?;
        result = p.disjoint_mul(&result);
    }
    Ok(result)
}

/// Multiplicity of the weight `mu` in the irreducible module `lambda`
/// (LiE's `dom_char(lambda,mu)`; `mu` is made dominant first).
pub fn dom_char_mult(g: &Group, lambda: &[Entry], mu: &[Entry]) -> Result<Integer> {
    g.check_weight(lambda)?;
    g.check_weight(mu)?;
    g.check_dominant(lambda)?;
    let mu = g.dominant(mu)?;
    mult_dominant(g, lambda, &mu)
}

fn mult_dominant(g: &Group, lambda: &[Entry], mu: &[Entry]) -> Result<Integer> {
    let s = g.ss_rank();
    if lambda[s..] != mu[s..] {
        return Ok(Integer::ZERO);
    }
    let data = g.data();
    let mut res = Integer::ONE;
    for (d, &off) in data.simple.iter().zip(&data.offsets) {
        let n = d.group.rank();
        let t = simple_dom_char(&lambda[off..off + n], Some(&mu[off..off + n]), d)?;
        match t.first() {
            Some((_, c)) => res *= c,
            None => return Ok(Integer::ZERO),
        }
    }
    Ok(res)
}

/// The dominant character of a virtual module given by highest weights
/// (LiE's `dom_char(p)`).
pub fn dom_char_poly(g: &Group, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    let mut acc = crate::poly::PolyAccumulator::new(g.rank());
    for (e, c) in p.terms() {
        g.check_dominant(e)?;
        acc.add_poly(&dom_char_unchecked(g, e)?, c);
    }
    Ok(acc.into_poly())
}

/// Multiplicity of `mu` in a virtual module (LiE's `dom_char(p,mu)`).
pub fn dom_char_poly_mult(g: &Group, p: &Poly, mu: &[Entry]) -> Result<Integer> {
    g.check_poly(p)?;
    g.check_weight(mu)?;
    let mu = g.dominant(mu)?;
    let mut res = Integer::ZERO;
    for (e, c) in p.terms() {
        g.check_dominant(e)?;
        res += c * mult_dominant(g, e, &mu)?;
    }
    Ok(res)
}

/// Error used when a character turns out not to be a true module.
pub(crate) fn not_virtual() -> LieError {
    LieError::InvalidArgument("Non-virtual decomposition failed.".into())
}
