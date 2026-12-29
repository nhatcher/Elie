//! Representations and characters (port of `box/domchar.c`, `decomp.c`,
//! `altdom.c`, `tensor.c`, `plethysm.c`, `contragr.c`, `branch.c`).
//!
//! A (virtual) representation is a [`Poly`] whose exponents are highest
//! weights and whose coefficients are multiplicities. A character is a
//! [`Poly`] of weights with their multiplicities; a *dominant* character
//! lists only the dominant weights.

mod domchar;

pub use domchar::{dim, dim_poly, dom_char, dom_char_mult, dom_char_poly, dom_char_poly_mult, dom_weights};

use crate::entry;
use crate::error::{invalid, Result};
use crate::group::{Group, LieType, SimpleData};
use crate::integer::Integer;
use crate::matrix::Matrix;
use crate::poly::{Poly, PolyAccumulator};
use crate::symmetric;
use crate::weyl::WeylLoop;
use crate::Entry;
use domchar::{dom_char_unchecked, not_virtual, simple_dim, simple_dom_char};
use std::collections::BTreeMap;

fn check_dominant_terms(g: &Group, p: &Poly) -> Result<()> {
    g.check_poly(p)?;
    p.terms().try_for_each(|(e, _)| g.check_dominant(e))
}

/// Decompose a dominant character into irreducible characters
/// (LiE's `decomp`). Fails if the result is not an honest module.
pub fn decomp(g: &Group, p: &Poly) -> Result<Poly> {
    check_dominant_terms(g, p)?;
    decompose_character(g, p)
}

/// Decomposition of a dominant character, without argument checks
/// (LiE's `decompose_character`): repeatedly remove the character of the
/// highest remaining weight.
pub(crate) fn decompose_character(g: &Group, p: &Poly) -> Result<Poly> {
    let lv = g.level_vector();
    let key = |e: &[Entry]| -> (i128, Vec<Entry>) { (e.iter().zip(&lv).map(|(&a, &b)| a as i128 * b as i128).sum(), e.to_vec()) };
    let mut todo: BTreeMap<(i128, Vec<Entry>), Integer> = p.terms().map(|(e, c)| (key(e), c.clone())).collect();
    let mut result = Vec::new();
    while let Some(((_, lambda), c)) = todo.pop_last() {
        if c.is_negative() {
            return Err(not_virtual());
        }
        for (e, m) in dom_char_unchecked(g, &lambda)?.terms() {
            let k = key(e);
            if k.1 == lambda {
                continue;
            }
            let v = todo.entry(k).or_insert(Integer::ZERO);
            *v -= &c * m;
            if v.is_zero() {
                let k = key(e);
                todo.remove(&k);
            }
        }
        result.push((lambda, c));
    }
    Poly::from_terms(g.rank(), result)
}

/// `rho` for a simple component: all ones.
fn add_rho(v: &[Entry]) -> Result<Vec<Entry>> {
    v.iter().map(|&x| entry::add(x, 1)).collect()
}

/// For a simple component: the sum over the Weyl orbit of `lambda` of the
/// alternating dominant representatives (LiE's `simp_vdecomp_irr`).
fn simple_vdecomp(lambda: &[Entry], d: &SimpleData) -> Result<Poly> {
    let g: Group = d.group.into();
    let lp = WeylLoop::new(&d.group)?;
    let mut acc = PolyAccumulator::new(d.group.rank());
    let (one, minus) = (Integer::ONE, Integer::from(-1));
    lp.for_each(lambda, |mu| {
        let mut x = add_rho(mu)?;
        let neg = g.make_dominant(&mut x)? % 2 != 0;
        for v in x.iter_mut() {
            *v -= 1;
            if *v < 0 {
                return Ok(());
            }
        }
        acc.add_term(&x, if neg { &minus } else { &one });
        Ok(())
    })?;
    Ok(acc.into_poly())
}

/// Product over the simple components (in order) of `f(component part)`,
/// times the monomial of the toral part `toral`.
fn per_component(g: &Group, lambda: &[Entry], toral: Poly, mut f: impl FnMut(&[Entry], &SimpleData) -> Result<Poly>) -> Result<Poly> {
    let data = g.data();
    let mut result = toral;
    for (d, &off) in data.simple.iter().zip(&data.offsets).rev() {
        let p = f(&lambda[off..off + d.group.rank()], d)?;
        result = p.disjoint_mul(&result);
    }
    Ok(result)
}

/// The virtual module whose character is the sum of the Weyl orbits of
/// the given weights (LiE's `v_decomp`).
pub fn v_decomp(g: &Group, p: &Poly) -> Result<Poly> {
    check_dominant_terms(g, p)?;
    v_decomp_unchecked(g, p)
}

fn v_decomp_unchecked(g: &Group, p: &Poly) -> Result<Poly> {
    let s = g.ss_rank();
    let mut acc = PolyAccumulator::new(g.rank());
    for (e, c) in p.terms() {
        let term = per_component(g, e, Poly::x(&e[s..]), simple_vdecomp)?;
        acc.add_poly(&term, c);
    }
    Ok(acc.into_poly())
}

/// Replace each term `c X[v]` by `±c X[w.v]` for the dot action making
/// `v` dominant (sign of `w`), or remove it when `v+rho` is singular
/// (LiE's `alt_dom`).
pub fn alt_dom(g: &Group, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    alt_dom_unchecked(g, p)
}

pub(crate) fn alt_dom_unchecked(g: &Group, p: &Poly) -> Result<Poly> {
    let s = g.ss_rank();
    if s == 0 {
        return Ok(p.clone());
    }
    let mut acc = PolyAccumulator::new(p.nvars());
    'terms: for (e, c) in p.terms() {
        let mut v = e.to_vec();
        let (mut i, mut n) = (0usize, 0usize);
        loop {
            while v[i] >= 0 {
                i += 1;
                if i == s {
                    acc.add_term(&v, &if n % 2 == 1 { -c } else { c.clone() });
                    continue 'terms;
                }
            }
            v[i] += 1;
            if v[i] == 0 {
                continue 'terms;
            }
            g.reflect_weight(&mut v, i)?;
            n += 1;
            v[i] -= 1;
            i = i.saturating_sub(2);
        }
    }
    Ok(acc.into_poly())
}

/// One step of LiE's `alt_refls`: apply the dot action of simple reflection
/// `k` to the terms with `v[k] < -1`, and remove those with `v[k] == -1`.
fn alt_refl(g: &Group, p: &Poly, k: usize) -> Result<Poly> {
    let mut acc = PolyAccumulator::new(p.nvars());
    for (e, c) in p.terms() {
        let d = entry::add(e[k], 1)?;
        if d == 0 {
            continue;
        }
        if d > 0 {
            acc.add_term(e, c);
            continue;
        }
        let mut v = e.to_vec();
        for &(j, cij) in &g.data().weight_nbrs[k] {
            v[j] = entry::sub(v[j], entry::mul(cij, d)?)?;
        }
        v[k] = -1 - d;
        acc.add_term(&v, &-c);
    }
    Ok(acc.into_poly())
}

/// Apply [`alt_dom`]-style dot reflections along a Weyl word, one letter
/// at a time, only where they move terms towards the dominant chamber
/// (LiE's `alt_dom(p,w)`).
pub fn alt_dom_word(g: &Group, p: &Poly, word: &[Entry]) -> Result<Poly> {
    g.check_word(word)?;
    g.check_poly(p)?;
    let mut p = p.clone();
    for &w in word {
        if w != 0 {
            p = alt_refl(g, &p, (w - 1) as usize)?;
        }
    }
    Ok(p)
}

/// The Demazure operator for one simple reflection `nr` (LiE's `demaz`).
fn demazure_step(g: &Group, p: &Poly, nr: usize) -> Result<Poly> {
    let r = p.nvars();
    let p = alt_refl(g, p, nr)?;
    let root = g.cartan().row(nr).to_vec();
    // Process terms by decreasing v[nr], then lexicographically decreasing.
    let mut terms: Vec<(Vec<Entry>, Option<Integer>)> = p.terms().map(|(e, c)| (e.to_vec(), Some(c.clone()))).collect();
    terms.sort_by(|a, b| b.0[nr].cmp(&a.0[nr]).then_with(|| b.0.cmp(&a.0)));
    let index: std::collections::HashMap<Vec<Entry>, usize> = terms.iter().enumerate().map(|(i, t)| (t.0.clone(), i)).collect();
    let mut acc = PolyAccumulator::new(r);
    for i in 0..terms.len() {
        let Some(mut c) = terms[i].1.take() else { continue };
        let mut x = terms[i].0.clone();
        loop {
            acc.add_term(&x, &c);
            if x[nr] == 0 {
                break;
            }
            let mut y = x.clone();
            g.reflect_weight(&mut y, nr)?;
            acc.add_term(&y, &c);
            entry::sub_from(&mut x, &root)?;
            if x[nr] < 0 {
                break;
            }
            if let Some(&pos) = index.get(&x)
                && let Some(c2) = terms[pos].1.take() {
                    c += c2;
                }
            if c.is_zero() {
                break;
            }
        }
    }
    Ok(acc.into_poly())
}

/// The Demazure character operator along a Weyl word (LiE's
/// `Demazure(p,w)`); with `None`, along the longest word.
pub fn demazure(g: &Group, p: &Poly, word: Option<&[Entry]>) -> Result<Poly> {
    g.check_poly(p)?;
    let long;
    let word = match word {
        Some(w) => {
            g.check_word(w)?;
            w
        }
        None => {
            long = g.long_word()?;
            &long
        }
    };
    let mut p = p.clone();
    for &w in word {
        p = demazure_step(g, &p, (w - 1) as usize)?;
    }
    Ok(p)
}

/// The alternating sum over the Weyl group: `Σ_w sign(w) X[w(λ+ρ)-ρ]` for
/// each term (after [`alt_dom`]) (LiE's `alt_W_sum`).
pub fn alt_w_sum(g: &Group, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    let r = p.nvars();
    let p = alt_dom_unchecked(g, p)?;
    let mut terms = Vec::new();
    for (e, c) in p.terms() {
        let x = add_rho(e)?;
        let orbit = g.weyl_orbit(&x)?;
        for o in orbit.iter_rows() {
            let res: Vec<Entry> = o.iter().map(|&v| v - 1).collect();
            let mut y = o.to_vec();
            let neg = g.make_dominant(&mut y)? % 2 == 1;
            terms.push((res, if neg { -c } else { c.clone() }));
        }
    }
    Poly::from_terms(r, terms)
}

/// Tensor product of irreducibles of a simple group by the
/// Brauer–Klimyk rule; with `goal`, only the multiplicity of `goal`
/// (LiE's `simp_tensor_irr`).
fn simple_tensor(lambda: &[Entry], mu: &[Entry], goal: Option<&[Entry]>, d: &SimpleData) -> Result<Poly> {
    let g: Group = d.group.into();
    g.check_dominant(lambda)?;
    g.check_dominant(mu)?;
    let r = d.group.rank();
    let (lambda, mu) = if simple_dim(lambda, d)? < simple_dim(mu, d)? { (mu, lambda) } else { (lambda, mu) };
    let lamrho = add_rho(lambda)?;
    let goal_rho = goal.map(add_rho).transpose()?;
    let lp = WeylLoop::new(&d.group)?;
    let mut acc = PolyAccumulator::new(r);
    let mut total = Integer::ZERO;
    let mut x = vec![0; r];
    for (nu, m) in simple_dom_char(mu, None, d)? {
        lp.for_each(&nu, |w| {
            for i in 0..r {
                x[i] = entry::add(lamrho[i], w[i])?;
            }
            let neg = g.make_dominant(&mut x)? % 2 != 0;
            if let Some(goal) = &goal_rho {
                if x == *goal {
                    if neg { total -= &m } else { total += &m }
                }
                return Ok(());
            }
            for v in x.iter_mut() {
                *v -= 1;
                if *v < 0 {
                    return Ok(());
                }
            }
            acc.add_term(&x, &if neg { -&m } else { m.clone() });
            Ok(())
        })?;
    }
    Ok(match goal {
        None => acc.into_poly(),
        Some(_) => Poly::constant(total),
    })
}

fn tensor_irr(g: &Group, lambda: &[Entry], mu: &[Entry]) -> Result<Poly> {
    let s = g.ss_rank();
    let toral = entry::add_vec(&lambda[s..], &mu[s..])?;
    let data = g.data();
    let mut result = Poly::x(&toral);
    for (d, &off) in data.simple.iter().zip(&data.offsets).rev() {
        let n = d.group.rank();
        result = simple_tensor(&lambda[off..off + n], &mu[off..off + n], None, d)?.disjoint_mul(&result);
    }
    Ok(result)
}

fn tensor_coef_irr(g: &Group, lambda: &[Entry], mu: &[Entry], nu: &[Entry]) -> Result<Integer> {
    let s = g.ss_rank();
    if entry::add_vec(&lambda[s..], &mu[s..])? != nu[s..] {
        return Ok(Integer::ZERO);
    }
    let data = g.data();
    let mut result = Integer::ONE;
    for (d, &off) in data.simple.iter().zip(&data.offsets) {
        let n = d.group.rank();
        let t = simple_tensor(&lambda[off..off + n], &mu[off..off + n], Some(&nu[off..off + n]), d)?;
        result *= t.coef_of(&[])?;
    }
    Ok(result)
}

/// Tensor product of two (virtual) modules (LiE's `tensor(p,q)`).
pub fn tensor(g: &Group, p: &Poly, q: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    g.check_poly(q)?;
    let mut acc = PolyAccumulator::new(g.rank());
    for (a, ca) in p.terms() {
        for (b, cb) in q.terms() {
            acc.add_poly(&tensor_irr(g, a, b)?, &(ca * cb));
        }
    }
    Ok(acc.into_poly())
}

/// Multiplicity of the irreducible `nu` in `p ⊗ q` (LiE's
/// `tensor(p,q,nu)`).
pub fn tensor_coef(g: &Group, p: &Poly, q: &Poly, nu: &[Entry]) -> Result<Integer> {
    g.check_poly(p)?;
    g.check_poly(q)?;
    g.check_weight(nu)?;
    let mut total = Integer::ZERO;
    for (a, ca) in p.terms() {
        for (b, cb) in q.terms() {
            total += tensor_coef_irr(g, a, b, nu)? * ca * cb;
        }
    }
    Ok(total)
}

/// The `n`-th tensor power (LiE's `p_tensor`).
pub fn p_tensor(g: &Group, n: Entry, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    if n < 0 {
        return invalid("Cannot take negative tensor power.");
    }
    match n {
        0 => Ok(Poly::one(g.rank())),
        1 => Ok(p.clone()),
        _ => {
            let mut x = p.clone();
            for _ in 1..n {
                x = tensor(g, &x, p)?;
            }
            Ok(x)
        }
    }
}

/// The contragredient (dual) highest weight (LiE's `contragr(v)`).
pub fn contragr(g: &Group, v: &[Entry]) -> Result<Vec<Entry>> {
    g.check_weight(v)?;
    let mut x = v.to_vec();
    let data = g.data();
    for (d, &off) in data.simple.iter().zip(&data.offsets) {
        let r = d.group.rank();
        let y = &v[off..off + r];
        let out = &mut x[off..off + r];
        match d.group.lie_type() {
            LieType::A => (0..r).for_each(|i| out[i] = y[r - 1 - i]),
            LieType::D if r % 2 == 1 => {
                out[r - 2] = y[r - 1];
                out[r - 1] = y[r - 2];
            }
            LieType::E if r == 6 => out.copy_from_slice(&[y[5], y[1], y[4], y[3], y[2], y[0]]),
            _ => {}
        }
    }
    for t in &mut x[g.ss_rank()..] {
        *t = entry::neg(*t)?;
    }
    Ok(x)
}

/// The contragredient of each term (LiE's `contragr(p)`).
pub fn contragr_poly(g: &Group, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    p.map_terms(p.nvars(), |e| contragr(g, e))
}

/// The Adams operation `ψ^n` (LiE's `Adams`).
pub fn adams(g: &Group, n: Entry, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    if n <= 0 {
        return invalid("Scalar factor in Adams should be positive.");
    }
    if n == 1 {
        return Ok(p.clone());
    }
    let dc = dom_char_poly(g, p)?.scale_exponents(n)?;
    v_decomp_unchecked(g, &dc)
}

/// Symmetric (`alt == false`) or alternating (`alt == true`) tensor power
/// (LiE's `sym_tensor`, `alt_tensor`), by Newton's identities with Adams
/// operations.
pub fn sym_alt_tensor(g: &Group, alt: bool, m: Entry, p: &Poly) -> Result<Poly> {
    g.check_poly(p)?;
    if m < 0 {
        return invalid("Cannot take negative tensor power.");
    }
    let r = g.rank();
    match m {
        0 => return Ok(Poly::one(r)),
        1 => return Ok(p.clone()),
        _ => {}
    }
    let adams_p: Vec<Poly> = (1..=m).map(|n| adams(g, n, p)).collect::<Result<_>>()?;
    sym_alt_from_adams(g, alt, &adams_p)
}

/// The power of degree `adams_p.len()`, given `ψ^1, ψ^2, ..`.
pub(crate) fn sym_alt_from_adams(g: &Group, alt: bool, adams_p: &[Poly]) -> Result<Poly> {
    let (r, m) = (g.rank(), adams_p.len());
    let mut q = vec![Poly::one(r)];
    for n in 1..=m {
        let mut acc = PolyAccumulator::new(r);
        for i in 1..=n {
            let t = tensor(g, &adams_p[i - 1], &q[n - i])?;
            acc.add_poly(&t, &Integer::from(if alt && i % 2 == 0 { -1 } else { 1 }));
        }
        let sum = acc.into_poly();
        let big_n = Integer::from(n as i64);
        let mut terms = Vec::new();
        for (e, c) in sum.terms() {
            if !c.rem_trunc(&big_n)?.is_zero() {
                return invalid(format!("Internal error (SAtensor): remainder from {n}."));
            }
            terms.push((e.to_vec(), c.div_trunc(&big_n)?));
        }
        q.push(Poly::from_terms(r, terms)?);
    }
    Ok(q.pop().unwrap())
}

/// The plethysm `S^λ(p)` for a partition `λ` (LiE's `plethysm`).
pub fn plethysm(g: &Group, lambda: &[Entry], p: &Poly) -> Result<Poly> {
    let n = symmetric::check_part(lambda)?;
    g.check_poly(p)?;
    if n == 1 {
        return Ok(p.clone());
    }
    let adams_p: Vec<Poly> = (1..=n).map(|i| adams(g, i, p)).collect::<Result<_>>()?;
    plethysm_from_adams(g, lambda, &adams_p)
}

/// The plethysm for a partition `λ` of `adams_p.len()`, given `ψ^1, ψ^2, ..`.
pub(crate) fn plethysm_from_adams(g: &Group, lambda: &[Entry], adams_p: &[Poly]) -> Result<Poly> {
    let (r, n) = (g.rank(), adams_p.len());
    if n == 0 {
        return Ok(Poly::one(r));
    }
    let chi = symmetric::mn_char(lambda)?;
    let mut acc = PolyAccumulator::new(r);
    for (mu, c) in chi.terms() {
        let mut prod = adams_p[mu[0] as usize - 1].clone();
        for &mj in mu[1..].iter().take_while(|&&x| x > 0) {
            prod = tensor(g, &prod, &adams_p[mj as usize - 1])?;
        }
        acc.add_poly(&prod, &(c * symmetric::class_order(mu)?));
    }
    let sum = acc.into_poly();
    let fac = Integer::factorial(n as u64);
    let mut terms = Vec::new();
    for (e, c) in sum.terms() {
        if !c.rem_trunc(&fac)?.is_zero() {
            return invalid("Internal error (plethysm).");
        }
        terms.push((e.to_vec(), c.div_trunc(&fac)?));
    }
    Poly::from_terms(r, terms)
}

/// Check the shape of a restriction matrix from `g` to `h`.
fn check_resmat(g: &Group, h: &Group, m: &Matrix) -> Result<()> {
    if m.rows() != g.rank() {
        return invalid("Number of rows of restriction matrix should match Lie rank.");
    }
    if m.cols() != h.rank() {
        return invalid("Number of columns of restriction matrix should match rank subgroup.");
    }
    Ok(())
}

/// Restriction of an irreducible of a simple component, decomposed in `h`.
fn simple_branch(lambda: &[Entry], rows: &Matrix, d: &SimpleData, h: &Group) -> Result<Poly> {
    let lp = WeylLoop::new(&d.group)?;
    let ssub = h.ss_rank();
    let mut acc = PolyAccumulator::new(h.rank());
    for (nu, m) in simple_dom_char(lambda, None, d)? {
        lp.for_each(&nu, |w| {
            let wt = rows.vec_mul(w)?;
            if wt[..ssub].iter().all(|&x| x >= 0) {
                acc.add_term(&wt, &m);
            }
            Ok(())
        })?;
    }
    decompose_character(h, &acc.into_poly())
}

fn rows_of(m: &Matrix, from: usize, n: usize) -> Matrix {
    Matrix::from_rows_with_cols(m.cols(), &(from..from + n).map(|i| m.row(i).to_vec()).collect::<Vec<_>>()).unwrap()
}

fn branch_irr(g: &Group, lambda: &[Entry], h: &Group, m: &Matrix) -> Result<Poly> {
    let data = g.data();
    if g.is_simple() {
        return simple_branch(lambda, m, &data.simple[0], h);
    }
    let s = g.ss_rank();
    let toral = rows_of(m, s, g.toral_dim()).vec_mul(&lambda[s..])?;
    let mut x = alt_dom_unchecked(h, &Poly::x(&toral))?;
    for (d, &off) in data.simple.iter().zip(&data.offsets).rev() {
        let n = d.group.rank();
        let y = simple_branch(&lambda[off..off + n], &rows_of(m, off, n), d, h)?;
        x = tensor(h, &y, &x)?;
    }
    Ok(x)
}

/// Branch the irreducible module `lambda` of `g` to the subgroup `h`,
/// given by the restriction matrix `m` (rank g × rank h) (LiE's
/// `branch(v,h,m,g)`).
pub fn branch(g: &Group, lambda: &[Entry], h: &Group, m: &Matrix) -> Result<Poly> {
    g.check_weight(lambda)?;
    check_resmat(g, h, m)?;
    g.check_dominant(lambda)?;
    branch_irr(g, lambda, h, m)
}

/// Branch a virtual module (LiE's `branch(p,h,m,g)`).
pub fn branch_poly(g: &Group, p: &Poly, h: &Group, m: &Matrix) -> Result<Poly> {
    check_dominant_terms(g, p)?;
    check_resmat(g, h, m)?;
    let mut acc = PolyAccumulator::new(h.rank());
    for (e, c) in p.terms() {
        acc.add_poly(&branch_irr(g, e, h, m)?, c);
    }
    Ok(acc.into_poly())
}

/// Multiplicities of the eigenvalues `e^{2πik/n}` (k = 0..n-1) of the toral
/// element `t = [x_1..x_r, n]` on the module `p`, as a polynomial in one
/// variable (LiE's `spectrum`).
pub fn spectrum(g: &Group, p: &Poly, t: &[Entry]) -> Result<Poly> {
    g.check_poly(p)?;
    g.check_toral(t, true)?;
    let r = g.rank();
    let ord = t[r];
    let s = g.ss_rank();
    let data = g.data();
    let mut result = PolyAccumulator::new(1);
    for (lambda, c) in p.terms() {
        let e = entry::modulo(entry::inner(&lambda[s..], &t[s..r])?, ord)?;
        let mut x = Poly::x(&[e]);
        for (d, &off) in data.simple.iter().zip(&data.offsets).rev() {
            let n = d.group.rank();
            let h = &t[off..off + n];
            let lp = WeylLoop::new(&d.group)?;
            let mut spec = vec![Integer::ZERO; ord as usize];
            for (nu, m) in simple_dom_char(&lambda[off..off + n], None, d)? {
                lp.for_each(&nu, |w| {
                    let i = entry::modulo(entry::inner(w, h)?, ord)?;
                    spec[i as usize] += &m;
                    Ok(())
                })?;
            }
            let sp = Poly::from_terms(1, spec.into_iter().enumerate().map(|(i, c)| (vec![i as Entry], c)))?;
            x = sp.mul(&x)?.mod_exponents(&[ord])?;
        }
        result.add_poly(&x, c);
    }
    Ok(result.into_poly())
}

/// Inverse of branching: given a module `p` of the subgroup `h` and an
/// inverse restriction matrix `m` (rank h × rank g) with denominator `d`,
/// lift the dominant weights to `g` and decompose (LiE's `collect`).
pub fn collect(g: &Group, p: &Poly, h: &Group, m: &Matrix, d: Entry) -> Result<Poly> {
    check_dominant_terms(h, p)?;
    if m.rows() != h.rank() {
        return invalid("Number of rows of inverse restriction matrix should match rank subgroup.");
    }
    if m.cols() != g.rank() {
        return invalid("Number of columns of inverse restriction matrix should match Lie rank.");
    }
    if d <= 0 {
        return invalid("Denominator in collect should be positive.");
    }
    let dc = dom_char_poly(h, p)?;
    let s = g.ss_rank();
    let mut acc = PolyAccumulator::new(g.rank());
    for (e, c) in dc.terms() {
        let mut w = m.vec_mul(e)?;
        if w[..s].iter().any(|&x| x < 0) {
            continue;
        }
        if d != 1 {
            for x in w.iter_mut() {
                if *x % d != 0 {
                    return invalid("Collected weight not integral.");
                }
                *x /= d;
            }
        }
        acc.add_term(&w, c);
    }
    decompose_character(g, &acc.into_poly())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(s: &str) -> Group {
        s.parse().unwrap()
    }

    #[test]
    fn dimensions() {
        assert_eq!(dim(&g("E8"), &[1, 0, 0, 0, 0, 0, 0, 0]).unwrap(), 3875);
        assert_eq!(dim(&g("A2"), &[1, 1]).unwrap(), 8);
    }

    #[test]
    fn characters_sum_to_dimension() {
        for (name, lambda) in [("A2", vec![2, 1]), ("B3", vec![1, 0, 1]), ("G2", vec![1, 1]), ("F4", vec![0, 0, 0, 1]), ("E6", vec![1, 0, 0, 0, 0, 1])] {
            let gr = g(name);
            let dc = dom_char(&gr, &lambda).unwrap();
            let total: Integer = dc.terms().map(|(e, c)| c * gr.orbit_size(e).unwrap()).sum();
            assert_eq!(total, dim(&gr, &lambda).unwrap(), "{name}");
            assert_eq!(decomp(&gr, &dc).unwrap(), Poly::x(&lambda), "{name}");
        }
    }

    #[test]
    fn tensor_dimensions() {
        let gr = g("C3");
        let a = Poly::x(&[1, 0, 1]);
        let b = Poly::x(&[0, 1, 0]);
        let t = tensor(&gr, &a, &b).unwrap();
        assert_eq!(dim_poly(&gr, &t).unwrap(), dim_poly(&gr, &a).unwrap() * dim_poly(&gr, &b).unwrap());
    }
}
