//! Bruhat order and Kazhdan–Lusztig polynomials of Weyl groups (port of
//! the Coxeter group part of `box/coxeter.c`).
//!
//! Internally a Weyl group element `w` is represented by the regular
//! vector `rho·w` (weight coordinates, semisimple part), which determines
//! it uniquely. Weyl words follow LiE's conventions (letters `1..=s`).
//! Polynomials in `q` are [`Poly`]s in one variable.

use crate::entry;
use crate::error::Result;
use crate::group::Group;
use crate::matrix::Matrix;
use crate::ordering::{unique_rows, Order};
use crate::poly::Poly;
use crate::Entry;

fn backup(i: usize) -> usize {
    i.saturating_sub(2)
}

/// `rho` acted on by a word.
fn rho_times(g: &Group, word: &[Entry]) -> Result<Vec<Entry>> {
    let mut x = vec![1 as Entry; g.ss_rank()];
    g.act_on_weight(&mut x, word)?;
    Ok(x)
}

/// Number of reflections needed to make `x` dominant (its length).
fn dom_length(g: &Group, x: &[Entry]) -> Result<usize> {
    let mut y = x.to_vec();
    g.make_dominant(&mut y)
}

/// The Bruhat order test on regular vectors (LiE's `Bruhat`): whether the
/// element represented by `x` is below the one represented by `y`.
fn bruhat(g: &Group, x: &[Entry], y: &[Entry]) -> Result<bool> {
    let s = g.ss_rank();
    let (mut x, mut y) = (x.to_vec(), y.to_vec());
    let ic = g.inverse_cartan()?;
    let dc = g.det_cartan()?;
    let t = entry::sub_vec(&x, &y)?;
    let mut delta = vec![0 as Entry; s];
    let mut d: Entry = 0;
    for j in 0..s {
        let mut v: Entry = 0;
        for i in 0..s {
            v = entry::mul_add(t[i], ic.get(i, j), v)?;
        }
        delta[j] = v / dc;
        if delta[j] < 0 {
            return Ok(false);
        }
        d = entry::add(d, delta[j])?;
    }
    let mut i = 0;
    while d > 0 {
        while y[i] >= 0 {
            i += 1;
        }
        g.reflect_weight(&mut y, i)?;
        delta[i] -= y[i];
        d -= y[i];
        if x[i] < 0 {
            g.reflect_weight(&mut x, i)?;
            delta[i] += x[i];
            d += x[i];
        }
        if delta[i] < 0 {
            return Ok(false);
        }
        i = backup(i);
    }
    Ok(true)
}

/// Whether `v ≤ w` in the Bruhat order (LiE's `Bruhat_leq`).
pub fn bruhat_leq(g: &Group, v: &[Entry], w: &[Entry]) -> Result<bool> {
    g.check_word(v)?;
    g.check_word(w)?;
    bruhat(g, &rho_times(g, v)?, &rho_times(g, w)?)
}

/// The words obtained by deleting one letter of the reduced word `w` that
/// remain reduced and (if `lower` is given) stay above `lower`.
fn descendants(g: &Group, w: &[Entry], lower: Option<&[Entry]>) -> Result<Matrix> {
    let l = w.len();
    if l == 0 {
        return Ok(Matrix::zero(0, 0));
    }
    let s = g.ss_rank();
    let mut result = Matrix::zero(0, l - 1);
    for i in 0..l {
        let mut x = vec![1 as Entry; s];
        let mut reduced = true;
        for (j, &wj) in w.iter().enumerate() {
            if j == i {
                continue;
            }
            let k = (wj - 1) as usize;
            if x[k] > 0 {
                g.reflect_weight(&mut x, k)?;
            } else {
                reduced = false;
                break;
            }
        }
        if reduced && lower.map_or(Ok(true), |lw| bruhat(g, lw, &x))? {
            let row: Vec<Entry> = w.iter().enumerate().filter(|&(j, _)| j != i).map(|(_, &x)| x).collect();
            result.push_row(&row)?;
        }
    }
    Ok(result)
}

/// The elements covered by `w` in the Bruhat order, as words obtained by
/// deleting a letter from a reduced expression of `w` (LiE's
/// `Bruhat_desc(w)`).
pub fn bruhat_desc(g: &Group, w: &[Entry]) -> Result<Matrix> {
    let rw = g.reduce(w)?;
    descendants(g, &rw, None)
}

/// Like [`bruhat_desc`], keeping only elements above `v` (LiE's
/// `Bruhat_desc(v,w)`).
pub fn bruhat_desc_rel(g: &Group, v: &[Entry], w: &[Entry]) -> Result<Matrix> {
    g.check_word(v)?;
    let rw = g.reduce(w)?;
    descendants(g, &rw, Some(&rho_times(g, v)?))
}

/// The regular vectors one level down from those in `m`, staying above
/// `lwb` (LiE's `Bh_descs`).
fn bh_descs(g: &Group, m: &Matrix, lwb: &[Entry]) -> Result<Matrix> {
    let s = g.ss_rank();
    let mut descs = Matrix::zero(0, s);
    for row in m.iter_rows() {
        let w = g.weyl_word(&pad(g, row))?;
        let l = w.len();
        for i in 0..l {
            let mut x = vec![1 as Entry; s];
            let mut ok = true;
            for j in (0..l).rev() {
                if j == i {
                    continue;
                }
                let k = (w[j] - 1) as usize;
                if x[k] > 0 {
                    g.reflect_weight(&mut x, k)?;
                } else {
                    ok = false;
                    break;
                }
            }
            if ok && bruhat(g, lwb, &x)? {
                descs.push_row(&x)?;
            }
        }
    }
    Ok(unique_rows(&descs, &Order::LexIncr))
}

/// Extend a semisimple vector with zero toral coordinates.
fn pad(g: &Group, v: &[Entry]) -> Vec<Entry> {
    let mut r = v.to_vec();
    r.resize(g.rank(), 0);
    r
}

fn q_power(k: Entry) -> Poly {
    Poly::x(&[k])
}

/// The R-polynomial recursion (LiE's `R`); `d = l(y) - l(x)`.
fn r_rec(g: &Group, x: &[Entry], y: &[Entry], mut k: Entry, mut d: i64) -> Result<Poly> {
    let s = g.ss_rank();
    let (mut x, mut y) = (x.to_vec(), y.to_vec());
    let q_1 = q_power(1).sub(&Poly::one(1))?;
    let mut sum = Poly::zero(1);
    while d > 0 {
        if !bruhat(g, &x, &y)? {
            return Ok(sum);
        }
        let mut i = 0;
        loop {
            while i < s && !(x[i] < 0 && y[i] < 0) {
                i += 1;
            }
            if i == s {
                break;
            }
            g.reflect_weight(&mut x, i)?;
            g.reflect_weight(&mut y, i)?;
            i = backup(i);
        }
        let i = (0..s).find(|&i| y[i] < 0).expect("y is not the identity");
        g.reflect_weight(&mut y, i)?;
        sum = sum.add(&q_1.mul(&r_rec(g, &x, &y, k, d - 1)?)?)?;
        g.reflect_weight(&mut x, i)?;
        d -= 2;
        k += 1;
    }
    if d == 0 && x == y {
        sum = sum.add(&q_power(k))?;
    }
    Ok(sum)
}

/// The R-polynomial `R_{x,y}(q)` (LiE's `R_poly`).
pub fn r_poly(g: &Group, x: &[Entry], y: &[Entry]) -> Result<Poly> {
    let x = g.canonical(x)?;
    let y = g.canonical(y)?;
    let v = rho_times(g, &x)?;
    let w = rho_times(g, &y)?;
    let d = dom_length(g, &pad(g, &w))? as i64 - dom_length(g, &pad(g, &v))? as i64;
    r_rec(g, &v, &w, 0, d)
}

/// The Kazhdan–Lusztig recursion (LiE's `KL`), returning `q^e P_{x,y}`;
/// `d = l(y) - l(x)`.
fn kl_rec(g: &Group, x: &[Entry], y: &[Entry], e: Entry, d: i64) -> Result<Poly> {
    let s = g.ss_rank();
    let (mut x, mut y) = (x.to_vec(), y.to_vec());
    let mut d = d;
    if d < 0 || !bruhat(g, &x, &y)? {
        return Ok(Poly::zero(1));
    }
    if d < 3 {
        return Ok(q_power(e));
    }
    loop {
        let mut i = 0;
        loop {
            while i < s && !(x[i] > 0 && y[i] < 0) {
                i += 1;
            }
            if i == s {
                break;
            }
            g.reflect_weight(&mut x, i)?;
            d -= 1;
            if d < 3 {
                return Ok(q_power(e));
            }
            i = backup(i);
        }
        let mut i = 0;
        while i < s {
            if y[i] < 0 {
                g.reflect_weight(&mut y, i)?;
                if bruhat(g, &x, &y)? {
                    g.reflect_weight(&mut y, i)?;
                } else {
                    g.reflect_weight(&mut x, i)?;
                    break;
                }
            }
            i += 1;
        }
        if i >= s {
            break;
        }
    }
    let i = (0..s).find(|&i| y[i] < 0).expect("y is not the identity");
    g.reflect_weight(&mut y, i)?;
    d -= 1;
    let pxy = kl_rec(g, &x, &y, e + 1, d)?;
    let mut xs = x.clone();
    g.reflect_weight(&mut xs, i)?;
    let mut result = kl_rec(g, &xs, &y, e, d + 1)?.add(&pxy)?;
    let mut level = Matrix::from_rows(&[y.clone()])?;
    level = bh_descs(g, &level, &x)?;
    d -= 1;
    let mut c: Entry = 1;
    loop {
        for z in level.iter_rows() {
            if z[i] < 0 {
                let pzy = kl_rec(g, z, &y, 0, 2 * c - 1)?;
                let mu = pzy.coef_of(&[c - 1])?;
                if !mu.is_zero() {
                    result = result.add_scaled(&kl_rec(g, &x, z, e + c, d)?, &-mu)?;
                }
            }
        }
        if d < 2 {
            break;
        }
        level = bh_descs(g, &level, &x)?;
        level = bh_descs(g, &level, &x)?;
        d -= 2;
        c += 1;
    }
    Ok(result)
}

/// The Kazhdan–Lusztig polynomial `P_{x,y}(q)` (LiE's `KL_poly`).
pub fn kl_poly(g: &Group, x: &[Entry], y: &[Entry]) -> Result<Poly> {
    g.check_word(x)?;
    g.check_word(y)?;
    let v = rho_times(g, x)?;
    let w = rho_times(g, y)?;
    let d = dom_length(g, &pad(g, &w))? as i64 - dom_length(g, &pad(g, &v))? as i64;
    kl_rec(g, &v, &w, 0, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bruhat_basics() {
        let g: Group = "A2".parse().unwrap();
        assert!(bruhat_leq(&g, &[1], &[1, 2]).unwrap());
        assert!(!bruhat_leq(&g, &[1, 2], &[1]).unwrap());
        assert!(bruhat_leq(&g, &[], &[2, 1, 2]).unwrap());
        assert_eq!(bruhat_desc(&g, &[1, 2, 1]).unwrap().rows(), 2);
    }

    #[test]
    fn kl_trivial_cases() {
        // P_{e,w} = 1 for all w in A2 (all Schubert varieties smooth).
        let g: Group = "A2".parse().unwrap();
        assert_eq!(kl_poly(&g, &[], &[1, 2, 1]).unwrap(), Poly::one(1));
        // A3: P_{s2, s2 s1 s3 s2} = 1 + q.
        let g: Group = "A3".parse().unwrap();
        let p = kl_poly(&g, &[2], &[2, 1, 3, 2]).unwrap();
        assert_eq!(p, Poly::one(1).add(&Poly::x(&[1])).unwrap());
    }
}
