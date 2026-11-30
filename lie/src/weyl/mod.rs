//! Weyl group computations (port of `box/weyl.c`, the Weyl group parts of
//! `box/coxeter.c`, `box/orbit.c` and `box/weylloop.c`).
//!
//! Weyl words use LiE's numbering of simple reflections `1..=s`; entries `0`
//! are ignored.

mod orbit;
mod weylloop;

pub use orbit::orbit;
pub use weylloop::WeylLoop;

use crate::entry;
use crate::error::{invalid, Result};
use crate::group::{classify_cartan, weyl_order_simple, Group};
use crate::integer::Integer;
use crate::matrix::Matrix;
use crate::poly::Poly;
use crate::Entry;

/// LiE's `backup`: step back two positions after a reflection.
#[inline]
fn backup(i: usize) -> usize {
    i.saturating_sub(2)
}

impl Group {
    /// Apply the simple reflection `i` (0-based) to a weight, in place.
    #[inline]
    pub fn reflect_weight(&self, w: &mut [Entry], i: usize) -> Result<()> {
        let wi = w[i];
        if wi == 0 {
            return Ok(());
        }
        w[i] = entry::neg(wi)?;
        for &(j, c) in &self.data().weight_nbrs[i] {
            w[j] = entry::sub(w[j], entry::mul(c, wi)?)?;
        }
        Ok(())
    }

    /// Apply the simple reflection `i` (0-based) to a root (root
    /// coordinates), in place.
    #[inline]
    pub fn reflect_root(&self, a: &mut [Entry], i: usize) -> Result<()> {
        let mut c = entry::neg(a[i])?;
        for &(j, cji) in &self.data().root_nbrs[i] {
            c = entry::sub(c, entry::mul(cji, a[j])?)?;
        }
        a[i] = c;
        Ok(())
    }

    /// Check that all entries of a Weyl word lie in `0..=s`.
    pub fn check_word(&self, word: &[Entry]) -> Result<()> {
        let s = self.ss_rank() as Entry;
        for &w in word {
            if w < 0 {
                return invalid("Weyl word entries should not be negative.");
            }
            if w > s {
                return invalid("Weyl word entries should not exceed semisimple rank.");
            }
        }
        Ok(())
    }

    /// Apply a Weyl word to a weight in place (leftmost letter first;
    /// LiE's `Waction`).
    pub fn act_on_weight(&self, w: &mut [Entry], word: &[Entry]) -> Result<()> {
        for &x in word {
            if x != 0 {
                self.reflect_weight(w, (x - 1) as usize)?;
            }
        }
        Ok(())
    }

    /// Apply a Weyl word to a root in place (LiE's `Wrtaction`).
    pub fn act_on_root(&self, a: &mut [Entry], word: &[Entry]) -> Result<()> {
        for &x in word {
            if x != 0 {
                self.reflect_root(a, (x - 1) as usize)?;
            }
        }
        Ok(())
    }

    /// The image of a weight under a Weyl word (LiE's `W_action(v,w)`).
    pub fn w_action(&self, v: &[Entry], word: &[Entry]) -> Result<Vec<Entry>> {
        self.check_weight(v)?;
        self.check_word(word)?;
        let mut r = v.to_vec();
        self.act_on_weight(&mut r, word)?;
        Ok(r)
    }

    /// The images of all rows of `m` (LiE's `W_action(m,w)`).
    pub fn w_action_matrix(&self, m: &Matrix, word: &[Entry]) -> Result<Matrix> {
        if m.cols() != self.rank() {
            return invalid("Size of weights should equal Lie rank.");
        }
        self.check_word(word)?;
        let mut r = m.clone();
        for i in 0..r.rows() {
            self.act_on_weight(r.row_mut(i), word)?;
        }
        Ok(r)
    }

    /// The image of a polynomial (LiE's `W_action(p,w)`).
    pub fn w_action_poly(&self, p: &Poly, word: &[Entry]) -> Result<Poly> {
        self.check_poly(p)?;
        self.check_word(word)?;
        p.map_terms(p.nvars(), |e| {
            let mut v = e.to_vec();
            self.act_on_weight(&mut v, word)?;
            Ok(v)
        })
    }

    /// The `r`×`r` matrix of a Weyl word acting on weights (LiE's
    /// `W_action(w)`).
    pub fn weyl_matrix(&self, word: &[Entry]) -> Result<Matrix> {
        self.check_word(word)?;
        let mut m = Matrix::identity(self.rank());
        for i in 0..m.rows() {
            self.act_on_weight(m.row_mut(i), word)?;
        }
        Ok(m)
    }

    /// The image of a root (LiE's `W_rt_action(v,w)`).
    pub fn w_rt_action(&self, v: &[Entry], word: &[Entry]) -> Result<Vec<Entry>> {
        self.check_root_size(v)?;
        self.check_word(word)?;
        let mut r = v.to_vec();
        self.act_on_root(&mut r, word)?;
        Ok(r)
    }

    /// The images of the rows of `m` as roots (LiE's `W_rt_action(m,w)`).
    pub fn w_rt_action_matrix(&self, m: &Matrix, word: &[Entry]) -> Result<Matrix> {
        if m.cols() != self.ss_rank() {
            return invalid("Size of roots should equal semisimple rank.");
        }
        self.check_word(word)?;
        let mut r = m.clone();
        for i in 0..r.rows() {
            self.act_on_root(r.row_mut(i), word)?;
        }
        Ok(r)
    }

    /// The `s`×`s` matrix of a Weyl word acting on roots (LiE's
    /// `W_rt_action(w)`).
    pub fn weyl_root_matrix(&self, word: &[Entry]) -> Result<Matrix> {
        self.check_word(word)?;
        let mut m = Matrix::identity(self.ss_rank());
        for i in 0..m.rows() {
            self.act_on_root(m.row_mut(i), word)?;
        }
        Ok(m)
    }

    /// Make a weight dominant in place, returning the number of reflections
    /// applied (the length of the Weyl group element used).
    pub fn make_dominant(&self, w: &mut [Entry]) -> Result<usize> {
        let s = self.ss_rank();
        let (mut i, mut l) = (0, 0);
        if s == 0 {
            return Ok(0);
        }
        loop {
            while w[i] >= 0 {
                i += 1;
                if i == s {
                    return Ok(l);
                }
            }
            self.reflect_weight(w, i)?;
            l += 1;
            i = backup(i);
        }
    }

    /// The dominant weight in the orbit of `v` (LiE's `dominant(v)`).
    pub fn dominant(&self, v: &[Entry]) -> Result<Vec<Entry>> {
        self.check_weight(v)?;
        let mut r = v.to_vec();
        self.make_dominant(&mut r)?;
        Ok(r)
    }

    /// Each row made dominant (LiE's `dominant(m)`).
    pub fn dominant_matrix(&self, m: &Matrix) -> Result<Matrix> {
        if m.cols() != self.rank() {
            return invalid("Size of weights should equal Lie rank.");
        }
        let mut r = m.clone();
        for i in 0..r.rows() {
            self.make_dominant(r.row_mut(i))?;
        }
        Ok(r)
    }

    /// Each term's exponent made dominant (LiE's `dominant(p)`).
    pub fn dominant_poly(&self, p: &Poly) -> Result<Poly> {
        self.check_poly(p)?;
        p.map_terms(p.nvars(), |e| {
            let mut v = e.to_vec();
            self.make_dominant(&mut v)?;
            Ok(v)
        })
    }

    /// The word recorded while making `lambda` dominant; `len` is its length
    /// if known (LiE's `Wwordv`).
    fn word_to_dominant(&self, lambda: &[Entry], len: Option<usize>) -> Result<Vec<Entry>> {
        let s = self.ss_rank();
        let mut x = lambda[..s].to_vec();
        let mut word = Vec::with_capacity(len.unwrap_or(0));
        if s == 0 {
            return Ok(word);
        }
        let mut i = 0;
        loop {
            while x[i] >= 0 {
                i += 1;
                if i == s {
                    return Ok(word);
                }
            }
            self.reflect_weight(&mut x, i)?;
            word.push(i as Entry + 1);
            i = backup(i);
        }
    }

    /// A reduced word `w` such that `lambda * w` is dominant (LiE's
    /// `W_word(v)`).
    pub fn weyl_word(&self, lambda: &[Entry]) -> Result<Vec<Entry>> {
        self.check_weight(lambda)?;
        self.word_to_dominant(lambda, None)
    }

    /// A word for the Weyl group element with matrix `m` acting on weights
    /// (LiE's `W_word(m)`).
    pub fn weyl_word_of_matrix(&self, m: &Matrix) -> Result<Vec<Entry>> {
        let (s, r) = (self.ss_rank(), self.rank());
        if m.rows() != m.cols() || m.rows() != r {
            return invalid("Matrix should be square, of size Lie rank.");
        }
        let mut y = vec![1 as Entry; s];
        let mut x = vec![0 as Entry; s];
        for (j, xj) in x.iter_mut().enumerate() {
            for (i, yi) in y.iter().enumerate() {
                *xj = entry::mul_add(*yi, m.get(i, j), *xj)?;
            }
        }
        let mut i = 0;
        let mut l = 0;
        if s > 0 {
            'outer: loop {
                while x[i] >= 0 {
                    i += 1;
                    if i == s {
                        break 'outer;
                    }
                }
                self.reflect_weight(&mut x, i)?;
                self.reflect_weight(&mut y, i)?;
                l += 1;
                i = backup(i);
            }
        }
        let word = self.word_to_dominant(&y, Some(l))?;
        if self.weyl_matrix(&word)? != *m {
            return invalid("Matrix does not correspond to a Weyl group element.");
        }
        Ok(word)
    }

    /// Length of a Weyl group element (LiE's `length`).
    pub fn length(&self, word: &[Entry]) -> Result<usize> {
        self.check_word(word)?;
        let mut x = vec![1 as Entry; self.ss_rank()];
        let mut l: i64 = 0;
        for &w in word {
            if w > 0 {
                let i = (w - 1) as usize;
                l += if x[i] > 0 { 1 } else { -1 };
                self.reflect_weight(&mut x, i)?;
            }
        }
        Ok(l as usize)
    }

    /// The lexicographically first reduced expression of a Weyl group
    /// element (LiE's `canonical(w)`).
    pub fn canonical(&self, word: &[Entry]) -> Result<Vec<Entry>> {
        self.check_word(word)?;
        let mut x = vec![1 as Entry; self.ss_rank()];
        let mut l = word.len() as i64;
        for &w in word.iter().rev() {
            if w > 0 {
                let i = (w - 1) as usize;
                self.reflect_weight(&mut x, i)?;
                if x[i] > 0 {
                    l -= 2;
                }
            } else {
                l -= 1;
            }
        }
        self.word_to_dominant(&x, Some(l.max(0) as usize))
    }

    /// Canonical words of the rows of `m`, padded with zeros (LiE's
    /// `canonical(m)`).
    pub fn canonical_matrix(&self, m: &Matrix) -> Result<Matrix> {
        let mut result = Matrix::zero(m.rows(), m.cols());
        for k in 0..m.rows() {
            let c = self.canonical(m.row(k))?;
            result.row_mut(k)[..c.len()].copy_from_slice(&c);
        }
        Ok(result)
    }

    /// The vector with zeros at the reflections in `I` and ones elsewhere.
    fn fix_vec(&self, set: &[Entry]) -> Result<Vec<Entry>> {
        let s = self.ss_rank();
        let mut x = vec![1 as Entry; s];
        for &e in set {
            if e <= 0 || e > s as Entry {
                return invalid(format!("Reflection {e} is out of range."));
            }
            x[(e - 1) as usize] = 0;
        }
        Ok(x)
    }

    /// Reduce `word` modulo the parabolic subgroup generated by `left` on
    /// the left (LiE's `l_reduce`): the minimal length representative of
    /// the coset `W_L w`.
    pub fn l_reduce(&self, left: &[Entry], word: &[Entry]) -> Result<Vec<Entry>> {
        self.check_word(word)?;
        let mut w = word.to_vec();
        let s = self.ss_rank();
        let mut x = self.fix_vec(left)?;
        let mut y = vec![0 as Entry; s];
        for i in 0..w.len() {
            if w[i] == 0 {
                continue;
            }
            let wi = (w[i] - 1) as usize;
            if x[wi] == 0 {
                w[i] = 0;
                continue;
            }
            self.reflect_weight(&mut x, wi)?;
            if x[wi] > 0 {
                y.copy_from_slice(&x);
                let mut j = i;
                loop {
                    j -= 1;
                    if w[j] != 0 {
                        let k = (w[j] - 1) as usize;
                        if y[k] < 0 {
                            self.reflect_weight(&mut y, k)?;
                        } else {
                            break;
                        }
                    }
                }
                w[j] = 0;
                w[i] = 0;
            }
        }
        Ok(w.into_iter().filter(|&x| x != 0).collect())
    }

    /// A reduced expression of a Weyl group element (LiE's `reduce`).
    pub fn reduce(&self, word: &[Entry]) -> Result<Vec<Entry>> {
        self.l_reduce(&[], word)
    }

    /// Reduce modulo a parabolic subgroup on the right (LiE's `r_reduce`).
    pub fn r_reduce(&self, word: &[Entry], right: &[Entry]) -> Result<Vec<Entry>> {
        let rev: Vec<Entry> = word.iter().rev().copied().collect();
        let mut r = self.l_reduce(right, &rev)?;
        r.reverse();
        Ok(r)
    }

    /// Reduce modulo parabolic subgroups on both sides (LiE's `lr_reduce`):
    /// the minimal length representative of `W_L w W_R`.
    pub fn lr_reduce(&self, left: &[Entry], word: &[Entry], right: &[Entry]) -> Result<Vec<Entry>> {
        let mut w = self.l_reduce(left, word)?;
        let mut x = self.fix_vec(right)?;
        for i in (0..w.len()).rev() {
            let wi = (w[i] - 1) as usize;
            if x[wi] == 0 {
                w[i] = 0;
            } else {
                self.reflect_weight(&mut x, wi)?;
            }
        }
        Ok(w.into_iter().filter(|&x| x != 0).collect())
    }

    /// A reduced word for the longest element (LiE's `long_word`).
    pub fn long_word(&self) -> Result<Vec<Entry>> {
        let mut v = vec![-1 as Entry; self.rank()];
        v[self.ss_rank()..].iter_mut().for_each(|x| *x = 0);
        self.word_to_dominant(&v, Some(self.num_positive_roots()))
    }

    /// Rows of `m` that are dominant weights (LiE's `filter_dom(m)`).
    pub fn filter_dominant_matrix(&self, m: &Matrix) -> Result<Matrix> {
        if m.cols() != self.rank() {
            return invalid("Size of weights should equal Lie rank.");
        }
        let rows: Vec<&[Entry]> = m.iter_rows().filter(|r| self.is_dominant(r)).collect();
        Matrix::from_rows_with_cols(m.cols(), &rows)
    }

    /// Terms of `p` with dominant exponents (LiE's `filter_dom(p)`).
    pub fn filter_dominant_poly(&self, p: &Poly) -> Result<Poly> {
        self.check_poly(p)?;
        Poly::from_terms(p.nvars(), p.terms().filter(|(e, _)| self.is_dominant(e)).map(|(e, c)| (e, c.clone())))
    }

    /// Order of the parabolic subgroup generated by the simple reflections
    /// in `set` (LiE's `W_order(I)`).
    pub fn sub_weyl_order(&self, set: &[Entry]) -> Result<Integer> {
        let s = self.ss_rank() as Entry;
        let mut idx: Vec<usize> = Vec::new();
        for &e in set {
            if e <= 0 || e > s {
                return invalid(format!("Reflection {e} is out of range."));
            }
            idx.push((e - 1) as usize);
        }
        idx.sort_unstable();
        idx.dedup();
        Ok(self.parabolic_order(&idx))
    }

    /// Order of the parabolic subgroup on the given (0-based, distinct)
    /// simple reflections.
    fn parabolic_order(&self, idx: &[usize]) -> Integer {
        if idx.is_empty() {
            return Integer::ONE;
        }
        let c = self.ss_cartan();
        let mut sub = Matrix::zero(idx.len(), idx.len());
        for (a, &i) in idx.iter().enumerate() {
            for (b, &j) in idx.iter().enumerate() {
                sub.set(a, b, c.get(i, j));
            }
        }
        classify_cartan(&sub).expect("subdiagram of a Dynkin diagram").iter().map(|comp| weyl_order_simple(&comp.group)).product()
    }

    /// Size of the Weyl group orbit of a weight (LiE's `W_orbit_size`).
    pub fn orbit_size(&self, v: &[Entry]) -> Result<Integer> {
        self.check_weight(v)?;
        let mut x = v.to_vec();
        self.make_dominant(&mut x)?;
        let zeros: Vec<usize> = (0..self.ss_rank()).filter(|&i| x[i] == 0).collect();
        self.weyl_order().div_trunc(&self.parabolic_order(&zeros))
    }

    /// The Weyl group orbit of a weight, starting with the dominant weight
    /// and ordered by increasing length (LiE's `W_orbit(v)`).
    pub fn weyl_orbit(&self, v: &[Entry]) -> Result<Matrix> {
        self.check_weight(v)?;
        Ok(self.orbit_bfs(v, false)?.0)
    }

    /// The orbit graph: row `k` lists, for each simple reflection, the
    /// 0-based index in [`Group::weyl_orbit`] of the image of orbit element
    /// `k` (LiE's `W_orbit_graph`, which also uses 0-based indices).
    pub fn weyl_orbit_graph(&self, v: &[Entry]) -> Result<Matrix> {
        self.check_weight(v)?;
        Ok(self.orbit_bfs(v, true)?.1.unwrap())
    }

    fn orbit_bfs(&self, v: &[Entry], graph: bool) -> Result<(Matrix, Option<Matrix>)> {
        let (r, s) = (self.rank(), self.ss_rank());
        let mut lambda = v.to_vec();
        self.make_dominant(&mut lambda)?;
        let size = self.orbit_size(&lambda)?.to_i64().ok_or(crate::LieError::Overflow)? as usize;
        let mut m = Matrix::zero(0, r);
        m.push_row(&lambda)?;
        let mut g = if graph { Some(Matrix::zero(size, s)) } else { None };
        let (mut level_start, mut level_end) = (0, 1);
        let mut next: std::collections::HashMap<Vec<Entry>, usize> = std::collections::HashMap::new();
        let mut w = vec![0; r];
        while level_start < level_end {
            next.clear();
            for k in level_start..level_end {
                for i in 0..s {
                    let mki = m.get(k, i);
                    if mki > 0 {
                        w.copy_from_slice(m.row(k));
                        self.reflect_weight(&mut w, i)?;
                        let j = match next.get(&w) {
                            Some(&j) => j,
                            None => {
                                let j = m.rows();
                                m.push_row(&w)?;
                                next.insert(w.clone(), j);
                                j
                            }
                        };
                        if let Some(g) = g.as_mut() {
                            g.set(k, i, j as Entry);
                            g.set(j, i, k as Entry);
                        }
                    } else if mki == 0
                        && let Some(g) = g.as_mut() {
                            g.set(k, i, k as Entry);
                        }
                }
            }
            level_start = level_end;
            level_end = m.rows();
        }
        debug_assert_eq!(m.rows(), size);
        Ok((m, g))
    }

    /// The Weyl group orbit of a root, in root coordinates (LiE's
    /// `W_rt_orbit`).
    pub fn weyl_root_orbit(&self, alpha: &[Entry]) -> Result<Matrix> {
        self.check_root_size(alpha)?;
        let s = self.ss_rank();
        let x = self.cartan().vec_mul(alpha)?;
        let orbit = self.orbit_bfs(&x, false)?.0;
        let ic = self.inverse_cartan()?;
        let dc = self.det_cartan()?;
        let mut result = Matrix::zero(orbit.rows(), s);
        for k in 0..orbit.rows() {
            let row = orbit.row(k);
            for j in 0..s {
                let mut sum: Entry = 0;
                for (i, &ri) in row[..s].iter().enumerate() {
                    sum = entry::mul_add(ri, ic.get(i, j), sum)?;
                }
                result.set(k, j, sum / dc);
            }
        }
        Ok(result)
    }

    /// The sum of the orbits of the terms of `p`, each with its coefficient
    /// (LiE's `W_orbit(p)`).
    pub fn weyl_orbit_poly(&self, p: &Poly) -> Result<Poly> {
        self.check_poly(p)?;
        let dom = self.dominant_poly(p)?;
        let mut terms = Vec::new();
        for (e, c) in dom.terms() {
            let orbit = self.orbit_bfs(e, false)?.0;
            for row in orbit.iter_rows() {
                terms.push((row.to_vec(), c.clone()));
            }
        }
        Poly::from_terms(p.nvars(), terms)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(s: &str) -> Group {
        s.parse().unwrap()
    }

    #[test]
    fn words() {
        let a3 = g("A3");
        assert_eq!(a3.long_word().unwrap(), vec![1, 2, 1, 3, 2, 1]);
        assert_eq!(a3.weyl_word(&[-1, 2, -3]).unwrap(), vec![1, 3, 2, 1]);
        assert_eq!(a3.length(&[1, 1, 2]).unwrap(), 1);
        assert_eq!(a3.reduce(&[1, 2, 1, 2]).unwrap().len(), 2);
    }

    #[test]
    fn orbits() {
        let e6 = g("E6");
        let o = e6.weyl_orbit(&[1, 0, 0, 0, 0, 0]).unwrap();
        assert_eq!(o.rows(), 27);
        assert_eq!(e6.orbit_size(&[1, 1, 1, 1, 1, 1]).unwrap(), e6.weyl_order());
        assert_eq!(g("B3").weyl_root_orbit(&[1, 0, 0]).unwrap().rows(), 12);
    }
}
