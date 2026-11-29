//! Symmetric groups, partitions and tableaux (port of `box/symg.c` and
//! `box/lr.c`).
//!
//! Conventions as in LiE:
//! * a partition is a weakly decreasing vector of non-negative entries;
//! * a (standard) tableau with `n` squares is a vector `t` of length `n`
//!   where `t[i]` is the (1-based) row containing the entry `i+1`;
//! * permutations are vectors of the values `1..=n`.

use crate::entry;
use crate::error::{invalid, Result};
use crate::integer::Integer;
use crate::matrix::Matrix;
use crate::poly::{Poly, PolyAccumulator};
use crate::Entry;

/// Check that `lambda` is a partition; returns its size (LiE's
/// `check_part`).
pub fn check_part(lambda: &[Entry]) -> Result<Entry> {
    let mut sum: Entry = 0;
    for (i, &x) in lambda.iter().enumerate() {
        if x < 0 {
            return invalid("Negative entry in partition.");
        }
        if i > 0 && x > lambda[i - 1] {
            return invalid("Increasing entries in partition.");
        }
        sum = entry::add(sum, x)?;
    }
    Ok(sum)
}

/// Check that `t` is a standard tableau; returns its shape (LiE's
/// `shape`).
pub fn shape(t: &[Entry]) -> Result<Vec<Entry>> {
    let mut max = 0;
    for &d in t {
        if d <= 0 {
            return invalid("Non-positive number in tableau.");
        }
        max = max.max(d);
    }
    let mut sh = vec![0 as Entry; max as usize];
    for (i, &d) in t.iter().enumerate() {
        let d = (d - 1) as usize;
        sh[d] += 1;
        if d > 0 && sh[d] > sh[d - 1] {
            return invalid(format!("{} at position {} violates tableau condition.", d + 1, i + 1));
        }
    }
    Ok(sh)
}

/// Number of standard tableaux of shape `lambda` (LiE's `n_tabl`), by the
/// hook length formula.
pub fn n_tableaux(lambda: &[Entry]) -> Result<Integer> {
    let n = check_part(lambda)?;
    let conj = transpose_partition(lambda);
    let mut den = Integer::ONE;
    for (i, &li) in lambda.iter().enumerate() {
        for j in 0..li as usize {
            let hook = (li - j as Entry) + (conj[j] - i as Entry) - 1;
            den *= Integer::from(hook);
        }
    }
    Integer::factorial(n as u64).div_trunc(&den)
}

/// The size of the conjugacy class of `S_n` with cycle type `kappa`
/// (LiE's `class_ord`).
pub fn class_order(kappa: &[Entry]) -> Result<Integer> {
    let n = check_part(kappa)?;
    let mut den = Integer::ONE;
    let parts: Vec<Entry> = kappa.iter().copied().filter(|&k| k > 0).collect();
    let mut i = 0;
    while i < parts.len() {
        let k = parts[i];
        let mut c = 0u64;
        while i < parts.len() && parts[i] == k {
            c += 1;
            i += 1;
        }
        den *= Integer::from(k).pow(&Integer::from(c))? * Integer::factorial(c);
    }
    Integer::factorial(n as u64).div_trunc(&den)
}

/// The conjugate (transposed) partition (LiE's `trans_part`); its length
/// is `lambda[0]`.
pub fn transpose_partition(lambda: &[Entry]) -> Vec<Entry> {
    let len = lambda.first().copied().unwrap_or(0).max(0) as usize;
    (0..len).map(|j| lambda.iter().filter(|&&x| x > j as Entry).count() as Entry).collect()
}

/// The sign of permutations with cycle type `lambda` (LiE's `sign_part`).
pub fn sign_part(lambda: &[Entry]) -> Result<Entry> {
    check_part(lambda)?;
    let even = lambda.iter().take_while(|&&x| x > 0).filter(|&&x| x % 2 == 0).count();
    Ok(if even % 2 == 1 { -1 } else { 1 })
}

/// Advance `lambda` to the next partition of the same size in decreasing
/// lexicographic order, in place; `false` if it was the last one (all
/// ones). The slice must have room for the extra part that may appear.
fn next_part_in_place(lambda: &mut [Entry], l: usize) -> bool {
    let mut l = l;
    while l > 0 && lambda[l - 1] == 0 {
        l -= 1;
    }
    let mut avail = 0;
    let mut i = l as isize - 1;
    while i >= 0 && lambda[i as usize] == 1 {
        avail += 1;
        i -= 1;
    }
    if i < 0 {
        return false;
    }
    let mut i = i as usize;
    lambda[i] -= 1;
    let k = lambda[i];
    i += 1;
    avail += 1;
    while avail > k {
        lambda[i] = k;
        avail -= k;
        i += 1;
    }
    lambda[i] = avail;
    i += 1;
    while i < l {
        lambda[i] = 0;
        i += 1;
    }
    true
}

/// The next partition in decreasing lexicographic order (LiE's
/// `next_part`); the last partition `[1,...,1]` is returned unchanged.
pub fn next_part(lambda: &[Entry]) -> Result<Vec<Entry>> {
    if check_part(lambda)? == 0 {
        return Ok(lambda.to_vec());
    }
    let mut l = lambda.len();
    while l > 0 && lambda[l - 1] == 0 {
        l -= 1;
    }
    let mut r = lambda[..l].to_vec();
    r.push(0);
    next_part_in_place(&mut r, l);
    while r.last() == Some(&0) {
        r.pop();
    }
    Ok(r)
}

/// Next permutation in lexicographic order, in place (LiE's `Nextperm`).
pub fn next_perm_in_place(w: &mut [Entry]) -> bool {
    let n = w.len();
    if n <= 1 {
        return false;
    }
    let mut i = n - 2;
    while w[i] >= w[i + 1] {
        if i == 0 {
            return false;
        }
        i -= 1;
    }
    let mut j = n - 1;
    while w[i] >= w[j] {
        j -= 1;
    }
    w.swap(i, j);
    w[i + 1..].reverse();
    true
}

/// The next permutation in lexicographic order (LiE's `next_perm`); the
/// last one is returned unchanged.
pub fn next_perm(v: &[Entry]) -> Vec<Entry> {
    let mut w = v.to_vec();
    next_perm_in_place(&mut w);
    w
}

/// Advance a standard tableau in place (LiE's `Nexttableau`).
fn next_tableau_in_place(t: &mut [Entry]) -> bool {
    let n = t.len();
    if n <= 1 {
        return false;
    }
    let mut lambda = vec![0 as Entry; n + 2];
    let mut skew = vec![0 as Entry; n + 2];
    for &x in t.iter() {
        lambda[x as usize] += 1;
    }
    let mut c = n as Entry;
    let mut found = None;
    for i in (0..n).rev() {
        let r = t[i] as usize;
        lambda[r] -= 1;
        skew[r] += 1;
        if lambda[r] > c {
            found = Some((i, r));
            break;
        }
        c = lambda[r];
    }
    let Some((mut i, mut r)) = found else { return false };
    loop {
        r += 1;
        if !(skew[r] == 0 || lambda[r] == lambda[r - 1]) {
            break;
        }
    }
    t[i] = r as Entry;
    i += 1;
    skew[r] -= 1;
    for r in 1..=n {
        while skew[r] > 0 {
            skew[r] -= 1;
            t[i] = r as Entry;
            i += 1;
        }
    }
    true
}

/// The tableau drawn as text, one row per line, entries right-aligned
/// (LiE's `print_tab`).
pub fn print_tableau(t: &[Entry]) -> Result<String> {
    let rows = shape(t)?.len();
    let n = t.len();
    let (mut d, mut m) = (2, 10);
    while n >= m {
        d += 1;
        m *= 10;
    }
    let mut out = String::new();
    for r in 1..=rows as Entry {
        for (i, &x) in t.iter().enumerate() {
            if x == r {
                out.push_str(&format!("{:>d$}", i + 1));
            }
        }
        out.push('\n');
    }
    out.push('\n');
    Ok(out)
}

/// The next standard tableau of the same shape (LiE's `next_tabl`).
pub fn next_tableau(t: &[Entry]) -> Result<Vec<Entry>> {
    shape(t)?;
    let mut r = t.to_vec();
    next_tableau_in_place(&mut r);
    Ok(r)
}

/// All distinct permutations of the entries of `v`, in lexicographic order
/// (LiE's `sym_orbit`).
pub fn permutations(v: &[Entry]) -> Matrix {
    let mut w = v.to_vec();
    w.sort_unstable();
    let mut m = Matrix::zero(0, w.len());
    loop {
        m.push_row(&w).unwrap();
        if !next_perm_in_place(&mut w) {
            break;
        }
    }
    m
}

/// All partitions of `n`, as rows of length `n`, in decreasing
/// lexicographic order (LiE's `partitions`).
pub fn partitions(n: Entry) -> Result<Matrix> {
    if n < 0 {
        return invalid("Partitions should be taken of non-negative numbers only.");
    }
    if n > 121 {
        return invalid("Too many partitions to generate.");
    }
    let n = n as usize;
    if n == 0 {
        return Ok(Matrix::zero(1, 0));
    }
    let mut m = Matrix::zero(0, n);
    let mut lambda = vec![0 as Entry; n + 1];
    lambda[0] = n as Entry;
    loop {
        m.push_row(&lambda[..n]).unwrap();
        if !next_part_in_place(&mut lambda, n) {
            break;
        }
    }
    Ok(m)
}

/// All standard tableaux of shape `lambda` (LiE's `tableaux`).
pub fn tableaux(lambda: &[Entry]) -> Result<Matrix> {
    let n = check_part(lambda)? as usize;
    let mut t = Vec::with_capacity(n);
    for (j, &lj) in lambda.iter().enumerate() {
        t.extend(std::iter::repeat_n(j as Entry + 1, lj as usize));
    }
    let mut m = Matrix::zero(0, n);
    loop {
        m.push_row(&t)?;
        if !next_tableau_in_place(&mut t) {
            break;
        }
    }
    Ok(m)
}

/// The Robinson–Schensted correspondence from a pair of standard tableaux
/// of equal shape to a permutation (LiE's `RS(P,Q)`).
pub fn rs_permutation(p: &[Entry], q: &[Entry]) -> Result<Vec<Entry>> {
    let n = p.len();
    if n != q.len() {
        return invalid("Tableaux not of same size");
    }
    if shape(p)? != shape(q)? {
        return invalid("Tableaux not of same shape");
    }
    let mut p = p.to_vec();
    let mut sigma = vec![0; n];
    for j in (0..n).rev() {
        let mut r = q[j];
        let mut i = n;
        loop {
            i -= 1;
            if p[i] != r {
                continue;
            }
            r -= 1;
            p[i] = r;
            if r <= 0 {
                break;
            }
        }
        sigma[j] = i as Entry + 1;
    }
    Ok(sigma)
}

/// The Robinson–Schensted correspondence from a permutation to the pair
/// of tableaux `[P; Q]` (LiE's `RS(w)`).
pub fn rs_tableaux(sigma: &[Entry]) -> Result<Matrix> {
    let n = sigma.len();
    if sigma.iter().any(|&x| x < 1 || x > n as Entry) {
        return invalid("No permutation: entry out of range.");
    }
    let mut p = vec![0 as Entry; n];
    let mut q = vec![0 as Entry; n];
    for j in 0..n {
        let mut i = (sigma[j] - 1) as usize;
        let mut r = 1;
        if p[i] != 0 {
            return invalid("Not a permutation.");
        }
        p[i] = r;
        while {
            i += 1;
            i < n
        } {
            if p[i] == r {
                r += 1;
                p[i] = r;
            }
        }
        q[j] = r;
    }
    Matrix::from_rows(&[p, q])
}

/// Boundary ("edge") encoding of a partition: `true` for a vertical step.
fn edges(lambda: &[Entry]) -> Vec<bool> {
    let l = lambda.len();
    let mut e = Vec::new();
    let mut c = 0;
    for r in (0..l).rev() {
        while c < lambda[r] {
            e.push(false);
            c += 1;
        }
        e.push(true);
    }
    e
}

/// Partition (of length `l`) encoded by an edge sequence.
fn from_edges(e: &[bool], l: usize) -> Vec<Entry> {
    let mut lambda = vec![0; l];
    let (mut r, mut c) = (l, 0);
    for &v in e {
        if r == 0 {
            break;
        }
        if v {
            r -= 1;
            lambda[r] = c;
        } else {
            c += 1;
        }
    }
    lambda
}

/// Strip trailing zero parts.
fn trim(lambda: &[Entry]) -> &[Entry] {
    let mut l = lambda.len();
    while l > 0 && lambda[l - 1] == 0 {
        l -= 1;
    }
    &lambda[..l]
}

/// The irreducible character of `S_n` labelled by `lambda`, as a
/// polynomial `Σ χ(μ) X[μ]` over the cycle types `μ` (padded to length
/// `n`) (LiE's `sym_char(lambda)`), by the Murnaghan–Nakayama rule.
pub fn mn_char(lambda: &[Entry]) -> Result<Poly> {
    let n = check_part(lambda)? as usize;
    if n == 0 {
        return Ok(Poly::one(0));
    }
    let lambda = trim(lambda);
    let l = lambda.len();
    let mut e = edges(lambda);
    let d = e.len();
    // Which hook sizes occur at all (hooks are removed largest first).
    let candidate: Vec<bool> = (0..d).map(|r| r >= 2 && (0..d - r).any(|j| !e[j] && e[j + r])).collect();
    let mut acc = PolyAccumulator::new(n);
    let mut mu = Vec::new();
    #[allow(clippy::too_many_arguments)]
    fn rec(
        e: &mut [bool],
        max_r: usize,
        k: usize,
        mu: &mut Vec<Entry>,
        candidate: &[bool],
        l: usize,
        n: usize,
        acc: &mut PolyAccumulator,
    ) -> Result<()> {
        let d = e.len();
        for r in (2..=max_r).rev() {
            if !candidate[r] {
                continue;
            }
            for j in 0..d - r {
                if !e[j] && e[j + r] {
                    let leg = e[j + 1..j + r].iter().filter(|&&v| v).count();
                    e[j] = true;
                    e[j + r] = false;
                    mu.push(r as Entry);
                    rec(e, r, k + leg, mu, candidate, l, n, acc)?;
                    mu.pop();
                    e[j] = false;
                    e[j + r] = true;
                }
            }
        }
        let rest = from_edges(e, l);
        let s: Entry = rest.iter().sum();
        let mut m = mu.clone();
        m.extend(std::iter::repeat_n(1, s as usize));
        m.resize(n, 0);
        let c = n_tableaux(&rest)?;
        acc.add_term(&m, &if k % 2 == 1 { -c } else { c });
        Ok(())
    }
    rec(&mut e, d.saturating_sub(1), 0, &mut mu, &candidate, l, n, &mut acc)?;
    Ok(acc.into_poly())
}

/// The value of the irreducible character `lambda` of `S_n` on the class
/// of cycle type `mu` (LiE's `sym_char(lambda,mu)`).
pub fn mn_char_value(lambda: &[Entry], mu: &[Entry]) -> Result<Integer> {
    let n = check_part(lambda)?;
    if n != check_part(mu)? {
        return invalid("Partitions should be of the same number.");
    }
    if n == 0 {
        return Ok(Integer::ONE);
    }
    let lambda = trim(lambda);
    let l = lambda.len();
    let parts: Vec<usize> = trim(mu).iter().map(|&x| x as usize).filter(|&x| x >= 2).collect();
    let mut e = edges(lambda);
    fn rec(e: &mut [bool], parts: &[usize], k: usize, l: usize) -> Result<Integer> {
        let Some((&r, rest)) = parts.split_first() else {
            let c = n_tableaux(&from_edges(e, l))?;
            return Ok(if k % 2 == 1 { -c } else { c });
        };
        let d = e.len();
        let mut total = Integer::ZERO;
        for j in 0..d.saturating_sub(r) {
            if !e[j] && e[j + r] {
                let leg = e[j + 1..j + r].iter().filter(|&&v| v).count();
                e[j] = true;
                e[j + r] = false;
                total += rec(e, rest, k + leg, l)?;
                e[j] = false;
                e[j + r] = true;
            }
        }
        Ok(total)
    }
    rec(&mut e, &parts, 0, l)
}

/// Littlewood–Richardson product of Schur functions in `n` variables
/// (`n = lambda.len() = mu.len()`): `s_λ s_μ = Σ c^ν_{λμ} s_ν`, restricted
/// to partitions `ν` with at most `n` parts (LiE's `LR_tensor(λ,μ)`).
pub fn lr_tensor(lambda: &[Entry], mu: &[Entry]) -> Result<Poly> {
    let n = lambda.len();
    if n != mu.len() {
        return invalid("partitions for LR_tensor should have same number of parts.");
    }
    check_part(lambda)?;
    check_part(mu)?;
    if n == 0 {
        return Ok(Poly::one(0));
    }
    // Fill a tableau T of shape mu with row indices of nu, in the reading
    // order (rows top to bottom, each from right to left), such that T is
    // semistandard and lambda plus each prefix of the reading word stays a
    // partition. Each such T contributes one copy of s_nu.
    let cells: Vec<(usize, usize)> =
        (0..n).flat_map(|i| (0..mu[i] as usize).rev().map(move |j| (i, j))).collect();
    let width = mu[0].max(0) as usize;
    let mut t = vec![vec![usize::MAX; width]; n];
    let mut nu = lambda.to_vec();
    let mut acc = PolyAccumulator::new(n);
    fn rec(
        k: usize,
        cells: &[(usize, usize)],
        mu: &[Entry],
        t: &mut Vec<Vec<usize>>,
        nu: &mut Vec<Entry>,
        acc: &mut PolyAccumulator,
    ) -> Result<()> {
        let Some(&(i, j)) = cells.get(k) else {
            acc.add_term(nu, &Integer::ONE);
            return Ok(());
        };
        let n = nu.len();
        let lo = if i > 0 { t[i - 1][j] + 1 } else { 0 };
        let hi = if j + 1 < mu[i] as usize { t[i][j + 1] } else { n - 1 };
        for v in lo..=hi.min(n - 1) {
            if v > 0 && nu[v] + 1 > nu[v - 1] {
                continue;
            }
            nu[v] += 1;
            t[i][j] = v;
            rec(k + 1, cells, mu, t, nu, acc)?;
            nu[v] -= 1;
        }
        t[i][j] = usize::MAX;
        Ok(())
    }
    rec(0, &cells, mu, &mut t, &mut nu, &mut acc)?;
    Ok(acc.into_poly())
}

/// Littlewood–Richardson product of virtual characters given by
/// partitions (LiE's `LR_tensor(p,q)`).
pub fn lr_tensor_poly(p: &Poly, q: &Poly) -> Result<Poly> {
    let n = p.nvars();
    if n != q.nvars() {
        return invalid("exponents for LR_tensor should have same number of parts.");
    }
    for (e, _) in p.terms().chain(q.terms()) {
        check_part(e)?;
    }
    let mut acc = PolyAccumulator::new(n);
    for (a, ca) in p.terms() {
        for (b, cb) in q.terms() {
            acc.add_poly(&lr_tensor(a, b)?, &(ca * cb));
        }
    }
    Ok(acc.into_poly())
}

/// Partition (length `n`) to `A_{n-1}` weight: successive differences
/// (LiE's `from_part`).
pub fn from_part(lambda: &[Entry]) -> Result<Vec<Entry>> {
    if lambda.is_empty() {
        return invalid("Partition should not be empty.");
    }
    lambda.windows(2).map(|w| entry::sub(w[0], w[1])).collect()
}

/// `A_{n-1}` weight to partition of length `n` with last part 0
/// (LiE's `to_part`).
pub fn to_part(wt: &[Entry]) -> Result<Vec<Entry>> {
    let n = wt.len();
    let mut lambda = vec![0; n + 1];
    let mut sum: Entry = 0;
    for i in (0..n).rev() {
        sum = entry::add(sum, wt[i])?;
        lambda[i] = sum;
    }
    Ok(lambda)
}

/// [`from_part`] applied to each row.
pub fn from_part_matrix(m: &Matrix) -> Result<Matrix> {
    if m.cols() == 0 {
        return invalid("Partitions should not be empty.");
    }
    let rows: Vec<Vec<Entry>> = m.iter_rows().map(from_part).collect::<Result<_>>()?;
    Matrix::from_rows_with_cols(m.cols() - 1, &rows)
}

/// [`to_part`] applied to each row.
pub fn to_part_matrix(m: &Matrix) -> Result<Matrix> {
    let rows: Vec<Vec<Entry>> = m.iter_rows().map(to_part).collect::<Result<_>>()?;
    Matrix::from_rows_with_cols(m.cols() + 1, &rows)
}

/// [`from_part`] applied to each exponent.
pub fn from_part_poly(p: &Poly) -> Result<Poly> {
    if p.nvars() == 0 {
        return invalid("Partitions should not be empty.");
    }
    p.map_terms(p.nvars() - 1, from_part)
}

/// [`to_part`] applied to each exponent.
pub fn to_part_poly(p: &Poly) -> Result<Poly> {
    p.map_terms(p.nvars() + 1, to_part)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts() {
        assert_eq!(n_tableaux(&[3, 2, 1]).unwrap(), 16);
        assert_eq!(partitions(5).unwrap().rows(), 7);
        assert_eq!(tableaux(&[3, 2]).unwrap().rows(), 5);
        assert_eq!(class_order(&[2, 2, 1]).unwrap(), 15);
        assert_eq!(transpose_partition(&[3, 1, 1]), vec![3, 1, 1]);
        assert_eq!(transpose_partition(&[4, 2]), vec![2, 2, 1, 1]);
    }

    #[test]
    fn characters() {
        // Column orthogonality: Σ_λ χ^λ(μ)^2 = |centraliser of μ| = n!/|class|.
        let n = 6;
        let parts = partitions(n).unwrap();
        for mu in parts.iter_rows() {
            let s: Integer = parts.iter_rows().map(|l| {
                let v = mn_char_value(l, mu).unwrap();
                &v * &v
            }).sum();
            assert_eq!(s, Integer::factorial(n as u64).div_trunc(&class_order(mu).unwrap()).unwrap());
        }
        let chi = mn_char(&[3, 2, 1]).unwrap();
        for mu in parts.iter_rows() {
            assert_eq!(chi.coef_of(mu).unwrap(), mn_char_value(&[3, 2, 1], mu).unwrap(), "{mu:?}");
        }
    }

    #[test]
    fn printing() {
        let t = print_tableau(&[1, 1, 2, 1, 3, 2, 1, 1, 1, 1, 4]).unwrap();
        assert_eq!(t, "  1  2  4  7  8  9 10\n  3  6\n  5\n 11\n\n");
    }

    #[test]
    fn robinson_schensted_roundtrip() {
        let w = vec![3, 1, 4, 5, 2];
        let pq = rs_tableaux(&w).unwrap();
        assert_eq!(rs_permutation(pq.row(0), pq.row(1)).unwrap(), w);
    }

    #[test]
    fn littlewood_richardson() {
        // s_{21} s_{21} in 3 variables.
        let p = lr_tensor(&[2, 1, 0], &[2, 1, 0]).unwrap();
        let expect = [([4, 2, 0], 1), ([4, 1, 1], 1), ([3, 3, 0], 1), ([3, 2, 1], 2), ([2, 2, 2], 1)];
        for (nu, c) in expect {
            assert_eq!(p.coef_of(&nu).unwrap(), c, "{nu:?}");
        }
        assert_eq!(p.len(), 5);
    }
}
