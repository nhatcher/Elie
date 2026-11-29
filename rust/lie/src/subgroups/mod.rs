//! Root subsystems, centralisers, restriction matrices and maximal
//! subgroups (port of `box/closure.c`, `box/centr.c` and the `max_sub` /
//! `res_mat` built-ins of `static/static2.c`).
//!
//! Roots are in root coordinates (length = semisimple rank). The C code's
//! row orders are reproduced exactly, since the results are matrices whose
//! row order is visible to users (e.g. `fundam`, `closure`).

mod maxsub_data;

use crate::entry;
use crate::error::{invalid, LieError, Result};
use crate::group::{Group, LieType, SimpleGroup};
use crate::matrix::Matrix;
use crate::Entry;

type Rows = Vec<Vec<Entry>>;

/// LiE's `Unique` with its default ordering (`lex_incr`): sort rows
/// lexicographically increasing and remove duplicates.
fn unique(rows: &mut Rows) {
    rows.sort();
    rows.dedup();
}

fn cart_inprod(g: &Group, x: &[Entry], a: &[Entry]) -> Result<Entry> {
    Ok(g.inner_product(x, a)? / g.root_norm(a)?)
}

/// Collect the connected component (non-orthogonality) of row `i` into
/// rows `i..next`; returns `next` (LiE's `isolcomp`).
fn isolcomp(g: &Group, a: &mut Rows, mut i: usize) -> Result<usize> {
    let n = a.len();
    let mut next = i + 1;
    loop {
        // `j` scans from the current `next`, which grows as roots are found.
        let mut j = next;
        while j < n {
            if g.inner_product(&a[i], &a[j])? != 0 {
                a.swap(j, next);
                next += 1;
            }
            j += 1;
        }
        i += 1;
        if i >= next {
            return Ok(next);
        }
    }
}

/// `a - c*b`.
fn sub_scaled(a: &[Entry], c: Entry, b: &[Entry]) -> Result<Vec<Entry>> {
    let mut t = a.to_vec();
    entry::add_scaled_to(&mut t, -c, b)?;
    Ok(t)
}

/// Reduce the roots in `m` (one component) to a fundamental system of the
/// root system they generate (LiE's `fundam`).
fn fundam(g: &Group, m: &mut Rows) -> Result<()> {
    if m.len() < 2 {
        return Ok(());
    }
    let mut i = m.len() - 1;
    while i > 0 {
        let mut changed = false;
        let mut j = i as isize - 1;
        while j >= 0 {
            let ju = j as usize;
            let c = cart_inprod(g, &m[ju], &m[i])?;
            if c == 2 && m[ju] == m[i] {
                m.remove(ju);
                i -= 1;
            } else if c > 0 {
                changed = true;
                let t = sub_scaled(&m[ju], c, &m[i])?;
                if g.is_positive_root(&t) {
                    m[ju] = t;
                } else {
                    let c2 = cart_inprod(g, &m[i], &m[ju])?;
                    let t = sub_scaled(&m[i], c2, &m[ju])?;
                    if g.is_positive_root(&t) {
                        m[i] = t;
                    } else {
                        let (ln, sh) = if g.root_norm(&m[i])? > g.root_norm(&m[ju])? { (i, ju) } else { (ju, i) };
                        match g.root_norm(&m[ln])? {
                            2 => {
                                m[sh] = entry::sub_vec(&m[ln], &m[sh])?;
                                m[ln] = sub_scaled(&m[ln], 2, &m[sh])?;
                            }
                            3 => {
                                let k = m[sh].iter().position(|&x| x != 0).unwrap();
                                m[sh][k] = 1;
                                m[sh][k + 1] = 0;
                                m[ln][k] = 0;
                                m[ln][k + 1] = 1;
                            }
                            _ => return invalid("problem with norm 1 roots"),
                        }
                    }
                    j = i as isize; // root i changed: restart below i
                }
            }
            j -= 1;
        }
        if changed {
            unique(m);
            i = m.len() - 1;
        } else {
            i -= 1;
        }
    }
    Ok(())
}

/// Replace pairs of short roots whose difference is a root, so that the
/// generated system becomes closed (LiE's `long_close`).
fn long_close(g: &Group, m: &mut Rows) -> Result<()> {
    for i in 0..m.len() {
        if g.root_norm(&m[i])? > 1 {
            continue;
        }
        for j in i + 1..m.len() {
            if g.root_norm(&m[j])? > 1 {
                continue;
            }
            let t = entry::sub_vec(&m[i], &m[j])?;
            if g.is_root(&t) {
                if g.is_positive_root(&t) {
                    m[i] = t;
                    break;
                }
                m[j] = entry::sub_vec(&m[j], &m[i])?;
            }
        }
    }
    Ok(())
}

/// Identify the type of a fundamental system of one component and permute
/// it into standard order (LiE's `simp_type`).
fn simp_type(g: &Group, m: &mut Rows) -> Result<SimpleGroup> {
    let n = m.len();
    if n == 0 {
        return invalid("empty input in simp_type");
    }
    let mut adj = vec![[0usize; 3]; n];
    let mut valency = vec![0usize; n];
    let mut norm = vec![0 as Entry; n];
    let mut a_val: [Option<usize>; 4] = [None; 4];
    for i in (0..n).rev() {
        norm[i] = g.root_norm(&m[i])?;
        for j in (0..i).rev() {
            if g.inner_product(&m[i], &m[j])? != 0 {
                if valency[i] >= 3 || valency[j] >= 3 {
                    return invalid("valency >3 found");
                }
                adj[i][valency[i]] = j;
                valency[i] += 1;
                adj[j][valency[j]] = i;
                valency[j] += 1;
            }
        }
        a_val[valency[i]] = Some(i);
    }
    let opposite = |a: usize, b: usize| adj[b][(adj[b][0] == a) as usize];
    let mut p = vec![0usize; n];
    let result = match a_val[3] {
        None => {
            if let Some(e) = a_val[0] {
                p[0] = e;
            } else {
                let Some(e) = a_val[1] else { return invalid("no end node found") };
                p[0] = e;
                if n > 1 {
                    let mut k = adj[e][0];
                    p[1] = k;
                    for i in 2..n {
                        k = opposite(p[i - 2], k);
                        p[i] = k;
                    }
                }
                if (n == 2 && norm[p[0]] + 2 * norm[p[1]] == 5)
                    || (n >= 3 && norm[p[0]] != norm[p[1]])
                    || (n == 4 && norm[p[1]] < norm[p[2]])
                {
                    p.reverse();
                }
            }
            let (norm0, norm1) = (norm[p[0]], norm[p[n - 1]]);
            if norm0 == norm1 {
                SimpleGroup::new(LieType::A, n)?
            } else if norm1 == 3 {
                SimpleGroup::new(LieType::G, 2)?
            } else if norm1 == 2 {
                SimpleGroup::new(LieType::C, n)?
            } else if norm0 != 2 {
                return invalid("I don't recognize this Cartan Type");
            } else if n == 4 && norm[p[2]] == 1 {
                SimpleGroup::new(LieType::F, 4)?
            } else {
                SimpleGroup::new(LieType::B, n)?
            }
        }
        Some(b) => {
            let branch = adj[b];
            let ends: Vec<usize> = (0..3).rev().map(|j| branch[j]).filter(|&x| valency[x] == 1).collect();
            let sum: usize = branch.iter().sum();
            if ends.len() > 1 {
                p[n - 1] = ends[1];
                p[n - 2] = ends[0];
                p[n - 3] = b;
                let mut k = sum - ends[0] - ends[1];
                p[n - 4] = k;
                for i in (0..n.saturating_sub(4)).rev() {
                    if valency[k] != 2 {
                        return invalid("unlinear Dn tail.");
                    }
                    k = opposite(p[i + 2], k);
                    p[i] = k;
                }
                SimpleGroup::new(LieType::D, n)?
            } else if ends.len() == 1 {
                p[3] = b;
                p[1] = ends[0];
                let Some(j) = (0..3).rev().find(|&j| valency[branch[j]] == 2 && valency[opposite(b, branch[j])] == 1) else {
                    return invalid("type E not recognised");
                };
                p[2] = branch[j];
                p[0] = opposite(p[3], p[2]);
                let mut k = sum - p[1] - p[2];
                p[4] = k;
                for i in 5..n {
                    if valency[k] != 2 {
                        return invalid("wrong type E system.");
                    }
                    k = opposite(p[i - 2], k);
                    p[i] = k;
                }
                SimpleGroup::new(LieType::E, n)?
            } else {
                return invalid("no end node adjacent to valency 3 node");
            }
        }
    };
    let permuted: Rows = p.iter().map(|&k| m[k].clone()).collect();
    *m = permuted;
    Ok(result)
}

/// The fundamental system of the root subsystem generated by `roots`
/// (closed under addition if `close`), in standard order per component,
/// components sorted decreasingly by (type, rank); and its type
/// (LiE's `Closure`).
fn closure_impl(g: &Group, roots: &Matrix, close: bool) -> Result<(Matrix, Group)> {
    let s = g.ss_rank();
    if roots.cols() != s {
        return invalid("Size of roots should equal semisimple rank.");
    }
    let close = close && g.components().iter().any(|c| c.lie_type().two_lengths());
    let mut m: Rows = Vec::new();
    for row in roots.iter_rows() {
        if !g.is_root(row) {
            return invalid("Set of root vectors contains a non-root");
        }
        m.push(if g.is_positive_root(row) { row.to_vec() } else { entry::neg_vec(row)? });
    }
    unique(&mut m);
    let mut comps: Vec<SimpleGroup> = Vec::new();
    let mut i = 0;
    while i < m.len() {
        let next = isolcomp(g, &mut m, i)?;
        let mut sub: Rows = m[i..next].to_vec();
        fundam(g, &mut sub)?;
        if close {
            long_close(g, &mut sub)?;
            fundam(g, &mut sub)?;
        }
        let c = simp_type(g, &mut sub)?;
        let d = sub.len();
        m.splice(i..next, sub);
        let next = i + d;
        let mut j = comps.len();
        let mut n = 0;
        while j > 0 && comps[j - 1] < c {
            n += comps[j - 1].rank();
            j -= 1;
        }
        comps.insert(j, c);
        m[i - n..next].rotate_right(d);
        i = next;
    }
    let ranks: usize = comps.iter().map(|c| c.rank()).sum();
    let ty = Group::new(comps, g.rank() - ranks);
    Ok((Matrix::from_rows_with_cols(s, &m)?, ty))
}

/// Fundamental roots of the root subsystem generated by the given roots
/// (LiE's `fundam`).
pub fn fundamental_roots(g: &Group, roots: &Matrix) -> Result<Matrix> {
    Ok(closure_impl(g, roots, false)?.0)
}

/// Fundamental roots of the smallest closed root subsystem containing the
/// given roots (LiE's `closure`).
pub fn closure(g: &Group, roots: &Matrix) -> Result<Matrix> {
    Ok(closure_impl(g, roots, true)?.0)
}

/// The type of the subgroup generated by the given roots and the maximal
/// torus (LiE's `Cartan_type`).
pub fn cartan_type(g: &Group, roots: &Matrix) -> Result<Group> {
    Ok(closure_impl(g, roots, false)?.1)
}

/// A restriction matrix (rank × rank) from `g` to the subgroup generated
/// by an independent set of roots and the maximal torus (LiE's `res_mat`).
pub fn res_mat(g: &Group, roots: &Matrix) -> Result<Matrix> {
    let (r, s) = (g.rank(), g.ss_rank());
    if roots.cols() != s {
        return invalid("Size of roots should equal semisimple rank.");
    }
    let n = roots.rows();
    let norms = g.simple_root_norms();
    let alpha = roots;
    let mut img = roots.mul(&g.cartan())?; // n x r
    let mut res = Matrix::identity(r);
    for j in 0..n {
        g.check_root(alpha.row(j))?;
        let norm = g.root_norm(alpha.row(j))?;
        let Some(mut k) = (0..s).rev().find(|&k| img.get(j, k) != 0) else {
            return invalid("Given set of roots is not independent; apply closure first.");
        };
        if k < j {
            return invalid("Given set of roots is not independent; apply closure first.");
        }
        if img.get(j, k) < 0 {
            for i in j..n {
                img.set(i, k, -img.get(i, k));
            }
            for i in k - j..s {
                res.set(i, k, -res.get(i, k));
            }
        }
        while k > j {
            k -= 1;
            // Clear v[k+1] by unimodular column operations on columns k, k+1.
            let (vk, vk1) = (img.get(j, k), img.get(j, k + 1));
            let mut u = [[0 as Entry, 1], [1, 0], [vk1, vk]];
            if vk < 0 {
                u[2][1] = -vk;
                u[0][1] = -1;
            }
            let mut l = 0usize;
            loop {
                let q = u[2][1 - l] / u[2][l];
                for row in u.iter_mut() {
                    row[1 - l] = entry::sub(row[1 - l], entry::mul(q, row[l])?)?;
                }
                l = 1 - l;
                if u[2][l] == 0 {
                    break;
                }
            }
            if l == 0 {
                for row in u.iter_mut().take(2) {
                    row.swap(0, 1);
                }
            }
            let combine = |m: &mut Matrix, rows: std::ops::Range<usize>| -> Result<()> {
                for i in rows {
                    let (a, b) = (m.get(i, k), m.get(i, k + 1));
                    m.set(i, k, entry::add(entry::mul(a, u[0][0])?, entry::mul(b, u[1][0])?)?);
                    m.set(i, k + 1, entry::add(entry::mul(a, u[0][1])?, entry::mul(b, u[1][1])?)?);
                }
                Ok(())
            };
            combine(&mut img, j..n)?;
            combine(&mut res, k - j..s)?;
        }
        for i in 0..s {
            let inpr = entry::mul(norms[i], alpha.get(j, i))?;
            if inpr % norm != 0 {
                return invalid("Supposed root has non-integer Cartan product.");
            }
            res.set(i, j, inpr / norm);
        }
    }
    Ok(res)
}

/// The positive roots centralising all toral elements given as rows
/// `[x_1..x_r, d]` (LiE's `cent_roots`).
pub fn cent_roots(g: &Group, torals: &Matrix) -> Result<Matrix> {
    let r = g.rank();
    if torals.cols() != r + 1 {
        return invalid("Size of toral elements should equal Lie rank + 1.");
    }
    if torals.iter_rows().any(|t| t[r] < 0) {
        return invalid("Final entry of toral elements should not be negative.");
    }
    let cartan = g.cartan();
    let mut roots: Rows = g.positive_roots().to_rows();
    for h in torals.iter_rows() {
        let hh = cartan.mul_vec(&h[..r])?;
        let mut kept = Vec::new();
        for root in roots {
            let mut value = entry::inner(&hh, &root)?;
            if h[r] != 0 {
                value %= h[r];
            }
            if value == 0 {
                kept.push(root);
            }
        }
        roots = kept;
        if roots.is_empty() {
            break;
        }
    }
    Matrix::from_rows_with_cols(g.ss_rank(), &roots)
}

/// Type of a connected component of a centraliser root system, from the
/// number of its positive roots (LiE's `Compontype`).
fn compontype(g: &Group, a: &[Vec<Entry>]) -> Result<SimpleGroup> {
    let n = a.len();
    let l = a[0].iter().position(|&x| x != 0).unwrap();
    let data = g.data();
    let k = data.offsets.iter().rposition(|&off| off <= l).unwrap();
    let comp = g.components()[k];
    let offset = data.offsets[k];
    if n == comp.num_positive_roots() {
        return Ok(comp);
    }
    if n == 4 {
        return SimpleGroup::new(LieType::B, 2);
    }
    if n == 63 {
        return SimpleGroup::new(LieType::E, 7);
    }
    let g_type = comp.lie_type();
    let r = comp.rank();
    let mut arank = 1usize;
    let mut n_roots = 1usize;
    while n != n_roots {
        arank += 1;
        n_roots += arank;
        if n_roots > n {
            arank = 0;
            break;
        }
    }
    if arank > 0 && matches!(g_type, LieType::A | LieType::F | LieType::G) {
        return SimpleGroup::new(LieType::A, arank);
    }
    let mut btype = LieType::B;
    let mut brank = 3usize;
    let mut n_roots = 9usize;
    while n != n_roots {
        n_roots += brank;
        if n_roots > n || {
            brank += 1;
            brank > r
        } {
            brank = 0;
            break;
        }
        if n == n_roots {
            btype = LieType::D;
            break;
        }
        n_roots += brank;
    }
    if arank > 0 && brank == 0 {
        return SimpleGroup::new(LieType::A, arank);
    }
    if btype == LieType::B && g_type == LieType::C {
        btype = LieType::C;
    }
    if g_type == LieType::F && n == 9 {
        let n_short = a.iter().filter(|v| v[offset + 3] == 1 || v[offset + 2] - v[offset + 3] == 1).count();
        return SimpleGroup::new(if n_short == 3 { LieType::B } else { LieType::C }, 3);
    }
    if brank > 0 && arank == 0 {
        return SimpleGroup::new(btype, brank);
    }
    let mut not_perp = 1;
    for v in &a[1..] {
        if g.inner_product(&a[0], v)? != 0 {
            not_perp += 1;
        }
    }
    if not_perp == 2 * arank - 1 {
        return SimpleGroup::new(LieType::A, arank);
    }
    if n == 36 && not_perp == 21 {
        return SimpleGroup::new(LieType::E, 6);
    }
    SimpleGroup::new(btype, brank)
}

/// The type of the centraliser of the given toral elements (LiE's
/// `centr_type`).
pub fn centr_type(g: &Group, torals: &Matrix) -> Result<Group> {
    let mut c = cent_roots(g, torals)?.to_rows();
    let mut comps = Vec::new();
    let mut i = 0;
    while i < c.len() {
        let next = isolcomp(g, &mut c, i)?;
        comps.push(compontype(g, &c[i..next])?);
        i = next;
    }
    let ranks: usize = comps.iter().map(|c| c.rank()).sum();
    Ok(Group::new(comps, g.rank() - ranks))
}

fn maxsub_entry(g: &Group) -> Result<&'static [maxsub_data::SubEntry]> {
    if !g.is_simple() {
        return invalid("No subgroup data available for composite groups.");
    }
    if g.rank() > 8 {
        return invalid("No subgroup data available for groups of rank>8.");
    }
    if g.rank() < 2 {
        return invalid("Type A1 groups have no maximal subgroups.");
    }
    let name = g.to_string();
    maxsub_data::MAXSUB
        .iter()
        .find(|(n, _)| *n == name)
        .map(|(_, subs)| *subs)
        .ok_or_else(|| LieError::InvalidArgument(format!("No subgroup data available for {name}.")))
}

/// The maximal subgroups of a simple group of rank 2..=8, as listed in
/// LiE's database (LiE's `max_sub(g)`); a type may occur several times.
pub fn max_subgroups(g: &Group) -> Result<Vec<Group>> {
    maxsub_entry(g)?.iter().map(|(h, _)| h.parse()).collect()
}

/// The restriction matrix (rank g × rank h) to the `k`-th (1-based)
/// maximal subgroup of type `h` of `g` (LiE's `res_mat(h,k,g)`).
pub fn max_sub_res_mat(g: &Group, h: &Group, k: usize) -> Result<Matrix> {
    let subs = maxsub_entry(g)?;
    let name = h.to_string();
    let found = subs.iter().filter(|(n, _)| *n == name).nth(k.saturating_sub(1)).filter(|_| k >= 1);
    match found {
        Some((_, Some(rows))) => Matrix::from_rows_with_cols(h.rank(), rows),
        Some((_, None)) => invalid(format!("LiE's database has no restriction matrix for {name} in {g}.")),
        None if k <= 1 => invalid(format!("Group {g} has no maximal subgroup of type {name}.")),
        None => invalid(format!("Group {g} has less than {k} maximal subgroups of type {name}.")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(s: &str) -> Group {
        s.parse().unwrap()
    }

    #[test]
    fn closure_of_all_roots_is_simple_roots() {
        for name in ["A3", "B3", "C3", "D4", "G2", "F4", "E6"] {
            let gr = g(name);
            // A permutation of the simple roots (LiE gives e.g. A3 in reverse).
            let f = fundamental_roots(&gr, &gr.positive_roots()).unwrap();
            let mut rows = f.to_rows();
            rows.sort();
            rows.reverse();
            assert_eq!(rows, Matrix::identity(gr.ss_rank()).to_rows(), "{name}");
            assert_eq!(cartan_type(&gr, &gr.positive_roots()).unwrap(), gr, "{name}");
        }
    }

    #[test]
    fn maxsub_table() {
        let e8 = g("E8");
        let subs = max_subgroups(&e8).unwrap();
        assert_eq!(subs.len(), 11);
        let m = max_sub_res_mat(&e8, &g("A1"), 3).unwrap();
        assert_eq!((m.rows(), m.cols()), (8, 1));
        assert!(max_sub_res_mat(&e8, &g("A1"), 4).is_err());
        // The B3 entry of A6 is stored under a mistyped key in LiE's file.
        assert!(max_sub_res_mat(&g("A6"), &g("B3"), 1).is_ok());
    }
}
