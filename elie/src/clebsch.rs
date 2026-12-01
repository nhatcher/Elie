//! Clebsch–Gordan coefficients: explicit embeddings of the irreducible
//! summands `V(ν) ⊂ V ⊗ W`.
//!
//! Bases are those of [`Representation`]: the tensor product has the basis
//! `v_a ⊗ w_b` with index `a·dim(W) + b`, and generators act by
//! `x ⊗ 1 + 1 ⊗ x`. Since divided powers act on a tensor product through
//! `Δ(f^(k)) = Σ f^(a) ⊗ f^(k-a)`, the tensor product of the integral lattices
//! is preserved, and all embeddings below are integer matrices.
//!
//! * [`highest_weight_vectors`]: a basis of the vectors of weight `ν` killed
//!   by every `e_i` (one per copy of `V(ν)`), found as a null space.
//! * [`clebsch_gordan`]: for each of them, the embedding `Φ: V(ν) → V ⊗ W`
//!   (a `dim V·dim W × dim V(ν)` matrix whose column `k` is the image of the
//!   `k`-th basis vector of `V(ν)`), checked to commute with all generators.
//! * [`su2`]: the coefficients `⟨j₁m₁ j₂m₂|JM⟩` of physics, with the
//!   Condon–Shortley conventions, as `±√(p/q)`.
//!
//! When `V(ν)` occurs several times the copies are not canonical: they
//! correspond to the null-space basis in echelon form, in the order of the
//! weight-`ν` basis vectors `v_a ⊗ w_b` of the tensor product.

use crate::entry;
use crate::error::{invalid, Result};
use crate::integer::Integer;
use crate::linalg::{kernel, RowSpace};
use crate::rational::Rational;
use crate::representation::Representation;
use crate::sparse::SparseMatrix;
use crate::Entry;
use std::collections::{BTreeMap, HashMap};

/// A vector of the tensor product, sparse: index ↦ non-zero coefficient.
type Vector = BTreeMap<usize, Entry>;

/// The columns of a matrix (column j: the non-zero entries of the image of
/// basis vector j).
type Columns = Vec<Vec<(usize, Entry)>>;

/// The generators of `V ⊗ W` acting on sparse vectors, without building the
/// (possibly huge) matrices of the tensor product.
struct Product<'a> {
    v: &'a Representation,
    w: &'a Representation,
    /// Columns of the generators of V and W (column j: the image of basis
    /// vector j), for e and f.
    ve: Vec<Columns>,
    vf: Vec<Columns>,
    we: Vec<Columns>,
    wf: Vec<Columns>,
}

fn columns(m: &SparseMatrix) -> Columns {
    let t = m.transpose();
    (0..t.rows()).map(|j| t.row(j).to_vec()).collect()
}

impl<'a> Product<'a> {
    fn new(v: &'a Representation, w: &'a Representation) -> Result<Product<'a>> {
        if v.group() != w.group() {
            return invalid("The two representations belong to different groups.");
        }
        let s = v.group().ss_rank();
        let cols = |r: &Representation, e: bool| -> Result<Vec<Columns>> {
            (0..s).map(|i| Ok(columns(if e { r.e(i)? } else { r.f(i)? }))).collect()
        };
        Ok(Product { v, w, ve: cols(v, true)?, vf: cols(v, false)?, we: cols(w, true)?, wf: cols(w, false)? })
    }

    fn dim(&self) -> usize {
        self.v.dim() * self.w.dim()
    }

    /// `(x ⊗ 1 + 1 ⊗ x) u` for the generator e_i (`raise`) or f_i.
    fn apply(&self, raise: bool, i: usize, u: &Vector) -> Result<Vector> {
        let dw = self.w.dim();
        let (cv, cw) = if raise { (&self.ve[i], &self.we[i]) } else { (&self.vf[i], &self.wf[i]) };
        let mut out = Vector::new();
        let mut add = |k: usize, x: Entry| -> Result<()> {
            let e = out.entry(k).or_insert(0);
            *e = entry::add(*e, x)?;
            Ok(())
        };
        for (&k, &x) in u {
            let (a, b) = (k / dw, k % dw);
            for &(r, c) in &cv[a] {
                add(r * dw + b, entry::mul(x, c)?)?;
            }
            for &(r, c) in &cw[b] {
                add(a * dw + r, entry::mul(x, c)?)?;
            }
        }
        out.retain(|_, x| *x != 0);
        Ok(out)
    }

    /// `f_i^(k) u = f_i^k u / k!` (exact).
    fn f_divided(&self, i: usize, k: u32, u: &Vector) -> Result<Vector> {
        let mut x = u.clone();
        for _ in 0..k {
            x = self.apply(false, i, &x)?;
        }
        let fact = (1..=k as Entry).product::<Entry>();
        for v in x.values_mut() {
            if *v % fact != 0 {
                return invalid("Internal error: a divided power left the integral lattice.");
            }
            *v /= fact;
        }
        Ok(x)
    }
}

fn check_target(v: &Representation, target: &Representation) -> Result<()> {
    if v.group() != target.group() {
        return invalid("The representations belong to different groups.");
    }
    Ok(())
}

/// The highest weight vectors of weight `nu` in `V ⊗ W`, one per copy of
/// `V(nu)`: a basis of the null space of all `e_i` on the weight space of
/// `nu`, as primitive integer vectors.
pub fn highest_weight_vectors(v: &Representation, w: &Representation, nu: &[Entry]) -> Result<Vec<SparseVector>> {
    let p = Product::new(v, w)?;
    v.group().check_weight(nu)?;
    Ok(hw_vectors(&p, nu)?.into_iter().map(|u| u.into_iter().collect()).collect())
}

/// A sparse vector as `(index, value)` pairs by increasing index.
pub type SparseVector = Vec<(usize, Entry)>;

fn hw_vectors(p: &Product, nu: &[Entry]) -> Result<Vec<Vector>> {
    // Basis vectors v_a ⊗ w_b of weight ν.
    let (v, w) = (p.v, p.w);
    let mut by_weight: HashMap<&[Entry], Vec<usize>> = HashMap::new();
    for (b, wb) in w.weights().iter().enumerate() {
        by_weight.entry(wb.as_slice()).or_default().push(b);
    }
    let mut basis = Vec::new();
    for (a, wa) in v.weights().iter().enumerate() {
        let need = entry::sub_vec(nu, wa)?;
        if let Some(bs) = by_weight.get(need.as_slice()) {
            basis.extend(bs.iter().map(|&b| a * w.dim() + b));
        }
    }
    if basis.is_empty() {
        return Ok(Vec::new());
    }
    // The equations: every coordinate of every e_i (basis vector).
    let s = v.group().ss_rank();
    let mut rows: BTreeMap<(usize, usize), Vec<Integer>> = BTreeMap::new();
    for (t, &k) in basis.iter().enumerate() {
        let unit: Vector = [(k, 1)].into_iter().collect();
        for i in 0..s {
            for (idx, x) in p.apply(true, i, &unit)? {
                rows.entry((i, idx)).or_insert_with(|| vec![Integer::ZERO; basis.len()])[t] = Integer::from(x);
            }
        }
    }
    let rows: Vec<Vec<Integer>> = rows.into_values().collect();
    kernel(&rows, basis.len())
        .into_iter()
        .map(|x| x.iter().zip(&basis).filter(|(c, _)| !c.is_zero()).map(|(c, &k)| Ok((k, c.to_entry()?))).collect())
        .collect()
}

/// The embeddings `Φ: V(ν) → V ⊗ W` of the copies of `target = V(ν)`, one
/// per highest weight vector (see [`highest_weight_vectors`]). Each is a
/// `dim V·dim W × dim V(ν)` integer matrix; it is checked to commute with all
/// `e_i` and `f_i`.
pub fn clebsch_gordan(v: &Representation, w: &Representation, target: &Representation) -> Result<Vec<SparseMatrix>> {
    embeddings(v, w, target, true)
}

fn embeddings(v: &Representation, w: &Representation, target: &Representation, use_provenance: bool) -> Result<Vec<SparseMatrix>> {
    check_target(v, target)?;
    let p = Product::new(v, w)?;
    let hws = hw_vectors(&p, target.highest_weight())?;
    hws.iter().map(|u| embed(&p, target, u, use_provenance)).collect()
}

fn embed(p: &Product, target: &Representation, u: &Vector, use_provenance: bool) -> Result<SparseMatrix> {
    let n = target.dim();
    let s = target.group().ss_rank();
    let mut phi: Vec<Vector> = Vec::with_capacity(n);
    phi.push(u.clone());
    let te: Vec<Columns> = (0..s).map(|i| Ok(columns(target.e(i)?))).collect::<Result<_>>()?;
    for k in 1..n {
        let img = match target.provenance(k) {
            Some(pr) if use_provenance => p.f_divided(pr.generator, pr.power, &phi[pr.from])?,
            _ => solve_image(p, target, &te, &phi, k)?,
        };
        phi.push(img);
    }
    // Φ commutes with every generator.
    for i in 0..s {
        let tf = columns(target.f(i)?);
        for k in 0..n {
            for (raise, cols) in [(true, &te[i]), (false, &tf)] {
                let lhs = p.apply(raise, i, &phi[k])?;
                let mut rhs = Vector::new();
                for &(r, c) in &cols[k] {
                    for (&idx, &x) in &phi[r] {
                        let e = rhs.entry(idx).or_insert(0);
                        *e = entry::add(*e, entry::mul(c, x)?)?;
                    }
                }
                rhs.retain(|_, x| *x != 0);
                if lhs != rhs {
                    return invalid("Internal error: the embedding does not commute with the generators.");
                }
            }
        }
    }
    let triples = phi.iter().enumerate().flat_map(|(k, col)| col.iter().map(move |(&idx, &x)| (idx, k, x)));
    SparseMatrix::from_triples(p.dim(), n, triples)
}

/// `Φ(v_k)` for a basis vector without provenance: the vector in the span of
/// the `f_i^(j) Φ(b)` (b above v_k) whose images under the `e_i` are the
/// `Φ(e_i v_k)`.
fn solve_image(p: &Product, target: &Representation, te: &[Columns], phi: &[Vector], k: usize) -> Result<Vector> {
    let s = target.group().ss_rank();
    let wk = &target.weights()[k];
    let cartan = target.group().cartan();
    // Spanning vectors f_i^(j) Φ(b) for b of weight wk + j·α_i (the
    // α_i-string through wk is unbroken, so stop at the first gap).
    let mut cands: Vec<Vector> = Vec::new();
    for i in 0..s {
        for j in 1.. {
            let above: Vec<Entry> = wk.iter().zip(cartan.row(i)).map(|(&x, &a)| x + j * a).collect();
            let bs: Vec<usize> = (0..k).filter(|&b| target.weights()[b] == above).collect();
            if bs.is_empty() {
                break;
            }
            for b in bs {
                cands.push(p.f_divided(i, j as u32, &phi[b])?);
            }
        }
    }
    // The wanted images Φ(e_i v_k), and those of the candidates.
    let image = |x: &Vector| -> Result<Vec<Vector>> { (0..s).map(|i| p.apply(true, i, x)).collect() };
    let mut want: Vec<Vector> = Vec::new();
    for col in te.iter().take(s) {
        let mut y = Vector::new();
        for &(r, c) in &col[k] {
            for (&idx, &x) in &phi[r] {
                let e = y.entry(idx).or_insert(0);
                *e = entry::add(*e, entry::mul(c, x)?)?;
            }
        }
        y.retain(|_, x| *x != 0);
        want.push(y);
    }
    let cand_images: Vec<Vec<Vector>> = cands.iter().map(image).collect::<Result<_>>()?;
    // Dense coordinates over the union of supports.
    let mut index: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for imgs in cand_images.iter().chain(std::iter::once(&want)) {
        for (i, y) in imgs.iter().enumerate() {
            for &idx in y.keys() {
                let n = index.len();
                index.entry((i, idx)).or_insert(n);
            }
        }
    }
    let dense = |imgs: &[Vector]| -> Vec<Integer> {
        let mut d = vec![Integer::ZERO; index.len()];
        for (i, y) in imgs.iter().enumerate() {
            for (&idx, &x) in y {
                d[index[&(i, idx)]] = Integer::from(x);
            }
        }
        d
    };
    let mut space = RowSpace::new(index.len());
    let mut kept = Vec::new();
    for (t, imgs) in cand_images.iter().enumerate() {
        if space.try_add(&dense(imgs)) {
            kept.push(t);
        }
    }
    let c = space.coords(&dense(&want)).ok_or_else(|| crate::LieError::InvalidArgument("Internal error: no preimage found.".into()))?;
    let mut x: BTreeMap<usize, Rational> = BTreeMap::new();
    for (coef, &t) in c.iter().zip(&kept) {
        for (&idx, &v) in &cands[t] {
            let e = x.entry(idx).or_insert(Rational::ZERO);
            *e = e.add(&coef.mul(&Rational::from(v)));
        }
    }
    x.into_iter()
        .filter(|(_, v)| !v.is_zero())
        .map(|(idx, v)| v.to_integer().ok_or_else(|| crate::LieError::InvalidArgument("Internal error: non-integral embedding.".into())).and_then(|i| Ok((idx, i.to_entry()?))))
        .collect()
}

/// Clebsch–Gordan coefficients of SU(2) in the physics normalisation.
pub mod su2 {
    use super::*;
    use crate::group::Group;

    /// The norms `⟨v_k, v_k⟩` of the basis vectors of an `A1`
    /// representation for the invariant form with `⟨v_0, v_0⟩ = 1` and
    /// `e† = f` (all weight spaces are one-dimensional).
    pub fn norms(r: &Representation) -> Result<Vec<Rational>> {
        let (e, f) = (r.e(0)?, r.f(0)?);
        let mut n = vec![Rational::ONE];
        for k in 1..r.dim() {
            // e v_k = α v_{k-1}, f v_{k-1} = β v_k  ⇒  ⟨v_k,v_k⟩ = α ⟨v_{k-1},v_{k-1}⟩ / β
            let (alpha, beta) = (e.get(k - 1, k), f.get(k, k - 1));
            n.push(n[k - 1].mul(&Rational::from(alpha)).div(&Rational::from(beta))?);
        }
        Ok(n)
    }

    /// A coefficient `±√(p/q)`: its sign (`-1`, `0` or `1`) and its square.
    #[derive(Clone, Debug, PartialEq, Eq)]
    pub struct Coefficient {
        pub sign: i32,
        pub square: Rational,
    }

    /// All coefficients `⟨j₁ m₁ j₂ m₂ | J M⟩` for given `j₁`, `j₂`, `J`
    /// (arguments are twice the spins, so that they are integers): a map
    /// `(2m₁, 2m₂, 2M) ↦` coefficient, non-zero entries only. Condon–Shortley
    /// conventions: `J₊`, `J₋` have non-negative matrix entries and
    /// `⟨j₁ j₁ j₂ (J−j₁) | J J⟩ > 0`.
    pub fn coefficients(j1x2: Entry, j2x2: Entry, jx2: Entry) -> Result<BTreeMap<(Entry, Entry, Entry), Coefficient>> {
        if j1x2 < 0 || j2x2 < 0 || jx2 < 0 {
            return invalid("Spins must be non-negative.");
        }
        let mut out = BTreeMap::new();
        if jx2 > j1x2 + j2x2 || jx2 < (j1x2 - j2x2).abs() || (j1x2 + j2x2 - jx2) % 2 != 0 {
            return Ok(out);
        }
        let g: Group = "A1".parse()?;
        let v = Representation::new(&g, &[j1x2])?;
        let w = Representation::new(&g, &[j2x2])?;
        let t = Representation::new(&g, &[jx2])?;
        let mut phi = clebsch_gordan(&v, &w, &t)?.pop().ok_or_else(|| crate::LieError::InvalidArgument("Internal error: no copy of V(J).".into()))?;
        let (nv, nw) = (norms(&v)?, norms(&w)?);
        let dw = w.dim();
        // Phase: the coefficient with m1 = j1 in |J J> must be positive.
        let first = (0..dw).map(|b| phi.get(b, 0)).find(|&x| x != 0).unwrap_or(1);
        if first < 0 {
            phi = phi.scale(-1)?;
        }
        let columns = phi.transpose();
        for k in 0..t.dim() {
            // |J M> = Φ(v_k)/‖Φ(v_k)‖ in the orthonormal basis |m1>|m2>.
            let col = columns.row(k);
            let weight = |idx: usize| nv[idx / dw].mul(&nw[idx % dw]);
            let mut norm2 = Rational::ZERO;
            for &(idx, x) in col {
                norm2 = norm2.add(&Rational::from(x * x).mul(&weight(idx)));
            }
            for &(idx, x) in col {
                let (a, b) = (idx / dw, idx % dw);
                let square = Rational::from(x * x).mul(&weight(idx)).div(&norm2)?;
                out.insert((j1x2 - 2 * a as Entry, j2x2 - 2 * b as Entry, jx2 - 2 * k as Entry), Coefficient { sign: x.signum() as i32, square });
            }
        }
        Ok(out)
    }

    /// One coefficient `⟨j₁ m₁ j₂ m₂ | J M⟩` (arguments are twice the
    /// spins and projections); zero when the selection rules forbid it.
    pub fn coefficient(j1x2: Entry, m1x2: Entry, j2x2: Entry, m2x2: Entry, jx2: Entry, mx2: Entry) -> Result<Coefficient> {
        let zero = Coefficient { sign: 0, square: Rational::ZERO };
        if m1x2.abs() > j1x2 || m2x2.abs() > j2x2 || mx2.abs() > jx2 || (j1x2 - m1x2) % 2 != 0 || (j2x2 - m2x2) % 2 != 0 || (jx2 - mx2) % 2 != 0 {
            return invalid("Each projection m must satisfy |m| <= j with j - m an integer.");
        }
        if m1x2 + m2x2 != mx2 {
            return Ok(zero);
        }
        Ok(coefficients(j1x2, j2x2, jx2)?.remove(&(m1x2, m2x2, mx2)).unwrap_or(zero))
    }

    /// A half-integer `x/2` as text.
    pub fn half(x: Entry) -> String {
        if x % 2 == 0 { (x / 2).to_string() } else { format!("{x}/2") }
    }

    /// `±√(p/q)` as text: `1`, `-1`, `√(1/3)`, `-√(2/3)`, `√2`.
    pub fn format(c: &Coefficient) -> String {
        let sign = if c.sign < 0 { "-" } else { "" };
        let (p, q) = (c.square.numer(), c.square.denom());
        if c.square.is_zero() {
            return "0".into();
        }
        if c.square == Rational::ONE {
            return format!("{sign}1");
        }
        if q.is_one() { format!("{sign}√{p}") } else { format!("{sign}√({p}/{q})") }
    }

    /// The decomposition of `|j₁ m₁⟩|j₂ m₂⟩` into `|J M⟩` as text: one line
    /// per `|J M⟩`, for all `J` and `M`.
    pub fn table(j1x2: Entry, j2x2: Entry) -> Result<String> {
        let mut out = format!("j1 = {}, j2 = {}   (Condon–Shortley conventions)\n", half(j1x2), half(j2x2));
        let mut jx2 = j1x2 + j2x2;
        while jx2 >= (j1x2 - j2x2).abs() {
            let cs = coefficients(j1x2, j2x2, jx2)?;
            out.push('\n');
            let mut mx2 = jx2;
            while mx2 >= -jx2 {
                let mut terms: Vec<(&(Entry, Entry, Entry), &Coefficient)> = cs.iter().filter(|(k, _)| k.2 == mx2).collect();
                terms.sort_by_key(|t| std::cmp::Reverse(t.0 .0));
                let rhs: Vec<String> = terms
                    .iter()
                    .enumerate()
                    .map(|(i, ((m1, m2, _), c))| {
                        let f = format(c);
                        let (sign, mag) = match f.strip_prefix('-') {
                            Some(m) => (if i == 0 { "-" } else { " - " }, m.to_string()),
                            None => (if i == 0 { "" } else { " + " }, f),
                        };
                        let mag = if mag == "1" { String::new() } else { format!("{mag} ") };
                        format!("{sign}{mag}|{}, {}⟩|{}, {}⟩", half(j1x2), half(*m1), half(j2x2), half(*m2))
                    })
                    .collect();
                out.push_str(&format!("|{}, {}⟩ = {}\n", half(jx2), half(mx2), rhs.join("")));
                mx2 -= 2;
            }
            jx2 -= 2;
        }
        out.pop();
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::group::Group;

    fn rep(g: &str, l: &[Entry]) -> Representation {
        Representation::new(&g.parse::<Group>().unwrap(), l).unwrap()
    }

    #[test]
    fn multiplicities_match_tensor_products() {
        let g: Group = "A2".parse().unwrap();
        let (v, w) = (rep("A2", &[1, 1]), rep("A2", &[1, 1]));
        // 8 ⊗ 8 = 27 + 10 + 10* + 2·8 + 1
        let t = crate::rep::tensor(&g, &crate::Poly::x(&[1, 1]), &crate::Poly::x(&[1, 1])).unwrap();
        for (nu, m) in t.terms() {
            let hw = highest_weight_vectors(&v, &w, nu).unwrap();
            assert_eq!(Integer::from(hw.len()), *m, "multiplicity of {nu:?}");
        }
        assert_eq!(highest_weight_vectors(&v, &w, &[1, 1]).unwrap().len(), 2);
        assert!(highest_weight_vectors(&v, &w, &[3, 3]).unwrap().is_empty());
    }

    #[test]
    fn embeddings_commute_with_generators() {
        for (g, a, b, nu) in [("A1", vec![1], vec![2], vec![1]), ("A2", vec![1, 0], vec![0, 1], vec![1, 1]), ("A2", vec![1, 1], vec![1, 1], vec![1, 1]), ("G2", vec![1, 0], vec![1, 0], vec![0, 1]), ("B2", vec![0, 1], vec![1, 0], vec![0, 1])] {
            let (v, w, t) = (rep(g, &a), rep(g, &b), rep(g, &nu));
            let phis = clebsch_gordan(&v, &w, &t).unwrap();
            assert!(!phis.is_empty(), "{g} {a:?} {b:?} {nu:?}");
            for phi in &phis {
                assert_eq!((phi.rows(), phi.cols()), (v.dim() * w.dim(), t.dim()));
            }
            // The construction without provenance (solving) gives the same.
            assert_eq!(embeddings(&v, &w, &t, false).unwrap(), phis);
        }
    }

    #[test]
    fn rejects_mixed_groups() {
        assert!(clebsch_gordan(&rep("A2", &[1, 0]), &rep("B2", &[1, 0]), &rep("A2", &[1, 0])).is_err());
    }

    fn fact(n: Entry) -> Integer {
        Integer::factorial(n as u64)
    }

    /// Racah's formula, as (sign, square), with arguments twice the spins.
    fn racah(j1: Entry, m1: Entry, j2: Entry, m2: Entry, j: Entry, m: Entry) -> su2::Coefficient {
        let h = |x: Entry| x / 2; // all combinations below are even
        let pre = Rational::new(
            Integer::from(j + 1) * fact(h(j + j1 - j2)) * fact(h(j - j1 + j2)) * fact(h(j1 + j2 - j)) * fact(h(j + m)) * fact(h(j - m)) * fact(h(j1 - m1)) * fact(h(j1 + m1)) * fact(h(j2 - m2)) * fact(h(j2 + m2)),
            fact(h(j1 + j2 + j) + 1),
        )
        .unwrap();
        let mut sum = Rational::ZERO;
        for k in 0..=h(j1 + j2 - j) {
            let args = [k, h(j1 + j2 - j) - k, h(j1 - m1) - k, h(j2 + m2) - k, h(j - j2 + m1) + k, h(j - j1 - m2) + k];
            if args.iter().any(|&a| a < 0) {
                continue;
            }
            let d = args.iter().fold(Integer::ONE, |acc, &a| acc * fact(a));
            let term = Rational::new(Integer::from(if k % 2 == 0 { 1 } else { -1 }), d).unwrap();
            sum = sum.add(&term);
        }
        let sign = if sum.is_zero() { 0 } else if sum.numer().is_negative() { -1 } else { 1 };
        su2::Coefficient { sign, square: pre.mul(&sum).mul(&sum) }
    }

    #[test]
    fn su2_agrees_with_racah() {
        let mut count = 0;
        for j1 in 0..=6 as Entry {
            for j2 in 0..=5 as Entry {
                let mut j = (j1 - j2).abs();
                while j <= j1 + j2 {
                    let cs = su2::coefficients(j1, j2, j).unwrap();
                    for m1 in (-j1..=j1).step_by(2) {
                        for m2 in (-j2..=j2).step_by(2) {
                            let m = m1 + m2;
                            if m.abs() > j {
                                continue;
                            }
                            let ours = cs.get(&(m1, m2, m)).cloned().unwrap_or(su2::Coefficient { sign: 0, square: Rational::ZERO });
                            assert_eq!(ours, racah(j1, m1, j2, m2, j, m), "j1={j1} m1={m1} j2={j2} m2={m2} J={j} M={m} (doubled)");
                            count += 1;
                        }
                    }
                    j += 2;
                }
            }
        }
        assert!(count > 500);
    }

    #[test]
    fn su2_text() {
        let c = su2::coefficient(1, 1, 2, -2, 1, -1).unwrap(); // <1/2 1/2; 1 -1 | 1/2 -1/2>
        assert_eq!(su2::format(&c), "√(2/3)");
        let c = su2::coefficient(1, -1, 2, 0, 1, -1).unwrap(); // <1/2 -1/2; 1 0 | 1/2 -1/2>
        assert_eq!(su2::format(&c), "-√(1/3)");
        let t = su2::table(1, 1).unwrap();
        assert!(t.contains("|1, 0⟩ = √(1/2) |1/2, 1/2⟩|1/2, -1/2⟩ + √(1/2) |1/2, -1/2⟩|1/2, 1/2⟩"), "{t}");
        assert!(t.contains("|0, 0⟩ = √(1/2) |1/2, 1/2⟩|1/2, -1/2⟩ - √(1/2) |1/2, -1/2⟩|1/2, 1/2⟩"), "{t}");
        assert!(su2::coefficient(1, 3, 1, 1, 2, 4).is_err());
        // J = 3 > j1 + j2 = 2: forbidden, so zero.
        assert_eq!(su2::coefficient(2, 2, 2, 0, 6, 2).unwrap().sign, 0);
    }
}
