//! Clebsch–Gordan coefficients: embeddings of `L(ν)` in `V ⊗ W`.
//!
//! As in [`crate::clebsch`], `v_a ⊗ w_b` has index `a·dim(W) + b`. A
//! generator acts by `x(v ⊗ w) = xv ⊗ w + (-1)^{|x||v|} v ⊗ xw`.
//!
//! `V ⊗ W` need not be a direct sum. A vector of weight `ν` killed by all
//! `e_i` generates a submodule with highest weight `ν` that may be larger than
//! `L(ν)`. The homomorphisms `L(ν) → V ⊗ W` correspond to a subspace of
//! those vectors, and their number may be smaller than the multiplicity of
//! `L(ν)` among the composition factors.
//!
//! The matrices commute with all generators as they are, whether the image of
//! the highest weight vector is even or odd.

use super::SuperModule;
use crate::entry;
use crate::error::{invalid, LieError, Result};
use crate::integer::Integer;
use crate::linalg::{kernel, primitive, RowSpace};
use crate::rational::Rational;
use crate::sparse::SparseMatrix;
use crate::Entry;
use std::collections::BTreeMap;

/// A sparse vector: index ↦ non-zero coefficient.
type Vector = BTreeMap<usize, Rational>;
/// For each basis vector, the non-zero entries of its image.
type Columns = Vec<Vec<(usize, Entry)>>;

fn columns(m: &SparseMatrix, scale: Entry) -> Result<Columns> {
    let t = m.transpose();
    (0..t.rows()).map(|j| t.row(j).iter().map(|&(i, x)| Ok((i, entry::mul(x, scale)?))).collect()).collect()
}

fn lcm(a: Entry, b: Entry) -> Result<Entry> {
    entry::mul(a / entry::gcd(a, b)?, b)
}

/// `x += c y`.
fn add_scaled(x: &mut Vector, y: &Vector, c: &Rational) {
    for (&k, v) in y {
        let e = x.entry(k).or_insert(Rational::ZERO);
        *e = e.add(&c.mul(v));
    }
    x.retain(|_, v| !v.is_zero());
}

/// The generators `e_1..e_r, f_1..f_r` of a module, with `e` of the odd node
/// multiplied by `scale` in place of the module's own factor.
fn generators(m: &SuperModule, scale: Entry) -> Result<Vec<Columns>> {
    let r = m.algebra().rank();
    let odd = m.algebra().odd_node();
    let e = (0..r).map(|i| columns(m.e(i)?, if i == odd { scale / m.odd_scale() } else { 1 }));
    e.chain((0..r).map(|i| columns(m.f(i)?, 1))).collect()
}

struct Product<'a> {
    v: &'a SuperModule,
    w: &'a SuperModule,
    left: Vec<Columns>,
    right: Vec<Columns>,
    rank: usize,
}

impl<'a> Product<'a> {
    fn new(v: &'a SuperModule, w: &'a SuperModule, scale: Entry) -> Result<Product<'a>> {
        if v.algebra() != w.algebra() {
            return invalid("The two representations belong to different superalgebras.");
        }
        Ok(Product { v, w, left: generators(v, scale)?, right: generators(w, scale)?, rank: v.algebra().rank() })
    }

    /// Generator `g` (`e_g` for `g < rank`, then the `f`) applied to `u`.
    fn apply(&self, g: usize, u: &Vector) -> Vector {
        let dw = self.w.dim();
        let odd = g % self.rank == self.v.algebra().odd_node();
        let mut out = Vector::new();
        let mut add = |k: usize, x: &Rational, c: Entry| {
            let e = out.entry(k).or_insert(Rational::ZERO);
            *e = e.add(&x.mul(&Rational::from(c)));
        };
        for (&k, x) in u {
            let (a, b) = (k / dw, k % dw);
            for &(i, c) in &self.left[g][a] {
                add(i * dw + b, x, c);
            }
            let sign = if odd && self.v.is_odd(a) { -1 } else { 1 };
            for &(j, c) in &self.right[g][b] {
                add(a * dw + j, x, sign * c);
            }
        }
        out.retain(|_, x| !x.is_zero());
        out
    }

    /// A basis of the vectors of weight `nu` killed by all `e_i`.
    fn singular(&self, nu: &[Entry]) -> Result<Vec<Vector>> {
        let dw = self.w.dim();
        let mut basis = Vec::new();
        for x in self.v.weight_spaces() {
            for y in self.w.weight_spaces().iter().filter(|y| x.weight.iter().zip(&y.weight).zip(nu).all(|((a, b), c)| a + b == *c)) {
                for a in x.offset..x.offset + x.dim {
                    basis.extend((y.offset..y.offset + y.dim).map(|b| a * dw + b));
                }
            }
        }
        basis.sort();
        let mut rows: BTreeMap<(usize, usize), Vec<Integer>> = BTreeMap::new();
        for (t, &k) in basis.iter().enumerate() {
            for i in 0..self.rank {
                for (j, x) in self.apply(i, &Vector::from([(k, Rational::ONE)])) {
                    rows.entry((i, j)).or_insert_with(|| vec![Integer::ZERO; basis.len()])[t] = x.to_integer().expect("integral matrices");
                }
            }
        }
        let rows: Vec<Vec<Integer>> = rows.into_values().collect();
        let sparse = |x: Vec<Integer>| x.into_iter().zip(&basis).filter(|(c, _)| !c.is_zero()).map(|(c, &k)| (k, Rational::from(c))).collect();
        Ok(kernel(&rows, basis.len()).into_iter().map(sparse).collect())
    }
}

/// Each basis vector `v_k`, `k ≥ 1`, of a module as a combination
/// `Σ c f_i v_b` with `b` in weight spaces above.
fn recipes(m: &SuperModule) -> Result<Vec<Vec<(usize, usize, Rational)>>> {
    let f: Vec<Columns> = (0..m.algebra().rank()).map(|i| columns(m.f(i)?, 1)).collect::<Result<_>>()?;
    let mut out = vec![Vec::new(); m.dim()];
    for sp in &m.weight_spaces()[1..] {
        let mut space = RowSpace::new(sp.dim);
        let mut used = Vec::new();
        'all: for (i, columns) in f.iter().enumerate() {
            for (b, image) in columns.iter().enumerate().take(sp.offset) {
                // The image of a basis vector lies in one weight space.
                if image.first().is_none_or(|&(k, _)| !(sp.offset..sp.offset + sp.dim).contains(&k)) {
                    continue;
                }
                let mut x = vec![Integer::ZERO; sp.dim];
                image.iter().for_each(|&(k, c)| x[k - sp.offset] = Integer::from(c));
                if space.try_add(&x) {
                    used.push((i, b));
                }
                if used.len() == sp.dim {
                    break 'all;
                }
            }
        }
        for k in 0..sp.dim {
            let mut unit = vec![Integer::ZERO; sp.dim];
            unit[k] = Integer::ONE;
            let c = space.coords(&unit).ok_or_else(|| LieError::InvalidArgument("Internal error: the module is not generated by its highest weight vector.".into()))?;
            out[sp.offset + k] = used.iter().zip(c).filter(|(_, c)| !c.is_zero()).map(|(&(i, b), c)| (i, b, c)).collect();
        }
    }
    Ok(out)
}

fn integral(x: &Rational) -> Result<Entry> {
    x.to_integer().ok_or_else(|| LieError::InvalidArgument("Internal error: non-integral embedding.".into()))?.to_entry()
}

/// The highest weight vectors of weight `nu` in `V ⊗ W`: a basis of the
/// vectors killed by all `e_i`, as `(index, value)` pairs. Not each of them
/// generates an irreducible submodule; see [`clebsch_gordan`].
pub fn highest_weight_vectors(v: &SuperModule, w: &SuperModule, nu: &[Entry]) -> Result<Vec<Vec<(usize, Entry)>>> {
    let p = Product::new(v, w, lcm(v.odd_scale(), w.odd_scale())?)?;
    v.algebra().check_weight(nu)?;
    p.singular(nu)?.into_iter().map(|u| u.into_iter().map(|(k, x)| Ok((k, integral(&x)?))).collect()).collect()
}

/// A basis of the homomorphisms from `target = L(ν)` to `V ⊗ W`, as
/// `dim V·dim W × dim L(ν)` integer matrices whose column `k` is the image of
/// basis vector `k`. They commute with all generators.
pub fn clebsch_gordan(v: &SuperModule, w: &SuperModule, target: &SuperModule) -> Result<Vec<SparseMatrix>> {
    if v.algebra() != target.algebra() {
        return invalid("The representations belong to different superalgebras.");
    }
    let scale = lcm(lcm(v.odd_scale(), w.odd_scale())?, target.odd_scale())?;
    let p = Product::new(v, w, scale)?;
    let singular = p.singular(target.highest_weight())?;
    if singular.is_empty() {
        return Ok(Vec::new());
    }
    let recipes = recipes(target)?;
    let action = generators(target, scale)?;
    let maps: Vec<Vec<Vector>> = singular.iter().map(|u| extend(&p, &recipes, u)).collect();
    // Where the maps fail to commute with the generators; this is linear in
    // the highest weight vector.
    let mut failures: BTreeMap<(usize, usize, usize), Vec<Rational>> = BTreeMap::new();
    for (t, phi) in maps.iter().enumerate() {
        for (g, columns) in action.iter().enumerate() {
            for (k, image) in columns.iter().enumerate() {
                let mut d = p.apply(g, &phi[k]);
                for &(r, c) in image {
                    add_scaled(&mut d, &phi[r], &Rational::from(-c));
                }
                for (j, x) in d {
                    failures.entry((g, k, j)).or_insert_with(|| vec![Rational::ZERO; maps.len()])[t] = x;
                }
            }
        }
    }
    let mut equations = RowSpace::new(maps.len());
    for x in failures.values() {
        equations.try_add(&primitive(x));
    }
    let mut out = Vec::new();
    for c in equations.kernel() {
        let mut phi = vec![Vector::new(); target.dim()];
        for (c, m) in c.iter().zip(&maps).filter(|(c, _)| !c.is_zero()) {
            let c = Rational::from(c.clone());
            phi.iter_mut().zip(m).for_each(|(x, y)| add_scaled(x, y, &c));
        }
        // The image of the highest weight vector is made primitive. The
        // lattice of V ⊗ W is stable under divided powers of the f_i, from
        // which the basis of the target is built, so the rest is integral.
        let top: Vec<Rational> = phi[0].values().cloned().collect();
        let factor = Rational::from(primitive(&top)[0].clone()).div(&top[0])?;
        let mut triples = Vec::new();
        for (k, column) in phi.iter().enumerate() {
            for (&j, x) in column {
                triples.push((j, k, integral(&x.mul(&factor))?));
            }
        }
        out.push(SparseMatrix::from_triples(v.dim() * w.dim(), target.dim(), triples)?);
    }
    Ok(out)
}

/// The images of all basis vectors when that of the first is `u`, if there is
/// such a homomorphism.
fn extend(p: &Product, recipes: &[Vec<(usize, usize, Rational)>], u: &Vector) -> Vec<Vector> {
    let mut phi = vec![u.clone()];
    let mut known: BTreeMap<(usize, usize), Vector> = BTreeMap::new();
    for recipe in &recipes[1..] {
        let mut x = Vector::new();
        for (i, b, c) in recipe {
            let y = known.entry((*i, *b)).or_insert_with(|| p.apply(p.rank + i, &phi[*b]));
            add_scaled(&mut x, y, c);
        }
        phi.push(x);
    }
    phi
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::poly::Poly;
    use crate::superalgebra::SuperAlgebra;

    fn module(s: &SuperAlgebra, v: &[Entry]) -> SuperModule {
        SuperModule::new(s, v, 2000).unwrap()
    }

    /// The generator on the tensor product, from Kronecker products.
    fn on_product(v: &SuperModule, w: &SuperModule, g: usize, scale: Entry) -> SparseMatrix {
        let r = v.algebra().rank();
        let odd = g % r == v.algebra().odd_node();
        let get = |m: &SuperModule| if g < r { m.e(g).unwrap().scale(if odd { scale / m.odd_scale() } else { 1 }).unwrap() } else { m.f(g - r).unwrap().clone() };
        let sign = SparseMatrix::diagonal(&(0..v.dim()).map(|a| if odd && v.is_odd(a) { -1 } else { 1 }).collect::<Vec<_>>());
        let one = SparseMatrix::diagonal(&vec![1; w.dim()]);
        get(v).kron(&one).unwrap().add(&sign.kron(&get(w)).unwrap()).unwrap()
    }

    /// Check all embeddings; the number of homomorphisms, of highest weight
    /// vectors and of factors, for each factor.
    fn check(s: &SuperAlgebra, a: &[Entry], b: &[Entry]) -> Vec<(Vec<Entry>, usize, usize, i64)> {
        let (v, w) = (module(s, a), module(s, b));
        let t = s.tensor(&Poly::x(a), &Poly::x(b)).unwrap();
        let mut out = Vec::new();
        let mut all: Vec<Vec<Integer>> = Vec::new();
        for (nu, c) in t.terms() {
            let l = module(s, nu);
            let maps = clebsch_gordan(&v, &w, &l).unwrap();
            let scale = [w.odd_scale(), l.odd_scale()].iter().fold(v.odd_scale(), |x, &y| lcm(x, y).unwrap());
            for phi in &maps {
                for g in 0..2 * s.rank() {
                    let x = if g < s.rank() { l.e(g).unwrap().scale(if g == s.odd_node() { scale / l.odd_scale() } else { 1 }).unwrap() } else { l.f(g - s.rank()).unwrap().clone() };
                    assert_eq!(on_product(&v, &w, g, scale).mul(phi).unwrap().to_dense(), phi.mul(&x).unwrap().to_dense(), "{s} {a:?} {b:?} {nu:?}");
                }
                let d = phi.to_dense();
                all.extend((0..l.dim()).map(|k| (0..d.rows()).map(|j| Integer::from(d.get(j, k))).collect()));
            }
            let singular = highest_weight_vectors(&v, &w, nu).unwrap().len();
            assert!(maps.len() <= singular);
            assert!(maps.len() as i64 <= c.to_i64().unwrap());
            out.push((nu.to_vec(), maps.len(), singular, c.to_i64().unwrap()));
        }
        // The submodules are independent, and everything for a direct sum.
        if all.len() <= 300 {
            let mut space = RowSpace::new(v.dim() * w.dim());
            assert!(all.iter().all(|x| space.try_add(x)), "{s} {a:?} {b:?}");
        }
        if s.splits(&t).unwrap() {
            assert_eq!(all.len(), v.dim() * w.dim());
            assert!(out.iter().all(|x| x.1 == x.2 && x.1 as i64 == x.3), "{s} {a:?} {b:?} {out:?}");
        }
        out
    }

    /// Highest weight vectors that generate reducible modules, and factors
    /// that are not submodules.
    #[test]
    fn not_direct_sums() {
        let find = |name: &str, a: &[Entry], b: &[Entry], nu: &[Entry]| {
            let r = check(&name.parse().unwrap(), a, b);
            let x = r.iter().find(|x| x.0 == nu).unwrap();
            (x.1, x.2, x.3)
        };
        assert_eq!(find("D(2,1;1/2)", &[2, 0, 0], &[2, 0, 0], &[3, 1, 1]), (0, 1, 1));
        assert_eq!(find("osp(3|2)", &[0, 2], &[0, 1], &[2, 2]), (0, 1, 1));
        assert_eq!(find("sl(2|1)", &[1, 0], &[2, 1], &[2, 2]), (1, 2, 3));
        // V ⊗ V* for sl(2|2): the trivial module occurs twice, once as a
        // submodule.
        assert_eq!(find("sl(2|2)", &[1, 0, 1], &[0, 1, -1], &[0, 0, 0]).0, 1);
    }

    #[test]
    fn embeddings() {
        let cases: &[(&str, &[Entry], &[Entry])] = &[
            ("osp(1|2)", &[1], &[2]), ("osp(1|2)", &[3], &[2]), ("osp(1|4)", &[1, 0], &[0, 1]), ("sl(2|1)", &[1, 1], &[1, 1]), ("sl(2|1)", &[1, 0], &[2, 1]), ("sl(1|2)", &[1, 1], &[1, 0]), ("sl(2|2)", &[1, 0, 1], &[1, 0, 1]), ("sl(3|1)", &[1, 0, 1], &[0, 1, -1]),
            ("osp(2|2)", &[1, 1], &[1, 0]), ("osp(3|2)", &[0, 1], &[0, 1]), ("osp(3|2)", &[1, 1], &[0, 1]), ("osp(3|2)", &[0, 2], &[0, 1]), ("osp(4|2)", &[0, 0, 1], &[0, 0, 1]), ("D(2,1;1/2)", &[2, 0, 0], &[2, 0, 0]), ("G(3)", &[2, 0, 0], &[2, 0, 0]),
        ];
        std::thread::scope(|t| {
            for &(name, a, b) in cases {
                t.spawn(move || {
                    let s: SuperAlgebra = name.parse().unwrap();
                    if s.is_finite_dimensional(a).unwrap() && s.is_finite_dimensional(b).unwrap() {
                        check(&s, a, b);
                    } else {
                        panic!("{name} {a:?} {b:?}");
                    }
                });
            }
        });
    }
}
