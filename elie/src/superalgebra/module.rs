//! Irreducible modules of superalgebras as integer matrices.
//!
//! The construction is that of [`crate::representation`]: weight spaces are
//! built from the highest weight down, and a vector below the top is
//! represented by its images under all the `e_j`, which determine it (a
//! vector killed by every `e_j` generates a proper submodule, so it is zero).
//! The images of the spanning vectors follow from
//!
//! ```text
//! e_j f_i^(k) b = ± f_i^(k) e_j b                            (j ≠ i)
//! e_i f_i^(k) b = f_i^(k) e_i b + (μ_i + k + 1) f_i^(k-1) b  (i even)
//! e_i f_i b     = -f_i e_i b + h_i b                         (i odd)
//! ```
//!
//! with the minus sign when both generators are odd. Nothing here depends on
//! the module being typical. Two differences with the Lie algebra case:
//!
//! * No formula gives the multiplicities, so the rank of each weight space
//!   is computed. It is exact: vectors independent modulo a prime are
//!   independent, and every other spanning vector is then checked to be a
//!   combination of them.
//! * Weight spaces are indexed by the combination of simple roots subtracted
//!   from the highest weight. For `sl(n|n)` this is finer than the weight.
//!
//! The spanning vectors use divided powers of the even `f_i` and first
//! powers of the odd one, and span a lattice stable under all of these and
//! under the `e_i`; so the matrices are integral.

use super::{common_denominator, Family, SuperAlgebra};
use crate::entry;
use crate::error::{invalid, LieError, Result};
use crate::integer::Integer;
use crate::linalg::{lattice_basis, reduce_basis, Coordinates, ModRowSpace};
use crate::matrix::{vec_to_string, Matrix};
use crate::rational::Rational;
use crate::representation::{Check, Provenance};
use crate::sparse::SparseMatrix;
use crate::Entry;
use std::collections::HashMap;

/// A weight space of a module.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SuperWeightSpace {
    /// Its weight.
    pub weight: Vec<Entry>,
    /// The highest weight minus this weight, in simple roots.
    pub below: Vec<Entry>,
    /// Index of its first basis vector.
    pub offset: usize,
    /// Its dimension.
    pub dim: usize,
}

/// A finite-dimensional irreducible module given by integer matrices.
#[derive(Clone)]
pub struct SuperModule {
    pub(super) algebra: SuperAlgebra,
    pub(super) highest_weight: Vec<Entry>,
    pub(super) odd_scale: Entry,
    pub(super) spaces: Vec<SuperWeightSpace>,
    /// Position in `spaces` of each basis vector.
    pub(super) space_of: Vec<usize>,
    pub(super) e: Vec<SparseMatrix>,
    pub(super) f: Vec<SparseMatrix>,
    provenance: Vec<Option<Provenance>>,
    checks: Vec<Check>,
}

impl SuperModule {
    /// The irreducible module with highest weight `v`. Fails if its
    /// dimension exceeds `max_dim`.
    pub fn new(s: &SuperAlgebra, v: &[Entry], max_dim: usize) -> Result<SuperModule> {
        s.check_highest_weight(v)?;
        // Refuse at once where a formula gives the dimension.
        if (matches!(s.family(), Family::Sl { .. } | Family::Osp { .. }) || s.is_typical(v)?)
            && s.dim(v).is_ok_and(|d| d > Integer::from(max_dim))
        {
            return too_large(s, v, max_dim);
        }
        Builder::new(s, v)?.build(max_dim)
    }

    /// The same, followed by the verifications of [`SuperModule::verify`],
    /// whose results are kept in [`SuperModule::checks`].
    pub fn verified(s: &SuperAlgebra, v: &[Entry], max_dim: usize) -> Result<SuperModule> {
        let mut m = SuperModule::new(s, v, max_dim)?;
        m.checks = m.verify()?;
        Ok(m)
    }

    /// The verifications made by [`SuperModule::verified`] (none after
    /// [`SuperModule::new`]).
    pub fn checks(&self) -> &[Check] {
        &self.checks
    }

    /// The superalgebra.
    pub fn algebra(&self) -> &SuperAlgebra {
        &self.algebra
    }

    /// The highest weight.
    pub fn highest_weight(&self) -> &[Entry] {
        &self.highest_weight
    }

    /// The dimension.
    pub fn dim(&self) -> usize {
        self.space_of.len()
    }

    /// The weight spaces, by depth below the highest weight.
    pub fn weight_spaces(&self) -> &[SuperWeightSpace] {
        &self.spaces
    }

    /// The weight of basis vector `v`.
    pub fn weight(&self, v: usize) -> &[Entry] {
        &self.spaces[self.space_of[v]].weight
    }

    /// Whether basis vector `v` is odd; the highest weight vector is even.
    pub fn is_odd(&self, v: usize) -> bool {
        self.algebra.is_odd(&self.spaces[self.space_of[v]].below)
    }

    /// The superdimension: the number of even minus odd basis vectors.
    pub fn sdim(&self) -> Entry {
        (0..self.dim()).map(|v| if self.is_odd(v) { -1 } else { 1 }).sum()
    }

    /// The factor `N` by which `e` and `h` of the odd node are multiplied to
    /// make all matrices integral: `h = N·h_s`, where `h_s` has the
    /// Kac–Dynkin label as eigenvalue. It is 1 when the labels are integers.
    pub fn odd_scale(&self) -> Entry {
        self.odd_scale
    }

    fn generator_index(&self, i: usize) -> Result<usize> {
        if i < self.e.len() { Ok(i) } else { invalid(format!("Generator index {} out of range 1..{}.", i + 1, self.e.len())) }
    }

    /// The matrix of `e_i` (0-based).
    pub fn e(&self, i: usize) -> Result<&SparseMatrix> {
        Ok(&self.e[self.generator_index(i)?])
    }

    /// The matrix of `f_i` (0-based).
    pub fn f(&self, i: usize) -> Result<&SparseMatrix> {
        Ok(&self.f[self.generator_index(i)?])
    }

    /// The matrix of `h_i` (0-based): the bracket (for the odd node, the
    /// anticommutator) of `e_i` and `f_i`.
    pub fn h(&self, i: usize) -> Result<SparseMatrix> {
        let i = self.generator_index(i)?;
        let scale = scales(&self.algebra, self.odd_scale);
        let per_space = self
            .spaces
            .iter()
            .map(|sp| self.algebra.kac_labels(&sp.weight)?[i].mul(&scale[i]).to_integer().expect("scaled to integers").to_entry())
            .collect::<Result<Vec<_>>>()?;
        Ok(SparseMatrix::diagonal(&self.space_of.iter().map(|&u| per_space[u]).collect::<Vec<_>>()))
    }

    /// How basis vector `v` was built: `f_i^(k)` of an earlier one.
    pub fn provenance(&self, v: usize) -> Option<Provenance> {
        self.provenance[v]
    }
}

impl PartialEq for SuperModule {
    fn eq(&self, other: &Self) -> bool {
        self.algebra == other.algebra && self.highest_weight == other.highest_weight
    }
}

impl std::fmt::Debug for SuperModule {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "SuperModule({}, {}, dim {})", self.algebra, vec_to_string(&self.highest_weight), self.dim())
    }
}

/// The factor of each `h_i`: `n` at the odd node.
pub(super) fn scales(s: &SuperAlgebra, n: Entry) -> Vec<Rational> {
    (0..s.rank()).map(|i| Rational::from(if i == s.odd_node() { n } else { 1 })).collect()
}

struct Builder<'a> {
    s: &'a SuperAlgebra,
    highest_weight: Vec<Entry>,
    odd_scale: Entry,
    /// `α_i(h_j)`, with the scaled `h`.
    cartan: Vec<Vec<Entry>>,
    /// The eigenvalues of the `h_j` on the highest weight vector.
    top: Vec<Entry>,
    spaces: Vec<SuperWeightSpace>,
    index: HashMap<Vec<Entry>, usize>,
    /// `e_j` from space `u` to the one above.
    eb: HashMap<(usize, usize), Matrix>,
    /// `f_i` from space `u` to the one below.
    fb: HashMap<(usize, usize), Matrix>,
    provenance: Vec<Option<Provenance>>,
}

/// The target of a generator: `(generator, space, offset in the images)`.
type Above = Vec<(usize, usize, usize)>;

/// A vector in a weight space, or `None` for zero.
type InSpace = Option<(usize, Vec<Entry>)>;

impl<'a> Builder<'a> {
    fn new(s: &'a SuperAlgebra, v: &[Entry]) -> Result<Builder<'a>> {
        let odd = s.odd_node();
        let (cartan, labels) = (s.cartan(), s.kac_labels(v)?);
        let n = common_denominator(cartan.iter().map(|row| &row[odd]).chain([&labels[odd]])).to_entry()?;
        let scale = scales(s, n);
        let scaled = |row: &[Rational]| -> Result<Vec<Entry>> {
            row.iter().zip(&scale).map(|(x, c)| x.mul(c).to_integer().ok_or_else(|| LieError::InvalidArgument("Internal error: a label is not an integer.".into()))?.to_entry()).collect()
        };
        Ok(Builder {
            s,
            highest_weight: v.to_vec(),
            odd_scale: n,
            cartan: cartan.iter().map(|row| scaled(row)).collect::<Result<_>>()?,
            top: scaled(&labels)?,
            spaces: Vec::new(),
            index: HashMap::new(),
            eb: HashMap::new(),
            fb: HashMap::new(),
            provenance: Vec::new(),
        })
    }

    fn build(mut self, max_dim: usize) -> Result<SuperModule> {
        let r = self.s.rank();
        self.add_space(vec![0; r], 1)?;
        self.provenance.push(None);
        let mut level = vec![0];
        while !level.is_empty() {
            let mut next: Vec<Vec<Entry>> = Vec::new();
            for &u in &level {
                for i in 0..r {
                    let mut b = self.spaces[u].below.clone();
                    b[i] += 1;
                    next.push(b);
                }
            }
            next.sort_by(|a, b| b.cmp(a));
            next.dedup();
            level.clear();
            for below in next {
                if let Some(u) = self.build_space(below)? {
                    level.push(u);
                }
                if self.provenance.len() > max_dim {
                    return too_large(self.s, &self.highest_weight, max_dim);
                }
            }
        }
        self.finish()
    }

    fn add_space(&mut self, below: Vec<Entry>, dim: usize) -> Result<usize> {
        let u = self.spaces.len();
        let weight = entry::sub_vec(&self.highest_weight, &self.s.root_weight(&below)?)?;
        self.index.insert(below.clone(), u);
        self.spaces.push(SuperWeightSpace { weight, below, offset: self.provenance.len(), dim });
        Ok(u)
    }

    /// The space `c` steps of `α_i` above (`c > 0`) or below space `u`.
    fn shift(&self, u: usize, i: usize, c: Entry) -> Option<usize> {
        self.above(&self.spaces[u].below, i, c)
    }

    fn above(&self, below: &[Entry], i: usize, c: Entry) -> Option<usize> {
        let mut b = below.to_vec();
        b[i] -= c;
        self.index.get(&b).copied()
    }

    fn is_odd(&self, i: usize) -> bool {
        i == self.s.odd_node()
    }

    /// `f_i^(k) v` for `v` in space `u`.
    fn f_divided(&self, i: usize, k: u32, u: usize, v: &[Entry]) -> Result<InSpace> {
        let (mut u, mut v) = (u, v.to_vec());
        for _ in 0..k {
            let Some(t) = self.shift(u, i, -1) else { return Ok(None) };
            v = self.fb[&(u, i)].mul_vec(&v)?;
            u = t;
        }
        let fact = (1..=k as Entry).try_fold(1, entry::mul)?;
        if v.iter().any(|x| x % fact != 0) {
            return invalid("Internal error: a divided power left the integral lattice.");
        }
        Ok(Some((u, v.iter().map(|x| x / fact).collect())))
    }

    /// The images of `f_i^(k) b` under the `e_j` of `above`, concatenated,
    /// for the basis vector `b = col` of space `src`; `mu` holds the
    /// eigenvalues of the `h_j` on the result.
    #[allow(clippy::too_many_arguments)]
    fn image_of(&self, above: &Above, width: usize, mu: &[Entry], i: usize, k: u32, src: usize, col: usize) -> Result<Vec<Integer>> {
        let mut b = vec![0; self.spaces[src].dim];
        b[col] = 1;
        let mut image = vec![0 as Entry; width];
        for &(j, t, off) in above {
            let mut add = |res: InSpace, c: Entry| -> Result<()> {
                if let Some((space, v)) = res {
                    debug_assert_eq!(space, t);
                    entry::add_scaled_to(&mut image[off..off + v.len()], c, &v)?;
                }
                Ok(())
            };
            if let Some(s1) = self.shift(src, j, 1) {
                let v1 = self.eb[&(src, j)].mul_vec(&b)?;
                add(self.f_divided(i, k, s1, &v1)?, if self.is_odd(i) && self.is_odd(j) { -1 } else { 1 })?;
            }
            if j == i {
                // h_i on b, for k = 1; b has weight mu + α_i.
                let c = if self.is_odd(i) { entry::add(mu[i], self.cartan[i][i])? } else { entry::add(mu[i], k as Entry + 1)? };
                add(self.f_divided(i, k - 1, src, &b)?, c)?;
            }
        }
        Ok(image.into_iter().map(Integer::from).collect())
    }

    /// Build the weight space `below` the highest weight, if it is not zero.
    fn build_space(&mut self, below: Vec<Entry>) -> Result<Option<usize>> {
        let r = self.s.rank();
        let mut above: Above = Vec::new();
        let mut width = 0;
        for j in 0..r {
            if let Some(t) = self.above(&below, j, 1) {
                above.push((j, t, width));
                width += self.spaces[t].dim;
            }
        }
        let mut mu = self.top.clone();
        for (row, &c) in self.cartan.iter().zip(&below) {
            entry::add_scaled_to(&mut mu, -c, row)?;
        }
        // Spanning vectors f_i^(k) b, by decreasing k.
        let mut sources = Vec::new();
        for i in 0..r {
            for k in 1..=if self.is_odd(i) { 1 } else { u32::MAX } {
                let Some(src) = self.above(&below, i, k as Entry) else { break };
                sources.push((k, i, src));
            }
        }
        sources.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut cands: Vec<(Vec<Integer>, Provenance)> = Vec::new();
        for &(k, i, src) in &sources {
            for col in 0..self.spaces[src].dim {
                let image = self.image_of(&above, width, &mu, i, k, src, col)?;
                if image.iter().any(|x| !x.is_zero()) {
                    cands.push((image, Provenance { generator: i, power: k, from: self.spaces[src].offset + col }));
                }
            }
        }
        if cands.is_empty() {
            return Ok(None);
        }
        let (basis, provenance) = lattice(cands);
        let coords = Coordinates::new(&basis).expect("a basis is independent");
        let dim = basis.len();
        let u = self.add_space(below, dim)?;
        self.provenance.extend(provenance);
        for &(j, t, off) in &above {
            // e_j on the basis: a segment of the images.
            let rows = self.spaces[t].dim;
            let mut m = Matrix::zero(rows, dim);
            for (col, img) in basis.iter().enumerate() {
                for row in 0..rows {
                    m.set(row, col, img[off + row].to_entry()?);
                }
            }
            self.eb.insert((u, j), m);
            // f_j from the space above: coordinates of f_j b.
            let mut m = Matrix::zero(dim, rows);
            for col in 0..rows {
                let image = self.image_of(&above, width, &mu, j, 1, t, col)?;
                let x = exact_coords(&coords, &basis, &image)
                    .ok_or_else(|| LieError::InvalidArgument("Internal error: f_i left the integral lattice.".into()))?;
                for (row, v) in x.iter().enumerate() {
                    m.set(row, col, v.to_entry()?);
                }
            }
            self.fb.insert((t, j), m);
        }
        Ok(Some(u))
    }

    fn finish(self) -> Result<SuperModule> {
        let n = self.provenance.len();
        let assemble = |blocks: &HashMap<(usize, usize), Matrix>, i: usize, up: Entry| -> Result<SparseMatrix> {
            let mut triples = Vec::new();
            for (&(u, _), m) in blocks.iter().filter(|(k, _)| k.1 == i) {
                let t = self.shift(u, i, up).expect("the target space exists");
                let (row0, col0) = (self.spaces[t].offset, self.spaces[u].offset);
                for (r, row) in m.iter_rows().enumerate() {
                    triples.extend(row.iter().enumerate().filter(|(_, x)| **x != 0).map(|(c, &x)| (row0 + r, col0 + c, x)));
                }
            }
            SparseMatrix::from_triples(n, n, triples)
        };
        let r = self.s.rank();
        let e = (0..r).map(|i| assemble(&self.eb, i, 1)).collect::<Result<_>>()?;
        let f = (0..r).map(|i| assemble(&self.fb, i, -1)).collect::<Result<_>>()?;
        Ok(SuperModule {
            algebra: self.s.clone(),
            space_of: self.spaces.iter().enumerate().flat_map(|(u, sp)| std::iter::repeat_n(u, sp.dim)).collect(),
            highest_weight: self.highest_weight,
            odd_scale: self.odd_scale,
            spaces: self.spaces,
            e,
            f,
            provenance: self.provenance,
            checks: Vec::new(),
        })
    }
}

/// A basis of the lattice spanned by the candidates, with the provenance of
/// those basis vectors that are candidates.
///
/// Candidates independent modulo a prime are chosen first. When they do not
/// span the lattice, it is described in coordinates with respect to them,
/// where it contains `ℤ^m` with a small index, and a Hermite normal form is
/// taken there. The basis is then reduced: a skew one makes the entries of
/// the matrices grow from one weight space to the next.
fn lattice(cands: Vec<(Vec<Integer>, Provenance)>) -> (Vec<Vec<Integer>>, Vec<Option<Provenance>>) {
    let mut modular = ModRowSpace::new();
    let chosen: Vec<usize> = (0..cands.len()).filter(|&c| modular.try_add(&cands[c].0)).collect();
    let basis: Vec<Vec<Integer>> = chosen.iter().map(|&c| cands[c].0.clone()).collect();
    if let Some(coords) = Coordinates::new(&basis).filter(|_| !basis.is_empty()) {
        let d = coords.denominator();
        let scaled: Vec<Vec<Integer>> = cands.iter().map(|(v, _)| coords.scaled_coords(v)).collect();
        if cands.iter().zip(&scaled).all(|((v, _), x)| is_combination(x, &basis, d, v)) {
            let unit = |i: usize| -> Vec<Integer> { (0..basis.len()).map(|j| if i == j { d.clone() } else { Integer::ZERO }).collect() };
            let mut rows: Vec<Vec<Integer>> = (0..basis.len()).map(unit).collect();
            rows.extend(scaled.into_iter().filter(|x| x.iter().any(|y| !y.rem_trunc(d).expect("non-zero").is_zero())));
            if rows.len() == basis.len() {
                let provenance = chosen.iter().map(|&c| Some(cands[c].1)).collect();
                return (basis, provenance);
            }
            let combine = |x: &Vec<Integer>| -> Vec<Integer> {
                (0..basis[0].len())
                    .map(|c| {
                        let sum = x.iter().zip(&basis).filter(|(a, _)| !a.is_zero()).fold(Integer::ZERO, |s, (a, b)| s + a * &b[c]);
                        sum.div_trunc(d).expect("non-zero")
                    })
                    .collect()
            };
            return reduced(lattice_basis(&rows).iter().map(combine).collect(), &cands);
        }
    }
    // The prime divides some minor: work with the vectors themselves.
    reduced(lattice_basis(&cands.iter().map(|c| c.0.clone()).collect::<Vec<_>>()), &cands)
}

/// A reduced basis of the same lattice, with the provenance of the vectors
/// that are candidates.
fn reduced(mut basis: Vec<Vec<Integer>>, cands: &[(Vec<Integer>, Provenance)]) -> (Vec<Vec<Integer>>, Vec<Option<Provenance>>) {
    reduce_basis(&mut basis);
    let provenance = basis.iter().map(|b| cands.iter().find(|c| c.0 == *b).map(|c| c.1)).collect();
    (basis, provenance)
}

/// Whether `d·v = Σ x_k·basis_k`.
fn is_combination(x: &[Integer], basis: &[Vec<Integer>], d: &Integer, v: &[Integer]) -> bool {
    let mut rest: Vec<Integer> = v.iter().map(|y| y * d).collect();
    for (xk, b) in x.iter().zip(basis).filter(|(xk, _)| !xk.is_zero()) {
        for (y, bk) in rest.iter_mut().zip(b).filter(|(_, bk)| !bk.is_zero()) {
            *y -= xk * bk;
        }
    }
    rest.iter().all(Integer::is_zero)
}

/// The integers `x` with `v = Σ x_k·basis_k`, if there are any. Unlike for
/// [`Coordinates::integer_coords`], `v` need not be in the span.
fn exact_coords(c: &Coordinates, basis: &[Vec<Integer>], v: &[Integer]) -> Option<Vec<Integer>> {
    c.integer_coords(v).filter(|x| is_combination(x, basis, &Integer::ONE, v))
}

fn too_large<T>(s: &SuperAlgebra, v: &[Entry], max_dim: usize) -> Result<T> {
    invalid(format!("The module of {s} with highest weight {} has dimension more than {max_dim}, which is too large to construct.", vec_to_string(v)))
}
