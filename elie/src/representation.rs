//! Explicit matrices of irreducible representations.
//!
//! [`Representation::new`] builds the irreducible module `V(λ)` of a
//! (reductive) group as integer matrices of the Chevalley generators `e_i`,
//! `f_i`, `h_i` acting on a basis of weight vectors.
//!
//! # Algorithm
//!
//! Weight spaces are built one at a time, in order of depth below the highest
//! weight `λ`. A weight vector `w` of weight `μ ≠ λ` is zero exactly when
//! every `e_j` kills it (an irreducible module has no other highest weight
//! vectors), so a vector of `V_μ` is determined by its images `e_j w` in the
//! weight spaces above, which are already built. These images are computed
//! with the commutation relations, without ever writing down `w` itself:
//!
//! ```text
//! e_j f_i^(k) b = f_i^(k) e_j b                                (j ≠ i)
//! e_i f_i^(k) b = f_i^(k) e_i b + (μ_i + k + 1) f_i^(k-1) b    (b of weight μ + kα_i)
//! ```
//!
//! where `f^(k) = f^k / k!` are divided powers.
//!
//! The basis is a ℤ-basis of Kostant's lattice `V_ℤ = U_ℤ⁻ v_λ`, spanned in
//! each weight space by the vectors `f_i^(k) b`, for `b` in the basis of
//! `V_{μ+kα_i}`. Every root vector and divided power preserves `V_ℤ`, so all
//! matrices are integral. When possible the basis vectors are chosen among
//! those spanning vectors (each basis vector is then `f_i^(k)` applied to an
//! earlier one: its [`Provenance`]); otherwise a Hermite normal form basis is
//! used.
//!
//! The number of independent vectors found in each weight space is compared
//! with Freudenthal's multiplicity, and the result is checked against the
//! defining relations and the Casimir operator (see [`Check`]).

use crate::chevalley::RootSystem;
use crate::entry;
use crate::error::{invalid, Result};
use crate::group::Group;
use crate::integer::Integer;
use crate::linalg::{lattice_basis, Coordinates, ModRowSpace, RowSpace};
use crate::matrix::Matrix;
use crate::rep;
use crate::sparse::SparseMatrix;
use crate::Entry;
use std::collections::HashMap;

/// How a basis vector was obtained: `f_i^(k)` (a divided power, `k ≥ 1`)
/// applied to the basis vector `from`. `generator` is 0-based.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Provenance {
    pub generator: usize,
    pub power: u32,
    pub from: usize,
}

/// The outcome of one verification of a constructed representation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Check {
    pub name: String,
    pub passed: bool,
}

/// A weight space: its weight, depth below the highest weight (the number
/// of simple roots to subtract from it), and position in the basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WeightSpace {
    pub weight: Vec<Entry>,
    pub depth: usize,
    /// Index of its first basis vector.
    pub offset: usize,
    /// Its dimension (the multiplicity of the weight).
    pub dim: usize,
}

type Space = WeightSpace;

/// An irreducible representation given by integer matrices.
#[derive(Clone)]
pub struct Representation {
    group: Group,
    highest_weight: Vec<Entry>,
    roots: RootSystem,
    spaces: Vec<Space>,
    weights: Vec<Vec<Entry>>,
    e: Vec<SparseMatrix>,
    f: Vec<SparseMatrix>,
    provenance: Vec<Option<Provenance>>,
    checks: Vec<Check>,
}

impl Representation {
    /// The irreducible representation of `g` with dominant highest weight
    /// `lambda` (fundamental-weight coordinates, as in LiE).
    pub fn new(g: &Group, lambda: &[Entry]) -> Result<Representation> {
        g.check_weight(lambda)?;
        g.check_dominant(lambda)?;
        Builder::new(g, lambda)?.build()
    }

    /// The group.
    pub fn group(&self) -> &Group {
        &self.group
    }

    /// The highest weight.
    pub fn highest_weight(&self) -> &[Entry] {
        &self.highest_weight
    }

    /// The dimension.
    pub fn dim(&self) -> usize {
        self.weights.len()
    }

    /// The weight of each basis vector. The basis is ordered by depth below
    /// the highest weight, then by decreasing weight; vectors of the same
    /// weight are consecutive.
    pub fn weights(&self) -> &[Vec<Entry>] {
        &self.weights
    }

    /// The weight spaces in basis order.
    pub fn weight_spaces(&self) -> &[WeightSpace] {
        &self.spaces
    }

    /// The matrix of `e_i` (0-based `i < ss_rank`).
    pub fn e(&self, i: usize) -> Result<&SparseMatrix> {
        self.e.get(i).ok_or_else(|| generator_error(i, self.e.len()))
    }

    /// The matrix of `f_i` (0-based `i < ss_rank`).
    pub fn f(&self, i: usize) -> Result<&SparseMatrix> {
        self.f.get(i).ok_or_else(|| generator_error(i, self.f.len()))
    }

    /// The matrix of `h_i` (0-based `i < rank`): diagonal, with the `i`-th
    /// coordinate of each basis vector's weight. For a toral coordinate this
    /// is the action of the corresponding toral generator.
    pub fn h(&self, i: usize) -> Result<SparseMatrix> {
        if i >= self.group.rank() {
            return Err(generator_error(i, self.group.rank()));
        }
        Ok(SparseMatrix::diagonal(&self.weights.iter().map(|w| w[i]).collect::<Vec<_>>()))
    }

    /// The matrix of the root vector of `alpha` (root coordinates): `e_α`
    /// for a positive root, `f_{-α}` for a negative one, in the Chevalley
    /// basis described in [`crate::chevalley`].
    pub fn root_vector(&self, alpha: &[Entry]) -> Result<SparseMatrix> {
        self.group.check_root(alpha)?;
        let positive = self.group.is_positive_root(alpha);
        let a: Vec<Entry> = if positive { alpha.to_vec() } else { alpha.iter().map(|&x| -x).collect() };
        let k = self.roots.positive_index(&a).expect("a positive root");
        let (e, f) = self.roots.root_vector(k, &self.e, &self.f)?;
        Ok(if positive { e } else { f })
    }

    /// How basis vector `v` was built, if it is `f_i^(k)` of an earlier
    /// basis vector (`None` for the highest weight vector and for vectors of
    /// a Hermite normal form basis).
    pub fn provenance(&self, v: usize) -> Option<Provenance> {
        self.provenance[v]
    }

    /// The verifications made after the construction.
    pub fn checks(&self) -> &[Check] {
        &self.checks
    }

    /// Whether all verifications passed.
    pub fn verified(&self) -> bool {
        self.checks.iter().all(|c| c.passed)
    }
}

/// Two representations are equal when they have the same group and highest
/// weight (the construction is deterministic).
impl PartialEq for Representation {
    fn eq(&self, other: &Self) -> bool {
        self.group == other.group && self.highest_weight == other.highest_weight
    }
}

impl std::fmt::Debug for Representation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Representation({}, {}, dim {})", self.group, crate::matrix::vec_to_string(&self.highest_weight), self.dim())
    }
}

fn generator_error(i: usize, n: usize) -> crate::LieError {
    crate::LieError::InvalidArgument(format!("Generator index {} out of range 1..{}.", i + 1, n))
}

/// Construction state.
struct Builder<'a> {
    g: &'a Group,
    lambda: Vec<Entry>,
    s: usize,
    /// Simple roots in weight coordinates (rows of the Cartan matrix).
    simple: Vec<Vec<Entry>>,
    spaces: Vec<Space>,
    index: HashMap<Vec<Entry>, usize>,
    /// `e_j` from space `u` to the space of weight `μ_u + α_j`.
    eb: HashMap<(usize, usize), Matrix>,
    /// `f_i` from space `u` to the space of weight `μ_u - α_i`.
    fb: HashMap<(usize, usize), Matrix>,
    provenance: Vec<Option<Provenance>>,
}

/// A spanning vector `f_i^(k) b` of a weight space, with its images under
/// the `e_j`, concatenated.
struct Candidate {
    image: Vec<Integer>,
    provenance: Provenance,
}

impl<'a> Builder<'a> {
    fn new(g: &'a Group, lambda: &[Entry]) -> Result<Builder<'a>> {
        let s = g.ss_rank();
        let cartan = g.cartan();
        let simple: Vec<Vec<Entry>> = cartan.iter_rows().map(<[Entry]>::to_vec).collect();
        // All weights with their multiplicities (Freudenthal).
        let mut mult: HashMap<Vec<Entry>, usize> = HashMap::new();
        let dc = rep::dom_char(g, lambda)?;
        for (w, m) in dc.terms() {
            let m = m.to_entry()? as usize;
            for o in g.weyl_orbit(w)?.iter_rows() {
                mult.insert(o.to_vec(), m);
            }
        }
        // Weight spaces level by level, from the highest weight down.
        let mut spaces: Vec<Space> = Vec::new();
        let mut index: HashMap<Vec<Entry>, usize> = HashMap::new();
        let mut level = vec![lambda.to_vec()];
        let mut depth = 0;
        let mut offset = 0;
        while !level.is_empty() {
            level.sort_by(|a, b| b.cmp(a));
            level.dedup();
            let mut next = Vec::new();
            for w in &level {
                let dim = mult[w];
                index.insert(w.clone(), spaces.len());
                spaces.push(Space { weight: w.clone(), depth, offset, dim });
                offset += dim;
                for a in &simple {
                    let lower = entry::sub_vec(w, a)?;
                    if mult.contains_key(&lower) && !index.contains_key(&lower) {
                        next.push(lower);
                    }
                }
            }
            level = next;
            depth += 1;
        }
        if spaces.len() != mult.len() {
            return invalid("Internal error: the weights of the module are not connected to the highest weight.");
        }
        Ok(Builder {
            g,
            lambda: lambda.to_vec(),
            s,
            simple,
            provenance: vec![None; offset],
            spaces,
            index,
            eb: HashMap::new(),
            fb: HashMap::new(),
        })
    }

    /// The space of weight `μ_u + c·α_i`, if that is a weight.
    fn shift(&self, u: usize, i: usize, c: Entry) -> Option<usize> {
        let w: Vec<Entry> = self.spaces[u].weight.iter().zip(&self.simple[i]).map(|(&x, &a)| x + c * a).collect();
        self.index.get(&w).copied()
    }

    /// `f_i^(k) v` for `v` in space `u`: the target space and the vector, or
    /// `None` when the result is zero (some intermediate weight is missing).
    fn f_divided(&self, i: usize, k: u32, u: usize, v: &[Entry]) -> Result<Option<(usize, Vec<Entry>)>> {
        let (mut u, mut v) = (u, v.to_vec());
        for _ in 0..k {
            let Some(t) = self.shift(u, i, -1) else { return Ok(None) };
            v = self.fb[&(u, i)].mul_vec(&v)?;
            u = t;
        }
        let fact = (1..=k as Entry).product::<Entry>();
        if v.iter().any(|x| x % fact != 0) {
            return invalid("Internal error: a divided power left the integral lattice.");
        }
        Ok(Some((u, v.iter().map(|x| x / fact).collect())))
    }

    /// `e_j v` for `v` in space `u`.
    fn e_apply(&self, j: usize, u: usize, v: &[Entry]) -> Result<Option<(usize, Vec<Entry>)>> {
        let Some(t) = self.shift(u, j, 1) else { return Ok(None) };
        Ok(Some((t, self.eb[&(u, j)].mul_vec(v)?)))
    }

    fn build(mut self) -> Result<Representation> {
        for u in 1..self.spaces.len() {
            self.build_space(u)?;
        }
        self.finish()
    }

    /// Choose a basis of weight space `u` and record the `e_j` from it and
    /// the `f_i` into it.
    fn build_space(&mut self, u: usize) -> Result<()> {
        let mu = self.spaces[u].weight.clone();
        let dim = self.spaces[u].dim;
        // The spaces above, receiving the e_j: (j, space, offset in images).
        let mut above = Vec::new();
        let mut width = 0;
        for j in 0..self.s {
            if let Some(t) = self.shift(u, j, 1) {
                above.push((j, t, width));
                width += self.spaces[t].dim;
            }
        }
        if above.is_empty() {
            return invalid("Internal error: a weight other than the highest has nothing above it.");
        }
        // Spanning vectors f_i^(k) b, by decreasing k (divided powers of high
        // order tend to give a basis of the lattice directly).
        let mut cands: Vec<Candidate> = Vec::new();
        let mut sources = Vec::new();
        for i in 0..self.s {
            let mut k = 1;
            while let Some(src) = self.shift(u, i, k) {
                sources.push((k as u32, i, src));
                k += 1;
            }
        }
        sources.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        for &(k, i, src) in &sources {
            for t in 0..self.spaces[src].dim {
                let mut b = vec![0; self.spaces[src].dim];
                b[t] = 1;
                let image = self.image_of(&above, width, &mu, i, k, src, &b)?;
                let provenance = Provenance { generator: i, power: k, from: self.spaces[src].offset + t };
                cands.push(Candidate { image, provenance });
            }
        }
        // Basis: independent spanning vectors, if they span the lattice.
        // Independence is found modulo a prime first (fast), over Q if that
        // misses some.
        let mut chosen = Vec::new();
        let mut modular = ModRowSpace::new();
        for (c, cand) in cands.iter().enumerate() {
            if modular.rank() == dim {
                break;
            }
            if modular.try_add(&cand.image) {
                chosen.push(c);
            }
        }
        if chosen.len() != dim {
            let mut space = RowSpace::new(width);
            chosen.clear();
            for (c, cand) in cands.iter().enumerate() {
                if space.rank() == dim {
                    break;
                }
                if space.try_add(&cand.image) {
                    chosen.push(c);
                }
            }
        }
        if chosen.len() != dim {
            return invalid(format!(
                "Internal error: found {} independent vectors of weight {:?}, but its multiplicity is {}.",
                chosen.len(),
                mu,
                dim
            ));
        }
        let chosen_images: Vec<Vec<Integer>> = chosen.iter().map(|&c| cands[c].image.clone()).collect();
        let mut coords = Coordinates::new(&chosen_images).expect("independent vectors");
        let spans_lattice = cands.iter().all(|c| coords.integer_coords(&c.image).is_some());
        let basis: Vec<Vec<Integer>> = if spans_lattice {
            for (t, &c) in chosen.iter().enumerate() {
                self.provenance[self.spaces[u].offset + t] = Some(cands[c].provenance);
            }
            chosen_images
        } else {
            let b = lattice_basis(&cands.iter().map(|c| c.image.clone()).collect::<Vec<_>>());
            if b.len() != dim {
                return invalid("Internal error: the lattice of the weight space has the wrong rank.");
            }
            coords = Coordinates::new(&b).expect("a lattice basis is independent");
            b
        };
        // e_j on the basis: the segments of the images.
        for &(j, t, off) in &above {
            let rows = self.spaces[t].dim;
            let mut m = Matrix::zero(rows, dim);
            for (col, img) in basis.iter().enumerate() {
                for r in 0..rows {
                    m.set(r, col, img[off + r].to_entry()?);
                }
            }
            self.eb.insert((u, j), m);
        }
        // f_i from the spaces just above: coordinates of f_i b in the basis.
        for &(j, t, _) in &above {
            let src_dim = self.spaces[t].dim;
            let mut m = Matrix::zero(dim, src_dim);
            for col in 0..src_dim {
                let mut b = vec![0; src_dim];
                b[col] = 1;
                let image = self.image_of(&above, width, &mu, j, 1, t, &b)?;
                let x = coords.integer_coords(&image).ok_or_else(|| {
                    crate::LieError::InvalidArgument("Internal error: f_i left the integral lattice.".into())
                })?;
                for (r, v) in x.iter().enumerate() {
                    m.set(r, col, v.to_entry()?);
                }
            }
            self.fb.insert((t, j), m);
        }
        Ok(())
    }

    /// The images `e_j (f_i^(k) b)` of a spanning vector of weight `mu`,
    /// with `b` in space `src` (of weight `mu + k·α_i`), concatenated over
    /// the spaces `above`.
    #[allow(clippy::too_many_arguments)]
    fn image_of(&self, above: &[(usize, usize, usize)], width: usize, mu: &[Entry], i: usize, k: u32, src: usize, b: &[Entry]) -> Result<Vec<Integer>> {
        let mut image = vec![0 as Entry; width];
        for &(j, t, off) in above {
            let mut add = |res: Option<(usize, Vec<Entry>)>, c: Entry| -> Result<()> {
                if let Some((space, v)) = res {
                    debug_assert_eq!(space, t);
                    for (r, x) in v.iter().enumerate() {
                        image[off + r] = entry::add(image[off + r], entry::mul(c, *x)?)?;
                    }
                }
                Ok(())
            };
            // f_i^(k) e_j b
            if let Some((s1, v1)) = self.e_apply(j, src, b)? {
                add(self.f_divided(i, k, s1, &v1)?, 1)?;
            }
            // + (μ_i + k + 1) f_i^(k-1) b   when j = i
            if j == i {
                add(self.f_divided(i, k - 1, src, b)?, mu[i] + k as Entry + 1)?;
            }
        }
        Ok(image.into_iter().map(Integer::from).collect())
    }

    /// Assemble the global matrices and run the checks.
    fn finish(self) -> Result<Representation> {
        let n: usize = self.spaces.iter().map(|s| s.dim).sum();
        let mut weights = Vec::with_capacity(n);
        for sp in &self.spaces {
            for _ in 0..sp.dim {
                weights.push(sp.weight.clone());
            }
        }
        // `sign` is +1 for raising blocks (e_i), -1 for lowering ones (f_i).
        let assemble = |blocks: &HashMap<(usize, usize), Matrix>, i: usize, sign: Entry| -> Result<SparseMatrix> {
            let mut triples = Vec::new();
            for (&(u, j), m) in blocks {
                if j != i {
                    continue;
                }
                let tw: Vec<Entry> = self.spaces[u].weight.iter().zip(&self.simple[i]).map(|(&x, &a)| x + sign * a).collect();
                let t = self.index[&tw];
                for r in 0..m.rows() {
                    for c in 0..m.cols() {
                        let x = m.get(r, c);
                        if x != 0 {
                            triples.push((self.spaces[t].offset + r, self.spaces[u].offset + c, x));
                        }
                    }
                }
            }
            SparseMatrix::from_triples(n, n, triples)
        };
        let e = (0..self.s).map(|i| assemble(&self.eb, i, 1)).collect::<Result<Vec<_>>>()?;
        let f = (0..self.s).map(|i| assemble(&self.fb, i, -1)).collect::<Result<Vec<_>>>()?;
        let roots = RootSystem::new(self.g)?;
        let mut rep = Representation {
            group: self.g.clone(),
            highest_weight: self.lambda.clone(),
            roots,
            spaces: self.spaces,
            weights,
            e,
            f,
            provenance: self.provenance,
            checks: Vec::new(),
        };
        rep.checks = run_checks(&rep)?;
        Ok(rep)
    }
}

/// Verify the defining relations, the Serre relations, the traces, the
/// dimension and the Casimir eigenvalue.
fn run_checks(rep: &Representation) -> Result<Vec<Check>> {
    let g = &rep.group;
    let s = g.ss_rank();
    let n = rep.dim();
    let cartan = g.cartan();
    let mut checks = Vec::new();
    let mut check = |name: &str, passed: bool| checks.push(Check { name: name.to_string(), passed });

    // Dimension (Weyl's formula) and multiplicities (used in the construction).
    check("dimension equals Weyl's formula", Integer::from(n) == rep::dim(g, &rep.highest_weight)?);
    check("weight multiplicities equal Freudenthal's", true);
    check("all matrices are integral", true);

    let h: Vec<SparseMatrix> = (0..s).map(|i| rep.h(i)).collect::<Result<_>>()?;
    let mut ok = true;
    for i in 0..s {
        for j in 0..s {
            let c = rep.e[i].commutator(&rep.f[j])?;
            ok &= if i == j { c == h[i] } else { c.is_zero() };
        }
    }
    check("[e_i, f_j] = δ_ij h_i", ok);

    let mut ok = true;
    for i in 0..s {
        for j in 0..s {
            let a = cartan.get(j, i); // <α_j, α_i^∨>
            ok &= h[i].commutator(&rep.e[j])? == rep.e[j].scale(a)?;
            ok &= h[i].commutator(&rep.f[j])? == rep.f[j].scale(-a)?;
        }
    }
    check("[h_i, e_j] = a_ji e_j and [h_i, f_j] = -a_ji f_j", ok);

    let mut ok = true;
    for i in 0..s {
        for j in 0..s {
            if i == j {
                continue;
            }
            let times = 1 - cartan.get(j, i);
            let (mut x, mut y) = (rep.e[j].clone(), rep.f[j].clone());
            for _ in 0..times {
                x = rep.e[i].commutator(&x)?;
                y = rep.f[i].commutator(&y)?;
            }
            ok &= x.is_zero() && y.is_zero();
        }
    }
    check("Serre relations", ok);

    let mut ok = true;
    for hi in &h {
        ok &= hi.trace()? == 0;
    }
    check("the h_i have trace 0", ok);

    if rep.dim() <= CASIMIR_FULL_DIM {
        check("the Casimir acts as the scalar (λ, λ+2ρ)", casimir_is_scalar(rep, None)?);
    } else {
        // Large modules: apply the Casimir to two fixed pseudo-random
        // vectors instead of computing its whole matrix.
        let n = rep.dim();
        let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
        let mut random = || {
            (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                    ((seed >> 33) % 2001) as Entry - 1000
                })
                .collect::<Vec<_>>()
        };
        let vectors = [random(), random()];
        check("the Casimir acts as the scalar (λ, λ+2ρ) (on random vectors)", casimir_is_scalar(rep, Some(&vectors))?);
    }
    Ok(checks)
}

/// Up to this dimension the whole matrix of the Casimir is computed.
const CASIMIR_FULL_DIM: usize = 5000;

/// Whether `Σ_k h_k h^k + Σ_{α>0} n_α (e_α f_α + f_α e_α)` (`n_α` the norm
/// of `α`, so short roots have `(α,α) = 2`) is `(λ, λ+2ρ)` times the
/// identity. Computed in integers, multiplied by `det Cartan`. With
/// `vectors`, only its action on those vectors is compared.
fn casimir_is_scalar(rep: &Representation, vectors: Option<&[Vec<Entry>]>) -> Result<bool> {
    let g = &rep.group;
    let s = g.ss_rank();
    if s == 0 {
        return Ok(true);
    }
    let n = rep.dim();
    let d = g.det_cartan()?;
    let inv = g.inverse_cartan()?; // det · C^{-1}, r × s
    let norms = g.simple_root_norms();
    // d·(μ, ν) for weights μ, ν: Σ_j μ_j n_j (d·ν C^{-1})_j
    let form = |mu: &[Entry], nu: &[Entry]| -> Result<Entry> {
        let x = inv.vec_mul(nu)?;
        (0..s).try_fold(0, |a, j| entry::add(a, entry::mul(entry::mul(mu[j], norms[j])?, x[j])?))
    };
    // d·(λ, 2ρ) with 2ρ in root coordinates.
    let mut two_rho = vec![0; s];
    for r in rep.roots.positive_roots() {
        entry::add_to(&mut two_rho, r)?;
    }
    let lambda = &rep.highest_weight;
    let lambda_2rho = (0..s).try_fold(0, |a, j| entry::add(a, entry::mul(entry::mul(lambda[j], norms[j])?, two_rho[j])?))?;
    let target = entry::add(form(lambda, lambda)?, entry::mul(d, lambda_2rho)?)?;
    if let Some(vectors) = vectors {
        // (Σ_α n_α (e_α f_α + f_α e_α)) x for each x
        let mut sums: Vec<Vec<Entry>> = vectors.iter().map(|_| vec![0; n]).collect();
        rep.roots.for_each_root_vector(&rep.e, &rep.f, |k, e, f| {
            for (x, sum) in vectors.iter().zip(sums.iter_mut()) {
                let mut t = e.mul_vec(&f.mul_vec(x)?)?;
                entry::add_to(&mut t, &f.mul_vec(&e.mul_vec(x)?)?)?;
                entry::add_scaled_to(sum, rep.roots.norm(k), &t)?;
            }
            Ok(())
        })?;
        for (x, sum) in vectors.iter().zip(&sums) {
            for (v, w) in rep.weights.iter().enumerate() {
                // d·(S x)_v + d·(μ,μ) x_v must equal d·(λ, λ+2ρ) x_v
                let lhs = entry::add(entry::mul(d, sum[v])?, entry::mul(form(w, w)?, x[v])?)?;
                if lhs != entry::mul(target, x[v])? {
                    return Ok(false);
                }
            }
        }
        return Ok(true);
    }
    // Σ_α n_α (e_α f_α + f_α e_α)
    let mut sum = SparseMatrix::zero(n, n);
    rep.roots.for_each_root_vector(&rep.e, &rep.f, |k, e, f| {
        let t = e.mul(f)?.add(&f.mul(e)?)?.scale(rep.roots.norm(k))?;
        sum = sum.add(&t)?;
        Ok(())
    })?;
    let Some(diag) = sum.as_diagonal() else { return Ok(false) };
    for (v, w) in rep.weights.iter().enumerate() {
        // d·S_vv + d·(μ,μ) must equal d·(λ, λ+2ρ)
        if entry::add(entry::mul(d, diag[v])?, form(w, w)?)? != target {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rep(g: &str, lambda: &[Entry]) -> Representation {
        let g: Group = g.parse().unwrap();
        Representation::new(&g, lambda).unwrap()
    }

    fn assert_verified(r: &Representation) {
        for c in r.checks() {
            assert!(c.passed, "check failed for {} {:?}: {}", r.group(), r.highest_weight(), c.name);
        }
    }

    #[test]
    fn sl2_matches_the_explicit_formulas() {
        // V(n): h v_k = (n-2k) v_k, f v_k = (k+1) v_{k+1}, e v_k = (n-k+1) v_{k-1}
        for n in 0..=6 {
            let r = rep("A1", &[n]);
            assert_eq!(r.dim(), n as usize + 1);
            assert_verified(&r);
            let (e, f) = (r.e(0).unwrap(), r.f(0).unwrap());
            for k in 0..=n as usize {
                assert_eq!(r.weights()[k], vec![n - 2 * k as Entry]);
                if k < n as usize {
                    assert_eq!(f.get(k + 1, k), k as Entry + 1);
                }
                if k > 0 {
                    assert_eq!(e.get(k - 1, k), n - k as Entry + 1);
                }
            }
            assert_eq!(e.nnz() + f.nnz(), 2 * n as usize);
        }
    }

    #[test]
    fn standard_representation_of_sl3() {
        let r = rep("A2", &[1, 0]);
        assert_verified(&r);
        assert_eq!(r.weights(), &[vec![1, 0], vec![-1, 1], vec![0, -1]]);
        // e_1 = E_12, e_2 = E_23 up to sign; entries ±1.
        assert_eq!(r.e(0).unwrap().nnz(), 1);
        assert_eq!(r.e(0).unwrap().get(0, 1).abs(), 1);
        assert_eq!(r.e(1).unwrap().get(1, 2).abs(), 1);
    }

    #[test]
    fn adjoint_of_a2_has_multiplicity_two() {
        let r = rep("A2", &[1, 1]);
        assert_verified(&r);
        assert_eq!(r.dim(), 8);
        let zero: Vec<&WeightSpace> = r.weight_spaces().iter().filter(|s| s.weight.iter().all(|&x| x == 0)).collect();
        assert_eq!(zero.len(), 1);
        assert_eq!((zero[0].dim, zero[0].depth, zero[0].offset), (2, 2, 3));
        // Every basis vector comes from a divided power of an earlier one.
        assert!(r.provenance(0).is_none());
        assert!((1..8).all(|v| r.provenance(v).is_some()));
    }

    #[test]
    fn small_representations_of_all_simple_types() {
        let cases: &[(&str, &[Entry])] = &[
            ("A3", &[1, 0, 1]),
            ("A3", &[0, 2, 0]),
            ("B2", &[1, 0]),
            ("B2", &[0, 1]),
            ("B2", &[1, 1]),
            ("B3", &[0, 0, 1]),
            ("C3", &[1, 0, 0]),
            ("C3", &[0, 1, 0]),
            ("D4", &[0, 1, 0, 0]),
            ("D4", &[1, 0, 0, 1]),
            ("G2", &[1, 0]),
            ("G2", &[0, 1]),
            ("G2", &[2, 0]),
            ("F4", &[0, 0, 0, 1]),
        ];
        for (g, l) in cases {
            let r = rep(g, l);
            assert_verified(&r);
        }
    }

    #[test]
    fn root_vectors_form_a_chevalley_basis() {
        for (g, l) in [("A3", vec![0, 1, 0]), ("B2", vec![1, 1]), ("C3", vec![1, 0, 0]), ("G2", vec![1, 0]), ("D4", vec![1, 0, 0, 0])] {
            let r = rep(g, &l);
            let norms = r.group().simple_root_norms();
            let weights = r.weights().to_vec();
            r.roots
                .check_chevalley_basis(&r.e, &r.f, &norms, |c| {
                    Ok(SparseMatrix::diagonal(&weights.iter().map(|w| (0..c.len()).map(|i| c[i] * w[i]).sum()).collect::<Vec<_>>()))
                })
                .unwrap();
        }
    }

    #[test]
    fn semisimple_and_reductive_groups() {
        let r = rep("A1A2", &[1, 1, 0]);
        assert_eq!(r.dim(), 6);
        assert_verified(&r);
        let r = rep("A1T1", &[2, 5]);
        assert_eq!(r.dim(), 3);
        assert_verified(&r);
        assert_eq!(r.h(1).unwrap().as_diagonal(), Some(vec![5, 5, 5]));
        let r = rep("T2", &[1, -3]);
        assert_eq!(r.dim(), 1);
        assert_verified(&r);
        let r = rep("E6", &[0, 0, 0, 0, 0, 0]);
        assert_eq!(r.dim(), 1);
        assert_verified(&r);
    }

    #[test]
    fn root_vector_lookup() {
        let r = rep("A2", &[1, 0]);
        let e12 = r.root_vector(&[1, 1]).unwrap();
        assert_eq!(e12.nnz(), 1);
        assert_eq!(e12.get(0, 2).abs(), 1);
        let f12 = r.root_vector(&[-1, -1]).unwrap();
        assert_eq!(f12.get(2, 0).abs(), 1);
        assert!(r.root_vector(&[1, -1]).is_err());
        assert!(r.e(2).is_err());
    }

    #[test]
    fn casimir_on_vectors_agrees() {
        let r = rep("B3", &[1, 0, 1]);
        let n = r.dim();
        let x: Vec<Entry> = (0..n as Entry).map(|i| (i * 7919) % 201 - 100).collect();
        assert!(casimir_is_scalar(&r, None).unwrap());
        assert!(casimir_is_scalar(&r, Some(std::slice::from_ref(&x))).unwrap());
        // A broken module is detected by both.
        let mut bad = r.clone();
        bad.e[0] = bad.e[0].scale(2).unwrap();
        assert!(!casimir_is_scalar(&bad, None).unwrap());
        assert!(!casimir_is_scalar(&bad, Some(&[x])).unwrap());
    }

    #[test]
    fn rejects_bad_input() {
        let g: Group = "A2".parse().unwrap();
        assert!(Representation::new(&g, &[1]).is_err());
        assert!(Representation::new(&g, &[-1, 0]).is_err());
    }

    #[test]
    fn exceptional_minuscule_and_adjoint() {
        let r = rep("E6", &[1, 0, 0, 0, 0, 0]);
        assert_eq!(r.dim(), 27);
        assert_verified(&r);
        let r = rep("E7", &[0, 0, 0, 0, 0, 0, 1]);
        assert_eq!(r.dim(), 56);
        assert_verified(&r);
    }

    /// E8: the adjoint and the 3875-dimensional module (slow in debug builds:
    /// `cargo test --release -- --ignored`).
    #[test]
    #[ignore]
    fn e8() {
        let t = std::time::Instant::now();
        let r = rep("E8", &[0, 0, 0, 0, 0, 0, 0, 1]);
        assert_eq!(r.dim(), 248);
        assert_verified(&r);
        eprintln!("E8 248: {:?}", t.elapsed());
        let t = std::time::Instant::now();
        let r = rep("E8", &[1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(r.dim(), 3875);
        assert_verified(&r);
        eprintln!("E8 3875: {:?}", t.elapsed());
    }

    /// Larger cases and the full Chevalley basis check for E8
    /// (`cargo test --release -- --ignored`).
    #[test]
    #[ignore]
    fn large() {
        let r = rep("E8", &[0, 0, 0, 0, 0, 0, 0, 1]);
        let t = std::time::Instant::now();
        let weights = r.weights().to_vec();
        r.roots
            .check_chevalley_basis(&r.e, &r.f, &r.group().simple_root_norms(), |c| {
                Ok(SparseMatrix::diagonal(&weights.iter().map(|w| (0..c.len()).map(|i| c[i] * w[i]).sum()).collect::<Vec<_>>()))
            })
            .unwrap();
        eprintln!("E8 Chevalley basis check: {:?}", t.elapsed());
        for (g, l) in [("E8", vec![0, 0, 0, 0, 0, 0, 0, 2]), ("E8", vec![0, 0, 0, 0, 0, 0, 1, 0]), ("F4", vec![1, 0, 0, 1]), ("A4", vec![2, 1, 1, 2]), ("G2", vec![3, 3]), ("C4", vec![1, 0, 0, 1]), ("B3", vec![1, 1, 1])] {
            let t = std::time::Instant::now();
            let r = rep(g, &l);
            assert_verified(&r);
            let hnf = (0..r.dim()).filter(|&v| v > 0 && r.provenance(v).is_none()).count();
            eprintln!("{g} {l:?}: dim {} in {:?}, {hnf} basis vectors from a Hermite basis", r.dim(), t.elapsed());
        }
    }
}
