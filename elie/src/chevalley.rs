//! Chevalley bases: the root vectors `e_α`, `f_α` of a semisimple Lie
//! algebra, built from the Chevalley generators `e_i`, `f_i` of any
//! representation.
//!
//! For a positive root `α` that is not simple, write `α = α_i + β` with the
//! smallest possible `i` (so `β` is a positive root) and set
//!
//! ```text
//! e_α = [e_i, e_β] / (p+1),     f_α = -[f_i, f_β] / (p+1),
//! ```
//!
//! where `p` is the largest integer with `β - p·α_i` a root. This gives a
//! Chevalley basis: `f_α = -ω(e_α)` for the Chevalley involution `ω`,
//! `[e_α, f_α] = h_α` (the coroot), and `[x_α, x_β] = ±(p+1)·x_{α+β}` for all
//! roots `α`, `β` with `α+β` a root. The signs depend on the choice of the
//! decompositions above, which is fixed (smallest `i`).

use crate::entry;
use crate::error::{invalid, Result};
use crate::group::Group;
use crate::sparse::SparseMatrix;
use crate::Entry;
use std::collections::HashMap;

/// The positive roots of a group, with the data needed to build root
/// vectors.
#[derive(Clone, Debug)]
pub struct RootSystem {
    s: usize,
    positive: Vec<Vec<Entry>>,
    index: HashMap<Vec<Entry>, usize>,
    norms: Vec<Entry>,
    heights: Vec<usize>,
    /// For a non-simple positive root: `(i, index of β, p)` with
    /// `α = α_i + β`.
    steps: Vec<Option<(usize, usize, Entry)>>,
}

impl RootSystem {
    /// The positive roots of `g` (root coordinates, LiE's `pos_roots`
    /// order: by component, then by height).
    pub fn new(g: &Group) -> Result<RootSystem> {
        let s = g.ss_rank();
        let pr = g.positive_roots();
        let positive: Vec<Vec<Entry>> = pr.iter_rows().map(<[Entry]>::to_vec).collect();
        let index: HashMap<Vec<Entry>, usize> = positive.iter().enumerate().map(|(k, a)| (a.clone(), k)).collect();
        let norms = positive.iter().map(|a| g.root_norm(a)).collect::<Result<Vec<_>>>()?;
        let heights = positive.iter().map(|a| a.iter().sum::<Entry>() as usize).collect();
        let mut sys = RootSystem { s, positive, index, norms, heights, steps: Vec::new() };
        let mut steps = Vec::with_capacity(sys.positive.len());
        for a in &sys.positive {
            if sys.heights[sys.index[a]] == 1 {
                steps.push(None);
                continue;
            }
            let (i, b) = (0..s)
                .find_map(|i| {
                    let mut b = a.clone();
                    b[i] -= 1;
                    sys.index.get(&b).map(|&k| (i, k))
                })
                .expect("a non-simple positive root is a simple root plus a positive root");
            let mut p = 0;
            let mut c = sys.positive[b].clone();
            loop {
                c[i] -= 1;
                if !sys.is_root(&c) {
                    break;
                }
                p += 1;
            }
            steps.push(Some((i, b, p)));
        }
        sys.steps = steps;
        Ok(sys)
    }

    /// The semisimple rank.
    pub fn ss_rank(&self) -> usize {
        self.s
    }

    /// The positive roots, in root coordinates.
    pub fn positive_roots(&self) -> &[Vec<Entry>] {
        &self.positive
    }

    /// The index of a positive root.
    pub fn positive_index(&self, alpha: &[Entry]) -> Option<usize> {
        self.index.get(alpha).copied()
    }

    /// Whether `alpha` (root coordinates) is a root, positive or negative.
    pub fn is_root(&self, alpha: &[Entry]) -> bool {
        if self.index.contains_key(alpha) {
            return true;
        }
        let neg: Vec<Entry> = alpha.iter().map(|&x| -x).collect();
        self.index.contains_key(&neg)
    }

    /// The norm of the positive root with index `k` (short roots: 1).
    pub fn norm(&self, k: usize) -> Entry {
        self.norms[k]
    }

    /// The height of the positive root with index `k`.
    pub fn height(&self, k: usize) -> usize {
        self.heights[k]
    }

    /// The coroot `α^∨ = Σ c_i α_i^∨` of the positive root with index `k`:
    /// the coefficients `c_i`, so that `<μ, α^∨> = Σ c_i μ_i` for a weight
    /// `μ` in fundamental-weight coordinates.
    pub fn coroot(&self, k: usize, simple_norms: &[Entry]) -> Vec<Entry> {
        let a = &self.positive[k];
        (0..self.s).map(|i| a[i] * simple_norms[i] / self.norms[k]).collect()
    }

    /// The largest `p` with `beta - p·alpha` a root (`alpha`, `beta` roots).
    pub fn string_below(&self, alpha: &[Entry], beta: &[Entry]) -> Entry {
        let mut p = 0;
        let mut c = beta.to_vec();
        loop {
            for (x, y) in c.iter_mut().zip(alpha) {
                *x -= y;
            }
            if !self.is_root(&c) {
                return p;
            }
            p += 1;
        }
    }

    /// The root vectors `(e_α, f_α)` of the positive root with index `k`,
    /// from the Chevalley generators of a representation.
    pub fn root_vector(&self, k: usize, e: &[SparseMatrix], f: &[SparseMatrix]) -> Result<(SparseMatrix, SparseMatrix)> {
        if e.len() != self.s || f.len() != self.s {
            return invalid("Wrong number of Chevalley generators.");
        }
        // Follow the decompositions down to a simple root, then build up.
        let mut chain = Vec::new();
        let mut cur = k;
        while let Some((i, b, p)) = self.steps[cur] {
            chain.push((i, p));
            cur = b;
        }
        let simple = self.positive[cur].iter().position(|&x| x == 1).unwrap();
        let (mut ea, mut fa) = (e[simple].clone(), f[simple].clone());
        for &(i, p) in chain.iter().rev() {
            ea = e[i].commutator(&ea)?.div_exact(p + 1)?;
            fa = f[i].commutator(&fa)?.div_exact(-(p + 1))?;
        }
        Ok((ea, fa))
    }

    /// All root vectors, in the order of [`RootSystem::positive_roots`].
    pub fn root_vectors(&self, e: &[SparseMatrix], f: &[SparseMatrix]) -> Result<(Vec<SparseMatrix>, Vec<SparseMatrix>)> {
        let n = self.positive.len();
        let mut es: Vec<Option<SparseMatrix>> = vec![None; n];
        let mut fs: Vec<Option<SparseMatrix>> = vec![None; n];
        // Positive roots are sorted by height within each component, so
        // every β comes before α = α_i + β.
        for k in 0..n {
            match self.steps[k] {
                None => {
                    let i = self.positive[k].iter().position(|&x| x == 1).unwrap();
                    es[k] = Some(e[i].clone());
                    fs[k] = Some(f[i].clone());
                }
                Some((i, b, p)) => {
                    let (eb, fb) = (es[b].as_ref().unwrap(), fs[b].as_ref().unwrap());
                    es[k] = Some(e[i].commutator(eb)?.div_exact(p + 1)?);
                    fs[k] = Some(f[i].commutator(fb)?.div_exact(-(p + 1))?);
                }
            }
        }
        Ok((es.into_iter().map(Option::unwrap).collect(), fs.into_iter().map(Option::unwrap).collect()))
    }

    /// Call `visit(k, e_α, f_α)` for every positive root, keeping in memory
    /// only the root vectors still needed to build later ones.
    pub fn for_each_root_vector(
        &self,
        e: &[SparseMatrix],
        f: &[SparseMatrix],
        mut visit: impl FnMut(usize, &SparseMatrix, &SparseMatrix) -> Result<()>,
    ) -> Result<()> {
        let n = self.positive.len();
        let mut last_use: Vec<Option<usize>> = vec![None; n];
        for k in 0..n {
            if let Some((_, b, _)) = self.steps[k] {
                last_use[b] = Some(k);
            }
        }
        let mut store: Vec<Option<(SparseMatrix, SparseMatrix)>> = vec![None; n];
        for k in 0..n {
            let (ek, fk) = match self.steps[k] {
                None => {
                    let i = self.positive[k].iter().position(|&x| x == 1).unwrap();
                    (e[i].clone(), f[i].clone())
                }
                Some((i, b, p)) => {
                    let (eb, fb) = store[b].as_ref().expect("root vector kept until its last use");
                    let pair = (e[i].commutator(eb)?.div_exact(p + 1)?, f[i].commutator(fb)?.div_exact(-(p + 1))?);
                    if last_use[b] == Some(k) {
                        store[b] = None;
                    }
                    pair
                }
            };
            visit(k, &ek, &fk)?;
            if last_use[k].is_some() {
                store[k] = Some((ek, fk));
            }
        }
        Ok(())
    }

    /// Check that the root vectors form a Chevalley basis together with the
    /// coroots: `[e_α, f_α] = h_α` and `[x_α, x_β] = ±(p+1)·x_{α+β}` for all
    /// roots `α ≠ -β` (and `0` when `α+β` is not a root). `coroot_matrix`
    /// gives the matrix of `h_α` from the coroot coefficients.
    pub fn check_chevalley_basis(
        &self,
        e: &[SparseMatrix],
        f: &[SparseMatrix],
        simple_norms: &[Entry],
        coroot_matrix: impl Fn(&[Entry]) -> Result<SparseMatrix>,
    ) -> Result<()> {
        let (es, fs) = self.root_vectors(e, f)?;
        let n = self.positive.len();
        // x(k, sign) is e_α (sign +1) or f_α (sign -1) for the k-th root.
        let x = |k: usize, sign: Entry| if sign > 0 { &es[k] } else { &fs[k] };
        let root = |k: usize, sign: Entry| -> Vec<Entry> { self.positive[k].iter().map(|&a| a * sign).collect() };
        for k in 0..n {
            let h = coroot_matrix(&self.coroot(k, simple_norms))?;
            if es[k].commutator(&fs[k])? != h {
                return invalid(format!("[e_a, f_a] is not the coroot for a = {:?}.", self.positive[k]));
            }
        }
        for k in 0..n {
            for sk in [1, -1] {
                for l in 0..n {
                    for sl in [1, -1] {
                        if k == l && sk != sl {
                            continue;
                        }
                        let (a, b) = (root(k, sk), root(l, sl));
                        let sum = entry::add_vec(&a, &b)?;
                        let c = x(k, sk).commutator(x(l, sl))?;
                        if !self.is_root(&sum) {
                            if !c.is_zero() {
                                return invalid(format!("[x_a, x_b] is not zero for a = {a:?}, b = {b:?}."));
                            }
                            continue;
                        }
                        let target = if sum.iter().any(|&t| t > 0) { x(self.index[&sum], 1) } else { x(self.index[&sum.iter().map(|&t| -t).collect::<Vec<_>>()], -1) };
                        let p = self.string_below(&a, &b);
                        let ok = c == target.scale(p + 1)? || c == target.scale(-(p + 1))?;
                        if !ok {
                            return invalid(format!("[x_a, x_b] is not ±{}·x_(a+b) for a = {a:?}, b = {b:?}.", p + 1));
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The standard representation of sl(n+1) (type A_n): e_i = E_{i,i+1}.
    fn sl_standard(n: usize) -> (Vec<SparseMatrix>, Vec<SparseMatrix>) {
        let e = (0..n).map(|i| SparseMatrix::from_triples(n + 1, n + 1, [(i, i + 1, 1)]).unwrap()).collect();
        let f = (0..n).map(|i| SparseMatrix::from_triples(n + 1, n + 1, [(i + 1, i, 1)]).unwrap()).collect();
        (e, f)
    }

    /// h_i = E_ii - E_{i+1,i+1}; a coroot Σ c_i h_i.
    fn sl_coroot(n: usize, c: &[Entry]) -> Result<SparseMatrix> {
        let mut d = vec![0; n + 1];
        for i in 0..n {
            d[i] += c[i];
            d[i + 1] -= c[i];
        }
        Ok(SparseMatrix::diagonal(&d))
    }

    #[test]
    fn root_data() {
        let g: Group = "B3".parse().unwrap();
        let sys = RootSystem::new(&g).unwrap();
        assert_eq!(sys.positive_roots().len(), 9);
        assert!(sys.is_root(&[-1, -1, 0]));
        assert!(!sys.is_root(&[1, 0, 1]));
        // The highest root of B3 is [1,2,2], of height 5.
        let k = sys.positive_index(&[1, 2, 2]).unwrap();
        assert_eq!(sys.height(k), 5);
        // α_1 string through α_2 + 2α_3 (= [0,1,2]): [1,1,2] is a root, [-1,1,2] is not.
        assert_eq!(sys.string_below(&[1, 0, 0], &[1, 1, 2]), 1);
    }

    #[test]
    fn sl_root_vectors_are_elementary_matrices() {
        for n in 1..=5 {
            let g: Group = format!("A{n}").parse().unwrap();
            let sys = RootSystem::new(&g).unwrap();
            let (e, f) = sl_standard(n);
            let (es, fs) = sys.root_vectors(&e, &f).unwrap();
            for (k, a) in sys.positive_roots().iter().enumerate() {
                // α = α_i + ... + α_{j-1}  ↦  ±E_{i,j} and ∓... E_{j,i}
                let i = a.iter().position(|&x| x == 1).unwrap();
                let j = i + a.iter().sum::<Entry>() as usize;
                assert_eq!(es[k].nnz(), 1);
                assert_eq!(es[k].get(i, j).abs(), 1);
                assert_eq!(fs[k].get(j, i).abs(), 1);
            }
            let norms = g.simple_root_norms();
            sys.check_chevalley_basis(&e, &f, &norms, |c| sl_coroot(n, c)).unwrap();
        }
    }

    #[test]
    fn single_root_vector_matches_all() {
        let g: Group = "A4".parse().unwrap();
        let sys = RootSystem::new(&g).unwrap();
        let (e, f) = sl_standard(4);
        let (es, fs) = sys.root_vectors(&e, &f).unwrap();
        for k in 0..es.len() {
            let (a, b) = sys.root_vector(k, &e, &f).unwrap();
            assert_eq!((a, b), (es[k].clone(), fs[k].clone()));
        }
    }

    #[test]
    fn detects_wrong_generators() {
        let g: Group = "A2".parse().unwrap();
        let sys = RootSystem::new(&g).unwrap();
        let (e, mut f) = sl_standard(2);
        f[0] = f[0].scale(2).unwrap();
        assert!(sys.check_chevalley_basis(&e, &f, &g.simple_root_norms(), |c| sl_coroot(2, c)).is_err());
    }
}
