//! Reductive groups: products of simple groups and a central torus
//! (port of `box/grpdata.c`, `box/diagram.c` and the group built-ins of
//! `box/static3.c`).
//!
//! Coordinates:
//! * **Weights** have length [`Group::rank`] (semisimple rank + toral
//!   dimension), in the basis of fundamental weights, followed by the toral
//!   coordinates.
//! * **Roots** have length [`Group::ss_rank`], in the basis of simple roots.
//! * **Weyl words** are sequences of simple reflections numbered `1..=s` as
//!   in LiE; an entry `0` stands for the identity and is ignored.

mod classify;
mod diagram;
mod simple;

pub use classify::classify_cartan;
pub use simple::{LieType, SimpleData, SimpleGroup};

use crate::entry;
use crate::error::{check_len, invalid, LieError, Result};
use crate::integer::Integer;
use crate::matrix::Matrix;
use crate::ordering::Order;
use crate::poly::Poly;
use crate::Entry;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::str::FromStr;
use std::sync::Arc;

/// A connected reductive group, up to isogeny: simple components and the
/// dimension of the central torus. LiE writes e.g. `A2B3T1`.
#[derive(Clone)]
pub struct Group {
    components: Vec<SimpleGroup>,
    toral_dim: usize,
    data: Arc<GroupData>,
}

/// Precomputed data for fast Weyl group operations.
#[derive(Debug)]
pub(crate) struct GroupData {
    pub(crate) simple: Vec<Arc<SimpleData>>,
    /// Offset of each component in semisimple coordinates.
    pub(crate) offsets: Vec<usize>,
    /// For a simple reflection `i`: `(j, C[i][j])` for `j != i`, `C[i][j] != 0`.
    pub(crate) weight_nbrs: Vec<Vec<(usize, Entry)>>,
    /// For a simple reflection `i`: `(j, C[j][i])` for `j != i`, `C[j][i] != 0`.
    pub(crate) root_nbrs: Vec<Vec<(usize, Entry)>>,
}

impl PartialEq for Group {
    fn eq(&self, other: &Self) -> bool {
        self.components == other.components && self.toral_dim == other.toral_dim
    }
}

impl Eq for Group {}

impl Hash for Group {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.components.hash(state);
        self.toral_dim.hash(state);
    }
}

impl fmt::Debug for Group {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// LiE notation: `A2B3T1`; a pure torus is `T3`, the trivial group `T0`.
impl fmt::Display for Group {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for c in &self.components {
            write!(f, "{c}")?;
        }
        if self.toral_dim > 0 || self.components.is_empty() {
            write!(f, "T{}", self.toral_dim)?;
        }
        Ok(())
    }
}

impl FromStr for Group {
    type Err = LieError;
    /// Parse LiE group notation such as `E8`, `A2B3T1`, `A1A1`, `T2`.
    fn from_str(s: &str) -> Result<Group> {
        let bad = || LieError::InvalidGroup(s.to_string());
        let s = s.trim();
        let bytes = s.as_bytes();
        let mut i = 0;
        let mut comps = Vec::new();
        let mut toral = 0usize;
        if bytes.is_empty() {
            return Err(bad());
        }
        while i < bytes.len() {
            let letter = bytes[i] as char;
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            let rank: usize = s[start..i].parse().map_err(|_| bad())?;
            if letter == 'T' {
                toral += rank;
            } else {
                let t = LieType::from_letter(letter).ok_or_else(bad)?;
                comps.push(SimpleGroup::new(t, rank)?);
            }
        }
        Ok(Group::new(comps, toral))
    }
}

impl From<SimpleGroup> for Group {
    fn from(g: SimpleGroup) -> Group {
        Group::new(vec![g], 0)
    }
}

impl Group {
    /// The group with the given simple components (in this order) and a
    /// central torus of dimension `toral_dim`.
    pub fn new(components: Vec<SimpleGroup>, toral_dim: usize) -> Group {
        let simple: Vec<_> = components.iter().map(|c| c.data()).collect();
        let mut offsets = Vec::with_capacity(components.len());
        let mut weight_nbrs = Vec::new();
        let mut root_nbrs = Vec::new();
        let mut off = 0;
        for d in &simple {
            offsets.push(off);
            let r = d.group.rank();
            for i in 0..r {
                let w = (0..r).filter(|&j| j != i && d.cartan.get(i, j) != 0).map(|j| (off + j, d.cartan.get(i, j)));
                weight_nbrs.push(w.collect());
                let rt = (0..r).filter(|&j| j != i && d.cartan.get(j, i) != 0).map(|j| (off + j, d.cartan.get(j, i)));
                root_nbrs.push(rt.collect());
            }
            off += r;
        }
        let data = Arc::new(GroupData { simple, offsets, weight_nbrs, root_nbrs });
        Group { components, toral_dim, data }
    }

    /// A simple group.
    pub fn simple(lie_type: LieType, rank: usize) -> Result<Group> {
        Ok(SimpleGroup::new(lie_type, rank)?.into())
    }

    /// A torus of dimension `n`.
    pub fn torus(n: usize) -> Group {
        Group::new(Vec::new(), n)
    }

    /// LiE's `Lie_group(code, rank)`: code 0 is a torus, 1..=7 are A..G.
    pub fn from_code(code: Entry, rank: Entry) -> Result<Group> {
        let rank = usize::try_from(rank).map_err(|_| LieError::InvalidGroup(format!("rank {rank}")))?;
        match code {
            0 => Ok(Group::torus(rank)),
            1..=7 => {
                let t = LieType::from_letter((b'A' + code as u8 - 1) as char).unwrap();
                Group::simple(t, rank)
            }
            _ => Err(LieError::InvalidGroup("There is no group of such a type.".into())),
        }
    }

    /// The simple components.
    pub fn components(&self) -> &[SimpleGroup] {
        &self.components
    }

    /// Number of simple components (LiE's `n_comp`).
    pub fn num_components(&self) -> usize {
        self.components.len()
    }

    /// Dimension of the central torus.
    pub fn toral_dim(&self) -> usize {
        self.toral_dim
    }

    /// Whether the group is simple (one component, no torus).
    pub fn is_simple(&self) -> bool {
        self.components.len() == 1 && self.toral_dim == 0
    }

    /// Product of groups (LiE's `g*h`).
    pub fn product(&self, other: &Group) -> Group {
        let mut c = self.components.clone();
        c.extend_from_slice(&other.components);
        Group::new(c, self.toral_dim + other.toral_dim)
    }

    /// Component `i` (1-based as in LiE's `g[i]`); `0` selects the torus.
    pub fn select(&self, i: usize) -> Result<Group> {
        if i > self.components.len() {
            return invalid("Index into group out of range.");
        }
        Ok(if i == 0 { Group::torus(self.toral_dim) } else { Group::from(self.components[i - 1]) })
    }

    /// LiE's `Lie_code`: `[type, rank]` for a simple group, `[0, n]` for a torus.
    pub fn lie_code(&self) -> Result<Vec<Entry>> {
        match (self.components.as_slice(), self.toral_dim) {
            ([], t) => Ok(vec![0, t as Entry]),
            ([c], 0) => Ok(vec![c.lie_type().code(), c.rank() as Entry]),
            _ => invalid("No liecode for composite groups."),
        }
    }

    pub(crate) fn data(&self) -> &GroupData {
        &self.data
    }

    /// Semisimple rank `s`: the length of root vectors.
    pub fn ss_rank(&self) -> usize {
        self.components.iter().map(|c| c.rank()).sum()
    }

    /// Lie rank `r = s + toral dimension`: the length of weight vectors
    /// (LiE's `Lie_rank`).
    pub fn rank(&self) -> usize {
        self.ss_rank() + self.toral_dim
    }

    /// Check that `v` has the length of a weight.
    pub fn check_weight(&self, v: &[Entry]) -> Result<()> {
        if v.len() != self.rank() {
            return invalid("Size of weight should equal Lie rank.");
        }
        Ok(())
    }

    /// Check that `v` has the length of a root.
    pub fn check_root_size(&self, v: &[Entry]) -> Result<()> {
        if v.len() != self.ss_rank() {
            return invalid("Size of root should equal semisimple rank.");
        }
        Ok(())
    }

    /// Check that a weight is dominant (non-negative semisimple part).
    pub fn check_dominant(&self, v: &[Entry]) -> Result<()> {
        if v[..self.ss_rank()].iter().any(|&x| x < 0) {
            return invalid("Weight is not dominant");
        }
        Ok(())
    }

    /// Check a polynomial has [`Group::rank`] variables.
    pub fn check_poly(&self, p: &Poly) -> Result<()> {
        if p.nvars() != self.rank() {
            return invalid("Number of variables in polynomial unequal Lie rank.");
        }
        Ok(())
    }

    /// Whether a weight is dominant.
    pub fn is_dominant(&self, v: &[Entry]) -> bool {
        v[..self.ss_rank()].iter().all(|&x| x >= 0)
    }

    /// The `s`×`r` Cartan matrix (LiE's `Cartan`); toral columns are zero.
    pub fn cartan(&self) -> Matrix {
        let (s, r) = (self.ss_rank(), self.rank());
        let mut m = Matrix::zero(s, r);
        for (d, &off) in self.data.simple.iter().zip(&self.data.offsets) {
            let n = d.group.rank();
            for i in 0..n {
                m.row_mut(off + i)[off..off + n].copy_from_slice(d.cartan.row(i));
            }
        }
        m
    }

    /// The semisimple `s`×`s` block of the Cartan matrix.
    pub fn ss_cartan(&self) -> Matrix {
        let s = self.ss_rank();
        let c = self.cartan();
        Matrix::from_rows_with_cols(s, &c.iter_rows().map(|r| r[..s].to_vec()).collect::<Vec<_>>()).unwrap()
    }

    /// Product of the determinants of the simple Cartan matrices
    /// (LiE's `det_Cartan`).
    pub fn det_cartan(&self) -> Result<Entry> {
        self.components.iter().try_fold(1, |a, c| entry::mul(a, c.det_cartan()))
    }

    /// The `r`×`s` matrix `det_Cartan * C^{-1}` (LiE's `i_Cartan`).
    pub fn inverse_cartan(&self) -> Result<Matrix> {
        let (s, r) = (self.ss_rank(), self.rank());
        let det = self.det_cartan()?;
        let mut m = Matrix::zero(r, s);
        for (d, &off) in self.data.simple.iter().zip(&self.data.offsets) {
            let n = d.group.rank();
            let f = det / d.group.det_cartan();
            for i in 0..n {
                for j in 0..n {
                    m.set(off + i, off + j, entry::mul(f, d.inverse_cartan.get(i, j))?);
                }
            }
        }
        Ok(m)
    }

    /// Exponents of the Weyl group; `0` for each toral dimension.
    pub fn exponents(&self) -> Vec<Entry> {
        let mut v: Vec<Entry> = self.data.simple.iter().flat_map(|d| d.exponents.iter().copied()).collect();
        v.extend(std::iter::repeat_n(0, self.toral_dim));
        v
    }

    /// Number of positive roots (LiE's `n_pos_roots`).
    pub fn num_positive_roots(&self) -> usize {
        self.data.simple.iter().map(|d| d.positive_roots.rows()).sum()
    }

    /// The positive roots in root coordinates, by component and then by
    /// increasing height (LiE's `pos_roots`).
    pub fn positive_roots(&self) -> Matrix {
        let s = self.ss_rank();
        let mut m = Matrix::zero(0, s);
        for (d, &off) in self.data.simple.iter().zip(&self.data.offsets) {
            let mut row = vec![0; s];
            for root in d.positive_roots.iter_rows() {
                row[off..off + root.len()].copy_from_slice(root);
                m.push_row(&row).unwrap();
            }
        }
        m
    }

    /// The highest root, for a group with one simple component
    /// (LiE's `high_root`).
    pub fn highest_root(&self) -> Result<Vec<Entry>> {
        if self.components.len() != 1 {
            return invalid("Only groups with one simple component have a highroot.");
        }
        Ok(self.data.simple[0].highest_root().to_vec())
    }

    /// Norms of the simple roots (short roots have norm 1).
    pub fn simple_root_norms(&self) -> Vec<Entry> {
        self.data.simple.iter().flat_map(|d| d.simple_root_norms().iter().copied()).collect()
    }

    /// The adjoint representation as a polynomial of highest weights
    /// (LiE's `adjoint`).
    pub fn adjoint(&self) -> Result<Poly> {
        let r = self.rank();
        let mut terms = Vec::new();
        for (d, &off) in self.data.simple.iter().zip(&self.data.offsets) {
            let mut w = vec![0; r];
            let hw = d.cartan.vec_mul(d.highest_root())?;
            w[off..off + hw.len()].copy_from_slice(&hw);
            terms.push((w, Integer::ONE));
        }
        if self.toral_dim > 0 {
            terms.push((vec![0; r], Integer::from(self.toral_dim)));
        }
        Poly::from_terms(r, terms)
    }

    /// Dimension of the group (LiE's `dim(g)`).
    pub fn dimension(&self) -> Result<Entry> {
        entry::add(self.rank() as Entry, entry::mul(2, self.num_positive_roots() as Entry)?)
    }

    /// Generators of the centre of the simply connected group, as rows
    /// `[x_1..x_r, d]` meaning the toral element `exp(2πi x/d)`
    /// (LiE's `center`).
    pub fn center(&self) -> Matrix {
        let r = self.rank();
        let mut rows: Vec<Vec<Entry>> = Vec::new();
        let mut s = 0;
        for c in &self.components {
            let n = c.rank();
            let mut d = c.det_cartan();
            if d > 1 {
                let mut row = vec![0; r + 1];
                match c.lie_type() {
                    LieType::A => (0..n).for_each(|i| row[s + i] = i as Entry + 1),
                    LieType::B => row[s + n - 1] = 1,
                    LieType::C => (0..n).step_by(2).for_each(|i| row[s + i] = 1),
                    LieType::D => {
                        row[s + n - 2] = 1;
                        row[s + n - 1] = 1;
                        if n % 2 == 1 {
                            (0..n).step_by(2).for_each(|i| row[s + i] += 2);
                        } else {
                            d = 2;
                            row[r] = d;
                            rows.push(std::mem::replace(&mut row, vec![0; r + 1]));
                            (0..n).step_by(2).for_each(|i| row[s + i] = 1);
                        }
                    }
                    LieType::E => {
                        if n == 7 {
                            row[s + 1] = 1;
                            row[s + 4] = 1;
                            row[s + 6] = 1;
                        } else {
                            row[s] = 1;
                            row[s + 4] = 1;
                            row[s + 2] = 2;
                            row[s + 5] = 2;
                        }
                    }
                    LieType::F | LieType::G => unreachable!(),
                }
                row[r] = d;
                rows.push(row);
            }
            s += n;
        }
        for i in 0..self.toral_dim {
            let mut row = vec![0; r + 1];
            row[s + i] = 1;
            rows.push(row);
        }
        Matrix::from_rows_with_cols(r + 1, &rows).unwrap()
    }

    /// The level vector (LiE's `Lv`): for a weight `λ`, `Σ λ[i]*lv[i]` is a
    /// multiple of its height; used by the height orderings.
    pub fn level_vector(&self) -> Vec<Entry> {
        let mut v: Vec<Entry> = self.data.simple.iter().flat_map(|d| d.level_vector.iter().copied()).collect();
        v.extend(std::iter::repeat_n(0, self.toral_dim));
        v
    }

    /// The ordering by decreasing height for weights of this group (LiE's
    /// default `height_decr` ordering).
    pub fn height_order(&self) -> Order {
        Order::HeightDecr(self.level_vector())
    }

    /// Inner product of two vectors in root coordinates, normalised so that
    /// short roots have square length 2 (LiE's `inprod`).
    pub fn inner_product(&self, x: &[Entry], y: &[Entry]) -> Result<Entry> {
        self.check_root_size(x)?;
        self.check_root_size(y)?;
        let mut result: Entry = 0;
        for (d, &off) in self.data.simple.iter().zip(&self.data.offsets) {
            let n = d.group.rank();
            let xc = d.cartan.vec_mul(&x[off..off + n])?;
            for j in 0..n {
                result = entry::add(result, entry::mul(entry::mul(xc[j], d.root_norms[j])?, y[off + j])?)?;
            }
        }
        Ok(result)
    }

    /// The component containing a root (`None` for the zero vector, or a
    /// vector supported on several components), with its offset.
    fn root_component(&self, alpha: &[Entry]) -> Option<(usize, usize)> {
        let mut found = None;
        for (k, (d, &off)) in self.data.simple.iter().zip(&self.data.offsets).enumerate() {
            if alpha[off..off + d.group.rank()].iter().any(|&x| x != 0) {
                if found.is_some() {
                    return None;
                }
                found = Some((k, off));
            }
        }
        found
    }

    /// Whether `alpha` (root coordinates) is a root.
    pub fn is_root(&self, alpha: &[Entry]) -> bool {
        if alpha.len() != self.ss_rank() {
            return false;
        }
        match self.root_component(alpha) {
            Some((k, off)) => {
                let d = &self.data.simple[k];
                d.locate_root(&alpha[off..off + d.group.rank()]).is_some()
            }
            None => false,
        }
    }

    /// Whether the first non-zero coordinate is positive.
    pub fn is_positive_root(&self, alpha: &[Entry]) -> bool {
        alpha.iter().find(|&&x| x != 0).is_some_and(|&x| x > 0)
    }

    /// Check that `alpha` is a root.
    pub fn check_root(&self, alpha: &[Entry]) -> Result<()> {
        self.check_root_size(alpha)?;
        if !self.is_root(alpha) {
            return invalid(format!("{} is not a root.", crate::matrix::vec_to_string(alpha)));
        }
        Ok(())
    }

    /// Norm of a root: 1 for short roots, 2 or 3 for long ones.
    pub fn root_norm(&self, alpha: &[Entry]) -> Result<Entry> {
        self.check_root(alpha)?;
        let (k, off) = self.root_component(alpha).unwrap();
        let d = &self.data.simple[k];
        let (i, _) = d.locate_root(&alpha[off..off + d.group.rank()]).unwrap();
        Ok(d.root_norms[i])
    }

    /// `<x, alpha^vee>` for a root `alpha` (LiE's `Cartan(x,alpha)`).
    pub fn cartan_product(&self, x: &[Entry], alpha: &[Entry]) -> Result<Entry> {
        self.check_root_size(x)?;
        let n = self.root_norm(alpha)?;
        Ok(self.inner_product(x, alpha)? / n)
    }

    /// The matrix of the reflection in the root `alpha`, acting on weights
    /// (row vectors) (LiE's `reflection`).
    pub fn reflection(&self, alpha: &[Entry]) -> Result<Matrix> {
        self.check_root(alpha)?;
        let mut m = Matrix::identity(self.rank());
        let (k, off) = self.root_component(alpha).unwrap();
        let d = &self.data.simple[k];
        let n = d.group.rank();
        let a = &alpha[off..off + n];
        let norm_alpha = self.root_norm(alpha)?;
        let row = d.cartan.vec_mul(a)?; // alpha in weight coordinates
        for i in 0..n {
            let col = entry::mul(a[i], d.root_norms[i])? / norm_alpha; // alpha^vee on coroots
            entry::add_scaled_to(&mut m.row_mut(off + i)[off..off + n], -col, &row)?;
        }
        Ok(m)
    }

    /// Order of the Weyl group (LiE's `W_order`).
    pub fn weyl_order(&self) -> Integer {
        self.components.iter().map(weyl_order_simple).product()
    }

    /// The Dynkin diagram drawn as text (LiE's `diagram`).
    pub fn diagram(&self) -> String {
        diagram::diagram(self)
    }

    /// Check that `v` has the length of a toral element `[x_1..x_r, d]`.
    pub fn check_toral(&self, t: &[Entry], positive_denominator: bool) -> Result<()> {
        let r = self.rank();
        check_len(r + 1, t.len()).or_else(|_| invalid("Size of toral element should equal Lie rank + 1."))?;
        if t[r] < positive_denominator as Entry {
            return invalid(if positive_denominator {
                "Final entry of toral element should be positive."
            } else {
                "Final entry of toral element should not be negative."
            });
        }
        Ok(())
    }
}

/// Order of the Weyl group of a simple group.
pub fn weyl_order_simple(g: &SimpleGroup) -> Integer {
    let r = g.rank() as u64;
    let f = Integer::factorial(r);
    let two = Integer::from(2);
    match g.lie_type() {
        LieType::A => f * Integer::from(r + 1),
        LieType::B | LieType::C => f * two.pow(&Integer::from(r)).unwrap(),
        LieType::D => f * two.pow(&Integer::from(r - 1)).unwrap(),
        LieType::E => {
            f * Integer::from(match r {
                6 => 72i64,
                7 => 576,
                _ => 17280,
            })
        }
        LieType::F => f * Integer::from(48i64),
        LieType::G => f * Integer::from(6i64),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(s: &str) -> Group {
        s.parse().unwrap()
    }

    #[test]
    fn parsing() {
        assert_eq!(g("A2B3T1").to_string(), "A2B3T1");
        assert_eq!(g("T0").to_string(), "T0");
        assert!("D2".parse::<Group>().is_err());
        assert!("E5".parse::<Group>().is_err());
        assert_eq!(g("A1T2").rank(), 3);
    }

    #[test]
    fn roots() {
        for (name, n) in [("A4", 10), ("B4", 16), ("C3", 9), ("D5", 20), ("E6", 36), ("E7", 63), ("E8", 120), ("F4", 24), ("G2", 6)] {
            let gr = g(name);
            assert_eq!(gr.positive_roots().rows(), n, "{name}");
        }
        assert_eq!(g("E8").weyl_order(), Integer::from(696729600i64));
        assert_eq!(g("G2").positive_roots().to_rows(), vec![vec![1, 0], vec![0, 1], vec![1, 1], vec![2, 1], vec![3, 1], vec![3, 2]]);
    }

    #[test]
    fn inverse_cartan_is_inverse() {
        for name in ["A5", "B4", "C4", "D4", "D5", "E6", "E7", "E8", "F4", "G2"] {
            let gr = g(name);
            let c = gr.cartan();
            let ic = gr.inverse_cartan().unwrap();
            let det = gr.det_cartan().unwrap();
            let prod = c.mul(&ic).unwrap();
            assert_eq!(prod, Matrix::identity(gr.rank()).scale(det).unwrap(), "{name}");
        }
    }
}
