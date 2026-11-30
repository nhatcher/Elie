//! Simple groups and their root data (port of `box/grpdata.c`).

use crate::error::{LieError, Result};
use crate::matrix::Matrix;
use crate::Entry;
use std::collections::HashMap;
use std::fmt;
use std::sync::{Arc, Mutex, OnceLock};

/// Cartan–Killing type of a simple Lie algebra.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LieType {
    A,
    B,
    C,
    D,
    E,
    F,
    G,
}

impl LieType {
    /// The type letter.
    pub fn letter(self) -> char {
        match self {
            LieType::A => 'A',
            LieType::B => 'B',
            LieType::C => 'C',
            LieType::D => 'D',
            LieType::E => 'E',
            LieType::F => 'F',
            LieType::G => 'G',
        }
    }

    /// Parse a type letter.
    pub fn from_letter(c: char) -> Option<LieType> {
        Some(match c {
            'A' => LieType::A,
            'B' => LieType::B,
            'C' => LieType::C,
            'D' => LieType::D,
            'E' => LieType::E,
            'F' => LieType::F,
            'G' => LieType::G,
            _ => return None,
        })
    }

    /// LiE's numeric code (`Lie_code`): A=1, ..., G=7.
    pub fn code(self) -> Entry {
        self as Entry + 1
    }

    /// Whether the root system has two root lengths.
    pub fn two_lengths(self) -> bool {
        matches!(self, LieType::B | LieType::C | LieType::F | LieType::G)
    }
}

/// A simple group, given by type and rank (e.g. `E8`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SimpleGroup {
    lie_type: LieType,
    rank: usize,
}

/// Ordering used by LiE when listing components (`grp_less`): by type
/// letter, then by rank.
impl PartialOrd for SimpleGroup {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SimpleGroup {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        (self.lie_type, self.rank).cmp(&(other.lie_type, other.rank))
    }
}

impl fmt::Display for SimpleGroup {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.lie_type.letter(), self.rank)
    }
}

impl SimpleGroup {
    /// Create a simple group, checking the rank is legal for the type
    /// (`A1+`, `B2+`, `C2+`, `D3+`, `E6..E8`, `F4`, `G2`).
    pub fn new(lie_type: LieType, rank: usize) -> Result<SimpleGroup> {
        let ok = match lie_type {
            LieType::A => rank >= 1,
            LieType::B | LieType::C => rank >= 2,
            LieType::D => rank >= 3,
            LieType::E => (6..=8).contains(&rank),
            LieType::F => rank == 4,
            LieType::G => rank == 2,
        };
        if ok {
            Ok(SimpleGroup { lie_type, rank })
        } else {
            Err(LieError::InvalidGroup(format!("{}{}", lie_type.letter(), rank)))
        }
    }

    /// The type.
    pub fn lie_type(&self) -> LieType {
        self.lie_type
    }

    /// The rank.
    pub fn rank(&self) -> usize {
        self.rank
    }

    /// The cached root data of this group.
    pub fn data(&self) -> Arc<SimpleData> {
        static CACHE: OnceLock<Mutex<HashMap<SimpleGroup, Arc<SimpleData>>>> = OnceLock::new();
        let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(d) = cache.lock().unwrap().get(self) {
            return d.clone();
        }
        let d = Arc::new(SimpleData::compute(*self));
        cache.lock().unwrap().insert(*self, d.clone());
        d
    }

    /// Determinant of the Cartan matrix (order of the centre of the simply
    /// connected group).
    pub fn det_cartan(&self) -> Entry {
        let r = self.rank as Entry;
        match self.lie_type {
            LieType::A => r + 1,
            LieType::B | LieType::C => 2,
            LieType::D => 4,
            LieType::E => 9 - r,
            LieType::F | LieType::G => 1,
        }
    }

    /// The Cartan matrix, with `C[i][j] = <alpha_i, alpha_j^vee>` (LiE's
    /// convention: row `i` is the simple root `alpha_i` in weight
    /// coordinates).
    pub fn cartan(&self) -> Matrix {
        let r = self.rank;
        let mut m = Matrix::zero(r, r);
        m.set(0, 0, 2);
        for i in 1..r {
            m.set(i, i, 2);
            m.set(i - 1, i, -1);
            m.set(i, i - 1, -1);
        }
        match self.lie_type {
            LieType::B => m.set(r - 2, r - 1, -2),
            LieType::C => m.set(r - 1, r - 2, -2),
            LieType::D => {
                m.set(r - 3, r - 1, -1);
                m.set(r - 1, r - 3, -1);
                m.set(r - 2, r - 1, 0);
                m.set(r - 1, r - 2, 0);
            }
            LieType::E => {
                for (i, j, v) in [(0, 1, 0), (1, 0, 0), (1, 2, 0), (2, 1, 0), (0, 2, -1), (2, 0, -1), (1, 3, -1), (3, 1, -1)] {
                    m.set(i, j, v);
                }
            }
            LieType::F => m.set(1, 2, -2),
            LieType::G => m.set(1, 0, -3),
            LieType::A => {}
        }
        m
    }

    /// The inverse Cartan matrix multiplied by [`SimpleGroup::det_cartan`]
    /// (so that it is integral), as LiE's `i_Cartan`.
    pub fn inverse_cartan(&self) -> Matrix {
        let r = self.rank;
        let ri = r as Entry;
        let mut m = Matrix::zero(r, r);
        let sym = |m: &mut Matrix, i: usize, j: usize, v: Entry| {
            m.set(i, j, v);
            m.set(j, i, v);
        };
        match self.lie_type {
            LieType::A => {
                for i in 0..r {
                    for j in 0..=i {
                        sym(&mut m, i, j, (ri - i as Entry) * (j as Entry + 1));
                    }
                }
            }
            LieType::B | LieType::C => {
                for i in 0..r {
                    for j in 0..=i {
                        sym(&mut m, i, j, 2 * (j as Entry + 1));
                    }
                }
                for i in 0..r {
                    if self.lie_type == LieType::B {
                        m.set(r - 1, i, i as Entry + 1);
                    } else {
                        m.set(i, r - 1, i as Entry + 1);
                    }
                }
            }
            LieType::D => {
                for i in 0..r - 2 {
                    for j in 0..=i {
                        sym(&mut m, i, j, 4 * (j as Entry + 1));
                    }
                }
                for i in 0..r - 2 {
                    let v = 2 * (i as Entry + 1);
                    sym(&mut m, r - 1, i, v);
                    sym(&mut m, r - 2, i, v);
                }
                m.set(r - 1, r - 1, ri);
                m.set(r - 2, r - 2, ri);
                sym(&mut m, r - 1, r - 2, ri - 2);
            }
            LieType::E => {
                m.set(0, 0, 4);
                sym(&mut m, 1, 0, ri - 3);
                sym(&mut m, 0, 2, ri - 1);
                m.set(1, 1, ri);
                sym(&mut m, 1, 2, 2 * ri - 6);
                m.set(2, 2, 2 * ri - 2);
                for i in 1..r - 2 {
                    for j in 0..3 {
                        sym(&mut m, r - i, j, (j as Entry + 2) * i as Entry);
                    }
                }
                for i in 1..r - 2 {
                    for j in 1..=i {
                        sym(&mut m, r - i, r - j, (9 - ri + i as Entry) * j as Entry);
                    }
                }
            }
            LieType::F => {
                for i in 1..4 {
                    for j in 1..4 {
                        m.set(r - i, j - 1, (i * j) as Entry);
                    }
                }
                m.set(1, 2, 8);
                for i in 0..3 {
                    m.set(0, i, i as Entry + 2);
                    m.set(r - i - 1, 3, i as Entry + 2);
                }
                m.set(0, 3, 2);
            }
            LieType::G => {
                m.set(0, 0, 2);
                m.set(1, 1, 2);
                m.set(0, 1, 1);
                m.set(1, 0, 3);
            }
        }
        m
    }

    /// The exponents of the Weyl group, in increasing order.
    pub fn exponents(&self) -> Vec<Entry> {
        let r = self.rank;
        let mut e = vec![0; r];
        e[0] = 1;
        match self.lie_type {
            LieType::A => (1..r).for_each(|i| e[i] = i as Entry + 1),
            LieType::B | LieType::C => (1..r).for_each(|i| e[i] = 2 * i as Entry + 1),
            LieType::D => {
                let mut i = 0;
                while 2 * i + 1 < r {
                    e[i] = 2 * i as Entry + 1;
                    e[r - i - 1] = 2 * (r - i) as Entry - 3;
                    i += 1;
                }
                if 2 * i + 1 == r {
                    e[i] = r as Entry - 1;
                }
            }
            LieType::E => {
                const EXP: [&[Entry]; 3] = [&[4, 5, 7, 8, 11], &[5, 7, 9, 11, 13, 17], &[7, 11, 13, 17, 19, 23, 29]];
                e[1..].copy_from_slice(EXP[r - 6]);
            }
            LieType::F => e[1..].copy_from_slice(&[5, 7, 11]),
            LieType::G => e[1] = 5,
        }
        e
    }

    /// Number of positive roots, `r(h)/2` with `h` the Coxeter number.
    pub fn num_positive_roots(&self) -> usize {
        let e = self.exponents();
        self.rank * (1 + e[self.rank - 1] as usize) / 2
    }
}

/// Derived data of a simple group, computed once and cached.
#[derive(Debug)]
pub struct SimpleData {
    /// The group.
    pub group: SimpleGroup,
    /// Cartan matrix.
    pub cartan: Matrix,
    /// Inverse Cartan matrix times the determinant.
    pub inverse_cartan: Matrix,
    /// Exponents.
    pub exponents: Vec<Entry>,
    /// Positive roots in root coordinates, by increasing height; the last
    /// one is the highest root.
    pub positive_roots: Matrix,
    /// `levels[h]` is the index of the first positive root of height `h+1`;
    /// the roots of height `h` are `levels[h-1]..levels[h]`.
    pub levels: Vec<usize>,
    /// Norms of the positive roots (short roots have norm 1).
    pub root_norms: Vec<Entry>,
    /// The level vector: inverse Cartan matrix (scaled) times `[1,...,1]`;
    /// `Σ λ[i]*level[i] / det` is the height of a weight.
    pub level_vector: Vec<Entry>,
}

impl SimpleData {
    fn compute(g: SimpleGroup) -> SimpleData {
        let cartan = g.cartan();
        let inverse_cartan = g.inverse_cartan();
        let exponents = g.exponents();
        let r = g.rank;
        let n = g.num_positive_roots();
        let mut posr = Matrix::zero(n, r);
        let mut norm = vec![1 as Entry; n];
        let mut levels = vec![0usize; exponents[r - 1] as usize + 1];
        for i in 0..r {
            posr.set(i, i, 1);
        }
        match g.lie_type {
            LieType::B => norm[..r - 1].iter_mut().for_each(|x| *x = 2),
            LieType::C => norm[r - 1] = 2,
            LieType::F => {
                norm[0] = 2;
                norm[1] = 2;
            }
            LieType::G => norm[1] = 3,
            _ => {}
        }
        let mut last_root = r;
        levels[0] = 0;
        let mut l = 0;
        while last_root > levels[l] {
            levels[l + 1] = last_root;
            for i in levels[l]..levels[l + 1] {
                let mut alpha = posr.row(i).to_vec();
                let alpha_wt = cartan.vec_mul(&alpha).expect("small values");
                for j in 0..r {
                    // alpha+alpha_j is a root if <alpha,alpha_j^vee> < 0; otherwise
                    // only possible for two short roots in a doubly/triply laced type.
                    let new_norm = if alpha_wt[j] < 0 {
                        if norm[j] == norm[i] { norm[j] } else { 1 }
                    } else if norm[i] > 1 || norm[j] > 1 || matches!(g.lie_type, LieType::A | LieType::D | LieType::E) {
                        continue;
                    } else if alpha_wt[j] > 0 {
                        if g.lie_type != LieType::G || alpha_wt[j] != 1 {
                            continue;
                        }
                        3
                    } else if alpha[j] == 0 {
                        continue;
                    } else {
                        alpha[j] -= 1;
                        let found = (levels[l - 1]..levels[l]).any(|k| posr.row(k) == alpha.as_slice());
                        alpha[j] += 1;
                        if !found {
                            continue;
                        }
                        2
                    };
                    alpha[j] += 1;
                    if !(levels[l + 1]..last_root).any(|k| posr.row(k) == alpha.as_slice()) {
                        norm[last_root] = new_norm;
                        posr.row_mut(last_root).copy_from_slice(&alpha);
                        last_root += 1;
                    }
                    alpha[j] -= 1;
                }
            }
            l += 1;
        }
        debug_assert_eq!(last_root, n);
        let level_vector = inverse_cartan.mul_vec(&vec![1; r]).expect("small values");
        SimpleData {
            group: g,
            cartan,
            inverse_cartan,
            exponents,
            positive_roots: posr,
            levels,
            root_norms: norm,
            level_vector,
        }
    }

    /// Norms of the simple roots.
    pub fn simple_root_norms(&self) -> &[Entry] {
        &self.root_norms[..self.group.rank]
    }

    /// The highest root.
    pub fn highest_root(&self) -> &[Entry] {
        self.positive_roots.row(self.positive_roots.rows() - 1)
    }

    /// Index of the positive root `alpha` (of height `height >= 1`), if any.
    pub fn find_root(&self, alpha: &[Entry], height: usize) -> Option<usize> {
        if height == 0 || height >= self.levels.len() {
            return None;
        }
        (self.levels[height - 1]..self.levels[height]).find(|&i| self.positive_roots.row(i) == alpha)
    }

    /// Index of `±alpha` among the positive roots, and whether `alpha` is
    /// negative; `None` if `alpha` is not a root.
    pub fn locate_root(&self, alpha: &[Entry]) -> Option<(usize, bool)> {
        if alpha.len() != self.group.rank || alpha.iter().any(|x| x.unsigned_abs() > 1000) {
            return None; // root coordinates are tiny; this also rules out overflow
        }
        let h: Entry = alpha.iter().sum();
        if h > 0 {
            self.find_root(alpha, h as usize).map(|i| (i, false))
        } else if h < 0 {
            let neg: Vec<Entry> = alpha.iter().map(|x| -x).collect();
            self.find_root(&neg, (-h) as usize).map(|i| (i, true))
        } else {
            None
        }
    }
}
