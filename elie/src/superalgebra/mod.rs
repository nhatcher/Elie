//! Basic Lie superalgebras: `sl(m|n)`, `osp(M|2n)`, `D(2,1;α)`, `F(4)`,
//! `G(3)` (not in LiE; design in `SUPERALGEBRAS.md`).
//!
//! Coordinates:
//! * **Roots** have length [`SuperAlgebra::rank`], in the basis of the
//!   *distinguished* simple roots (the system with one odd root).
//! * **Weights** also have length `rank`: they are weights of the even part
//!   [`SuperAlgebra::even_part`], in the coordinates of that [`Group`].
//!   Kac–Dynkin labels, which need not be integers, are obtained with
//!   [`SuperAlgebra::kac_labels`].
//!
//! Conventions for the invariant form and the Kac–Dynkin labels are those of
//! Frappat, Sciarrino and Sorba, *Dictionary on Lie Superalgebras*
//! (hep-th/9607161). Other references, and a misprint in its dimension formula
//! for `F(4)`, are in `SUPERALGEBRAS.md`, sections 8 and 9.

mod cartan;
mod characters;
pub mod clebsch;
mod defect_one;
mod diagram;
mod kac;
mod module;
mod osp;
mod powers;
mod queer;
mod restriction;
mod systems;
mod tensor;
mod verify;
mod weights;

pub use cartan::{CartanAlgebra, CartanKind};
pub use diagram::{Bond, Dynkin, NodeKind};
pub use module::{SuperModule, SuperWeightSpace};
pub use queer::{QueerAlgebra, MAX_QUEER_N};
pub use restriction::Embedding;
pub use systems::SimpleSystem;

use crate::error::{check_len, invalid, LieError, Result};
use crate::group::{Group, LieType, SimpleGroup};
use crate::integer::Integer;
use crate::linalg::RowSpace;
use crate::matrix::Matrix;
use crate::rational::Rational;
use crate::Entry;
use std::fmt;
use std::str::FromStr;
use std::sync::Arc;

/// The family of a basic Lie superalgebra, with its parameters.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Family {
    /// `sl(m|n)`, `m, n ≥ 1`, `m + n ≥ 3`. For `m = n` this is `sl(n|n)`
    /// itself, with its one-dimensional centre, not the simple quotient.
    Sl { m: usize, n: usize },
    /// `osp(M|2n)`, `M, n ≥ 1`.
    Osp { m: usize, n: usize },
    /// `D(2,1;α)`, `α` rational, not 0 or -1.
    D21 { alpha: Rational },
    /// `F(4)`, of dimension 40.
    F4,
    /// `G(3)`, of dimension 31.
    G3,
}

/// A basic Lie superalgebra.
#[derive(Clone)]
pub struct SuperAlgebra {
    data: Arc<Data>,
}

struct Data {
    family: Family,
    charge_unit: Entry,
    /// Index of the odd simple root.
    odd: usize,
    /// `(α_i, α_j)`.
    gram: Vec<Vec<Rational>>,
    even: Group,
    /// Simple roots of the even part (root coordinates), in its numbering.
    even_simple: Vec<Vec<Entry>>,
    positive_even: Vec<Vec<Entry>>,
    positive_odd: Vec<Vec<Entry>>,
    /// Simple roots as weights of the even part (one per row).
    to_even: Matrix,
    /// Row `i`: the Kac–Dynkin label `a_i` as a combination of the
    /// coordinates of a weight.
    labels: Vec<Vec<Rational>>,
}

pub(crate) fn q(n: Entry, d: Entry) -> Rational {
    Rational::new(n.into(), d.into()).expect("non-zero denominator")
}

pub(crate) fn dot(v: &[Rational], w: &[Rational]) -> Rational {
    v.iter().zip(w).fold(Rational::ZERO, |s, (x, y)| s.add(&x.mul(y)))
}

pub(crate) fn rationals(v: &[Entry]) -> Vec<Rational> {
    v.iter().map(|&x| Rational::from(x)).collect()
}

/// The least common denominator.
pub(crate) fn common_denominator<'a>(v: impl IntoIterator<Item = &'a Rational>) -> Integer {
    v.into_iter().fold(Integer::ONE, |d, x| (&d * x.denom()).div_trunc(&d.gcd(x.denom())).expect("non-zero"))
}

/// The coefficients of `v` in the independent vectors `basis`, if it lies in
/// their span.
pub(crate) fn coordinates(basis: &[Vec<Rational>], v: &[Rational]) -> Option<Vec<Rational>> {
    let d = Rational::from(common_denominator(basis.iter().flatten().chain(v)));
    let scale = |x: &[Rational]| -> Vec<Integer> { x.iter().map(|y| y.mul(&d).to_integer().expect("integral")).collect() };
    let mut space = RowSpace::new(v.len());
    for b in basis {
        assert!(space.try_add(&scale(b)), "dependent vectors");
    }
    space.coords(&scale(v))
}

/// A root system in an orthogonal-like ambient space, from which everything
/// else is derived.
struct Ambient {
    /// The form on the ambient space.
    form: Vec<Vec<Rational>>,
    simple: Vec<Vec<Entry>>,
    odd: usize,
    even_roots: Vec<Vec<Entry>>,
    odd_roots: Vec<Vec<Entry>>,
    components: Vec<(LieType, usize)>,
    even_simple: Vec<Vec<Entry>>,
    /// For type I: the vector `t` such that `(λ, t)` is the charge of `λ`.
    charge: Option<Vec<Rational>>,
}

fn diagonal(d: &[Rational]) -> Vec<Vec<Rational>> {
    (0..d.len()).map(|i| (0..d.len()).map(|j| if i == j { d[i].clone() } else { Rational::ZERO }).collect()).collect()
}

/// `Σ c·e_i` over the pairs `(i, c)`, in dimension `n`.
fn combo(n: usize, terms: &[(usize, Entry)]) -> Vec<Entry> {
    let mut v = vec![0; n];
    for &(i, c) in terms {
        v[i] += c;
    }
    v
}

impl Ambient {
    fn new(family: &Family) -> Ambient {
        match family {
            Family::Sl { m, n } => Ambient::sl(*m, *n),
            Family::Osp { m, n } => Ambient::osp(*m, *n),
            Family::D21 { alpha } => Ambient::d21(alpha),
            Family::F4 => Ambient::f4(),
            Family::G3 => Ambient::g3(),
        }
    }

    /// Coordinates `ε_1..ε_m, δ_1..δ_n`; simple roots `ε_i-ε_{i+1}`,
    /// `ε_m-δ_1`, `δ_j-δ_{j+1}`.
    fn sl(m: usize, n: usize) -> Ambient {
        let d = m + n;
        let diff = |i, j| combo(d, &[(i, 1), (j, -1)]);
        let (mut even_roots, mut odd_roots) = (Vec::new(), Vec::new());
        for i in 0..d {
            for j in (0..d).filter(|&j| j != i) {
                if (i < m) == (j < m) { even_roots.push(diff(i, j)) } else { odd_roots.push(diff(i, j)) }
            }
        }
        let simple: Vec<_> = (0..d - 1).map(|i| diff(i, i + 1)).collect();
        let components = [m, n].iter().filter(|&&k| k > 1).map(|&k| (LieType::A, k - 1)).collect();
        let even_simple = (0..d - 1).filter(|&i| i != m - 1).map(|i| simple[i].clone()).collect();
        // The charge is the eigenvalue of diag(n,..,n | m,..,m)/gcd(m,n).
        let g = crate::entry::gcd(m as Entry, n as Entry).expect("small");
        let charge = (0..d).map(|i| if i < m { q(n as Entry, g) } else { q(-(m as Entry), g) }).collect();
        let form = diagonal(&(0..d).map(|i| q(if i < m { 1 } else { -1 }, 1)).collect::<Vec<_>>());
        Ambient { form, simple, odd: m - 1, even_roots, odd_roots, components, even_simple, charge: Some(charge) }
    }

    /// `osp(M|2n)` with `M = 2k` or `2k+1`: coordinates `ε_1..ε_k,
    /// δ_1..δ_n`. The distinguished system starts with the `δ`'s, except for
    /// `osp(2|2n)`.
    fn osp(m: usize, n: usize) -> Ambient {
        let k = m / 2;
        let d = k + n;
        let short = m % 2 == 1;
        let (mut even_roots, mut odd_roots) = (Vec::new(), Vec::new());
        for i in 0..d {
            for s in [1, -1] {
                for j in i + 1..d {
                    for t in [1, -1] {
                        let r = combo(d, &[(i, s), (j, t)]);
                        if (i < k) == (j < k) { even_roots.push(r) } else { odd_roots.push(r) }
                    }
                }
                if i >= k {
                    even_roots.push(combo(d, &[(i, 2 * s)]));
                }
                if short {
                    let r = combo(d, &[(i, s)]);
                    if i < k { even_roots.push(r) } else { odd_roots.push(r) }
                }
            }
        }
        // Simple roots of so(M) and sp(2n).
        let diff = |i, j| combo(d, &[(i, 1), (j, -1)]);
        let mut so: Vec<Vec<Entry>> = (1..k).map(|i| diff(i - 1, i)).collect();
        if short && k > 0 {
            so.push(combo(d, &[(k - 1, 1)]));
        } else if k > 1 {
            so.push(combo(d, &[(k - 2, 1), (k - 1, 1)]));
        }
        let mut sp: Vec<Vec<Entry>> = (1..n).map(|j| diff(k + j - 1, k + j)).collect();
        sp.push(combo(d, &[(d - 1, 2)]));
        let mut components = match (k, short) {
            (0, _) | (1, false) => vec![],
            (1, true) => vec![(LieType::A, 1)],
            (_, true) => vec![(LieType::B, k)],
            (2, false) => vec![(LieType::A, 1), (LieType::A, 1)],
            (_, false) => vec![(LieType::D, k)],
        };
        components.push(if n == 1 { (LieType::A, 1) } else { (LieType::C, n) });
        let type_one = m == 2;
        let (simple, odd) = if type_one {
            let mut s = vec![diff(0, 1)];
            s.extend(sp.iter().cloned());
            (s, 0)
        } else {
            let mut s = sp[..n - 1].to_vec();
            s.push(if k == 0 { combo(d, &[(d - 1, 1)]) } else { diff(d - 1, 0) });
            s.extend(so.iter().cloned());
            (s, n - 1)
        };
        let sign = if type_one { 1 } else { -1 };
        let form = diagonal(&(0..d).map(|i| q(if i < k { sign } else { -sign }, 1)).collect::<Vec<_>>());
        let charge = type_one.then(|| rationals(&combo(d, &[(0, 1)])));
        so.extend(sp);
        Ambient { form, simple, odd, even_roots, odd_roots, components, even_simple: so, charge }
    }

    /// Coordinates `ε_1, ε_2, ε_3`; simple roots `ε_1-ε_2-ε_3`, `2ε_2`,
    /// `2ε_3`.
    fn d21(alpha: &Rational) -> Ambient {
        let half = q(1, 2);
        let form = diagonal(&[Rational::ONE.add(alpha).mul(&half), half.neg(), alpha.mul(&half).neg()]);
        let even_simple: Vec<_> = (0..3).map(|i| combo(3, &[(i, 2)])).collect();
        let even_roots = even_simple.iter().flat_map(|r| [r.clone(), r.iter().map(|x| -x).collect()]).collect();
        let simple = vec![vec![1, -1, -1], even_simple[1].clone(), even_simple[2].clone()];
        Ambient { form, simple, odd: 0, even_roots, odd_roots: signs(3), components: vec![(LieType::A, 1); 3], even_simple, charge: None }
    }

    /// Coordinates `δ, ε_1, ε_2, ε_3` in units of 1/2.
    fn f4() -> Ambient {
        let form = diagonal(&[q(6, 4), q(-2, 4), q(-2, 4), q(-2, 4)]);
        let mut even_roots = vec![vec![2, 0, 0, 0], vec![-2, 0, 0, 0]];
        for i in 1..4 {
            for s in [2, -2] {
                even_roots.push(combo(4, &[(i, s)]));
                for j in i + 1..4 {
                    even_roots.extend([2, -2].map(|t| combo(4, &[(i, s), (j, t)])));
                }
            }
        }
        let b3 = [vec![0, 2, -2, 0], vec![0, 0, 2, -2], vec![0, 0, 0, 2]];
        let simple = vec![vec![1, -1, -1, -1], b3[2].clone(), b3[1].clone(), b3[0].clone()];
        let mut even_simple = vec![vec![2, 0, 0, 0]];
        even_simple.extend(b3);
        Ambient { form, simple, odd: 0, even_roots, odd_roots: signs(4), components: vec![(LieType::A, 1), (LieType::B, 3)], even_simple, charge: None }
    }

    /// Coordinates `δ, ε_1, ε_2`, with `ε_3 = -ε_1-ε_2`.
    fn g3() -> Ambient {
        let form = vec![rationals(&[2, 0, 0]), rationals(&[0, -2, 1]), rationals(&[0, 1, -2])];
        let eps = [[1, 0], [0, 1], [-1, -1]];
        let mut even_roots = Vec::new();
        let mut odd_roots = Vec::new();
        for s in [1, -1] {
            even_roots.push(vec![2 * s, 0, 0]);
            odd_roots.push(vec![s, 0, 0]);
            for (i, e) in eps.iter().enumerate() {
                even_roots.push(vec![0, s * e[0], s * e[1]]);
                for t in [1, -1] {
                    odd_roots.push(vec![t, s * e[0], s * e[1]]);
                }
                for f in &eps[i + 1..] {
                    even_roots.push(vec![0, s * (e[0] - f[0]), s * (e[1] - f[1])]);
                }
            }
        }
        let simple = vec![vec![1, -1, -1], vec![0, 1, 0], vec![0, -1, 1]];
        let even_simple = vec![vec![2, 0, 0], simple[1].clone(), simple[2].clone()];
        Ambient { form, simple, odd: 0, even_roots, odd_roots, components: vec![(LieType::A, 1), (LieType::G, 2)], even_simple, charge: None }
    }

    fn inner(&self, v: &[Rational], w: &[Rational]) -> Rational {
        let fw: Vec<Rational> = self.form.iter().map(|row| dot(row, w)).collect();
        dot(v, &fw)
    }
}

/// All vectors with entries ±1.
fn signs(n: usize) -> Vec<Vec<Entry>> {
    (0..1usize << n).map(|b| (0..n).map(|i| if b >> i & 1 == 0 { 1 } else { -1 }).collect()).collect()
}

impl SuperAlgebra {
    /// The superalgebra of the given family.
    pub fn new(family: Family) -> Result<SuperAlgebra> {
        SuperAlgebra::with_charge_unit(family, 1)
    }

    /// The same, with the charge (the toral coordinate of weights, for
    /// `sl(m|n)` and `osp(2|2n)`) counted in units of `1/unit`. This gives
    /// access to modules with a fractional label on the odd node.
    pub fn with_charge_unit(family: Family, unit: Entry) -> Result<SuperAlgebra> {
        let ok = match &family {
            Family::Sl { m, n } => *m >= 1 && *n >= 1 && m + n >= 3,
            Family::Osp { m, n } => *m >= 1 && *n >= 1,
            Family::D21 { alpha } => !alpha.is_zero() && *alpha != Rational::from(-1),
            Family::F4 | Family::G3 => true,
        };
        if !ok {
            return Err(LieError::InvalidArgument(format!("{} is not a basic Lie superalgebra.", family_name(&family))));
        }
        if let Family::Sl { m, n } | Family::Osp { m, n } = family
            && m + n > MAX_SIZE
        {
            return invalid(format!("{} is too large.", family_name(&family)));
        }
        let a = Ambient::new(&family);
        if unit < 1 {
            return invalid("The charge unit must be a positive number d (charges are multiples of 1/d).");
        }
        if unit != 1 && a.charge.is_none() {
            return invalid(format!("The even part of {} has no torus, so there is no charge.", family_name(&family)));
        }
        let ambient: Vec<Vec<Rational>> = a.simple.iter().map(|r| rationals(r)).collect();
        let gram: Vec<Vec<Rational>> = ambient.iter().map(|x| ambient.iter().map(|y| a.inner(x, y)).collect()).collect();
        // Coordinates of the roots; the positive ones have all of them ≥ 0.
        let root_coords = |r: &Vec<Entry>| -> Vec<Entry> {
            let c = coordinates(&ambient, &rationals(r)).expect("a root is a combination of simple roots");
            c.iter().map(|x| x.to_integer().and_then(|i| i.to_i64()).expect("an integer combination")).collect()
        };
        let positive = |roots: &[Vec<Entry>]| -> Vec<Vec<Entry>> {
            let mut v: Vec<Vec<Entry>> = roots.iter().map(&root_coords).filter(|c| c.iter().all(|&x| x >= 0)).collect();
            v.sort_by_key(|c| (c.iter().sum::<Entry>(), std::cmp::Reverse(c.clone())));
            v
        };
        let (positive_even, positive_odd) = (positive(&a.even_roots), positive(&a.odd_roots));
        // The coordinate k of a weight λ is (λ, γ_k).
        let mut gamma: Vec<Vec<Rational>> = a
            .even_simple
            .iter()
            .map(|b| {
                let b = rationals(b);
                let c = Rational::from(2).div(&a.inner(&b, &b)).expect("even roots are not isotropic");
                b.iter().map(|x| x.mul(&c)).collect()
            })
            .collect();
        let toral = usize::from(a.charge.is_some());
        if let Some(t) = &a.charge {
            gamma.push(t.iter().map(|x| x.mul(&Rational::from(unit))).collect());
        }
        let rank = a.simple.len();
        debug_assert_eq!(gamma.len(), rank);
        let mut to_even = Matrix::zero(rank, rank);
        for (i, r) in ambient.iter().enumerate() {
            for (k, g) in gamma.iter().enumerate() {
                to_even.set(i, k, a.inner(r, g).to_integer().expect("roots have integral coordinates").to_entry()?);
            }
        }
        // a_i = c_i (λ, α_i), with c_i α_i written in the γ_k.
        let labels = (0..rank)
            .map(|i| {
                let c = label_factor(&gram[i][i]);
                let v: Vec<Rational> = ambient[i].iter().map(|x| x.mul(&c)).collect();
                coordinates(&gamma, &v).expect("the γ_k span the root space")
            })
            .collect();
        let components = a.components.iter().map(|&(t, r)| SimpleGroup::new(t, r)).collect::<Result<Vec<_>>>()?;
        let data = Data {
            charge_unit: unit,
            odd: a.odd,
            gram,
            even: Group::new(components, toral),
            even_simple: a.even_simple.iter().map(&root_coords).collect(),
            positive_even,
            positive_odd,
            to_even,
            labels,
            family,
        };
        Ok(SuperAlgebra { data: Arc::new(data) })
    }

    /// `sl(m|n)`.
    pub fn sl(m: usize, n: usize) -> Result<SuperAlgebra> {
        SuperAlgebra::new(Family::Sl { m, n })
    }

    /// `osp(M|N)`; `N` must be even.
    pub fn osp(m: usize, n: usize) -> Result<SuperAlgebra> {
        if !n.is_multiple_of(2) {
            return invalid(format!("osp({m}|{n}) does not exist: the second number must be even."));
        }
        SuperAlgebra::new(Family::Osp { m, n: n / 2 })
    }

    /// The family and its parameters.
    pub fn family(&self) -> &Family {
        &self.data.family
    }

    /// `d`, when charges are counted in units of `1/d`.
    pub fn charge_unit(&self) -> Entry {
        self.data.charge_unit
    }

    /// The number of simple roots.
    pub fn rank(&self) -> usize {
        self.data.gram.len()
    }

    /// The even part, a reductive Lie algebra.
    pub fn even_part(&self) -> &Group {
        &self.data.even
    }

    /// The index (0-based) of the odd simple root.
    pub fn odd_node(&self) -> usize {
        self.data.odd
    }

    /// Whether the odd part is a sum of two irreducible modules of the even
    /// part (`sl(m|n)`, `osp(2|2n)`) rather than irreducible.
    pub fn is_type_one(&self) -> bool {
        self.data.even.toral_dim() > 0
    }

    /// Whether this is `sl(n|n)`, which has a centre and a degenerate form.
    pub fn is_degenerate(&self) -> bool {
        matches!(self.data.family, Family::Sl { m, n } if m == n)
    }

    /// Dimensions of the even and the odd part.
    pub fn dimensions(&self) -> (usize, usize) {
        (self.rank() + 2 * self.data.positive_even.len(), 2 * self.data.positive_odd.len())
    }

    /// The simple roots of the even part, in its numbering.
    pub fn even_simple_roots(&self) -> &[Vec<Entry>] {
        &self.data.even_simple
    }

    /// The positive even roots, by increasing height.
    pub fn positive_even_roots(&self) -> &[Vec<Entry>] {
        &self.data.positive_even
    }

    /// The positive odd roots, by increasing height.
    pub fn positive_odd_roots(&self) -> &[Vec<Entry>] {
        &self.data.positive_odd
    }

    /// Whether a root (or a sum of roots) is odd.
    pub fn is_odd(&self, root: &[Entry]) -> bool {
        root[self.data.odd] % 2 != 0
    }

    /// The simple roots as weights of the even part, one per row.
    pub fn simple_root_weights(&self) -> &Matrix {
        &self.data.to_even
    }

    /// A root as a weight of the even part.
    pub fn root_weight(&self, root: &[Entry]) -> Result<Vec<Entry>> {
        check_len(self.rank(), root.len())?;
        self.data.to_even.vec_mul(root)
    }

    /// The invariant form on the simple roots.
    pub fn gram(&self) -> &[Vec<Rational>] {
        &self.data.gram
    }

    /// The invariant form on roots.
    pub fn form(&self, v: &[Entry], w: &[Entry]) -> Rational {
        let mut s = Rational::ZERO;
        for (i, &x) in v.iter().enumerate().filter(|&(_, &x)| x != 0) {
            for (j, &y) in w.iter().enumerate().filter(|&(_, &y)| y != 0) {
                s = s.add(&self.data.gram[i][j].mul(&Rational::from(Integer::from(x) * Integer::from(y))));
            }
        }
        s
    }

    /// The Cartan matrix of the distinguished system. As for [`Group`], row
    /// `i` holds the labels of the simple root `α_i`: the entry `(i, j)` is
    /// `α_i(h_j)`. (The Dictionary prints the transpose.)
    pub fn cartan(&self) -> Vec<Vec<Rational>> {
        self.distinguished().cartan(self)
    }

    /// The Kac–Dynkin labels as linear functions of a weight: `a_i` is row
    /// `i` times the weight.
    pub fn label_rows(&self) -> &[Vec<Rational>] {
        &self.data.labels
    }
}

/// Largest `m + n` accepted for the classical families.
const MAX_SIZE: usize = 40;

/// The factor `c` in `a_i = c (λ, α_i)`: `2/(α_i, α_i)`, or 1 for an
/// isotropic root.
pub(crate) fn label_factor(norm: &Rational) -> Rational {
    if norm.is_zero() { Rational::ONE } else { Rational::from(2).div(norm).expect("non-zero") }
}

impl PartialEq for SuperAlgebra {
    fn eq(&self, other: &Self) -> bool {
        self.data.family == other.data.family && self.data.charge_unit == other.data.charge_unit
    }
}

impl Eq for SuperAlgebra {}

fn family_name(f: &Family) -> String {
    match f {
        Family::Sl { m, n } => format!("sl({m}|{n})"),
        Family::Osp { m, n } => format!("osp({m}|{})", 2 * n),
        Family::D21 { alpha } => format!("D(2,1;{alpha})"),
        Family::F4 => "F(4)".into(),
        Family::G3 => "G(3)".into(),
    }
}

impl fmt::Display for SuperAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&family_name(&self.data.family))
    }
}

impl fmt::Debug for SuperAlgebra {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// Parse `sl(2|1)`, `osp(3|2)`, `D(2,1;1/2)`, `F(4)`, `G(3)`, or Kac's names
/// `A(m,n)`, `B(m,n)`, `C(n)`, `D(m,n)`.
impl FromStr for SuperAlgebra {
    type Err = LieError;
    fn from_str(s: &str) -> Result<SuperAlgebra> {
        let bad = || LieError::InvalidArgument(format!("Unknown superalgebra {s:?}; write for example sl(2|1), osp(3|2), D(2,1;1/2), F(4) or G(3)."));
        let t: String = s.chars().filter(|c| !c.is_whitespace()).collect();
        let (name, args) = t.strip_suffix(')').and_then(|t| t.split_once('(')).ok_or_else(bad)?;
        let nums = |sep: char| -> Result<Vec<usize>> { args.split(sep).map(|x| x.parse::<usize>().map_err(|_| bad())).collect() };
        if let ("D", Some((l, alpha))) = (name, args.split_once(';')) {
            if l != "2,1" {
                return Err(bad());
            }
            let (n, d) = alpha.split_once('/').unwrap_or((alpha, "1"));
            let int = |x: &str| x.parse::<Entry>().map_err(|_| bad());
            let alpha = Rational::new(int(n)?.into(), int(d)?.into())?;
            return SuperAlgebra::new(Family::D21 { alpha });
        }
        let small = |v: &[usize]| if v.iter().all(|&x| x <= 2 * MAX_SIZE) { Ok(()) } else { invalid(format!("{t} is too large.")) };
        let v = nums(if matches!(name, "sl" | "osp") { '|' } else { ',' })?;
        small(&v)?;
        match (name, v.as_slice()) {
            ("sl", &[m, n]) => SuperAlgebra::sl(m, n),
            ("osp", &[m, n]) => SuperAlgebra::osp(m, n),
            ("A", &[m, n]) if m == n => {
                invalid(format!("A({m},{m}) is the quotient of sl({0}|{0}) by its centre; use sl({0}|{0}), whose modules of charge 0 are those of A({m},{m}).", m + 1))
            }
            ("A", &[m, n]) => SuperAlgebra::sl(m + 1, n + 1),
            ("B", &[m, n]) => SuperAlgebra::osp(2 * m + 1, 2 * n),
            ("C", &[n]) if n >= 2 => SuperAlgebra::osp(2, 2 * n - 2),
            ("D", &[m, n]) if m >= 2 => SuperAlgebra::osp(2 * m, 2 * n),
            ("F", &[4]) => SuperAlgebra::new(Family::F4),
            ("G", &[3]) => SuperAlgebra::new(Family::G3),
            _ => Err(bad()),
        }
    }
}

#[cfg(test)]
mod tests;
