//! Exact linear algebra over ℚ and ℤ for the construction of
//! representations: incremental row spaces with coordinates, and lattice
//! (Hermite normal form) bases.

use crate::integer::Integer;
use crate::rational::Rational;

/// The row space of a growing list of integer vectors, kept in reduced row
/// echelon form over ℚ. Vectors are added one at a time; only independent
/// ones are kept, and any vector of the span can be written in terms of the
/// kept ones.
#[derive(Clone, Debug)]
pub struct RowSpace {
    width: usize,
    /// Reduced rows: (pivot column, row with 1 at the pivot, the row as a
    /// combination of the kept vectors).
    rows: Vec<(usize, Vec<Rational>, Vec<Rational>)>,
}

impl RowSpace {
    /// An empty row space of vectors of length `width`.
    pub fn new(width: usize) -> RowSpace {
        RowSpace { width, rows: Vec::new() }
    }

    /// Number of kept (independent) vectors.
    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    /// Reduce `v` against the current rows: returns the remainder and the
    /// combination of kept vectors that was subtracted.
    fn reduce(&self, v: &[Integer]) -> (Vec<Rational>, Vec<Rational>) {
        assert_eq!(v.len(), self.width, "vector of the wrong length");
        let mut rem: Vec<Rational> = v.iter().map(|x| Rational::from(x.clone())).collect();
        let mut comb = vec![Rational::ZERO; self.rows.len()];
        for (p, row, c) in &self.rows {
            let f = rem[*p].clone();
            if f.is_zero() {
                continue;
            }
            for (x, y) in rem.iter_mut().zip(row) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
            for (x, y) in comb.iter_mut().zip(c) {
                if !y.is_zero() {
                    *x = x.add(&f.mul(y));
                }
            }
        }
        (rem, comb)
    }

    /// Add `v` if it is independent of the kept vectors; returns whether it
    /// was kept.
    pub fn try_add(&mut self, v: &[Integer]) -> bool {
        let (rem, comb) = self.reduce(v);
        let Some(p) = rem.iter().position(|x| !x.is_zero()) else {
            return false;
        };
        let k = self.rows.len();
        // The new row: (v - comb·kept) / rem[p], expressed in kept vectors.
        let piv = rem[p].clone();
        let row: Vec<Rational> = rem.iter().map(|x| x.div(&piv).unwrap()).collect();
        let mut c: Vec<Rational> = comb.iter().map(|x| x.neg().div(&piv).unwrap()).collect();
        c.push(Rational::ONE.div(&piv).unwrap());
        // Keep the form reduced: clear column p in the other rows.
        for (_, r, rc) in &mut self.rows {
            rc.push(Rational::ZERO);
            let f = r[p].clone();
            if f.is_zero() {
                continue;
            }
            for (x, y) in r.iter_mut().zip(&row) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
            for (x, y) in rc.iter_mut().zip(&c) {
                if !y.is_zero() {
                    *x = x.sub(&f.mul(y));
                }
            }
        }
        debug_assert_eq!(c.len(), k + 1);
        self.rows.push((p, row, c));
        true
    }

    /// The coefficients `x` with `v = Σ x_k·kept_k`, or `None` if `v` is not
    /// in the span.
    pub fn coords(&self, v: &[Integer]) -> Option<Vec<Rational>> {
        let (rem, comb) = self.reduce(v);
        rem.iter().all(Rational::is_zero).then_some(comb)
    }

    /// Like [`RowSpace::coords`], but the coefficients must be integers.
    pub fn integer_coords(&self, v: &[Integer]) -> Option<Vec<Integer>> {
        self.coords(v)?.iter().map(Rational::to_integer).collect()
    }
}

impl RowSpace {
    /// The pivot columns of the kept vectors (a set of columns on which they
    /// are independent).
    pub fn pivots(&self) -> Vec<usize> {
        self.rows.iter().map(|r| r.0).collect()
    }

    /// A basis of the vectors orthogonal to every kept vector, that is the
    /// solutions `x` of `M x = 0` when the kept vectors are the rows of
    /// `M`. Each basis vector is a primitive integer vector with a 1 (before
    /// scaling) at one free column and 0 at the others, so the basis is in
    /// echelon form.
    pub fn kernel(&self) -> Vec<Vec<Integer>> {
        let pivots = self.pivots();
        let mut out = Vec::new();
        for free in (0..self.width).filter(|c| !pivots.contains(c)) {
            // x_free = 1, x_pivot = -R[free] for each reduced row R.
            let mut x = vec![Rational::ZERO; self.width];
            x[free] = Rational::ONE;
            for (p, row, _) in &self.rows {
                x[*p] = row[free].neg();
            }
            out.push(primitive(&x));
        }
        out
    }
}

/// The primitive integer vector (positive multiple, coprime entries) on the
/// line of a non-zero rational vector.
pub fn primitive(x: &[Rational]) -> Vec<Integer> {
    let mut den = Integer::ONE;
    for v in x {
        let g = den.gcd(v.denom());
        den = (&den * v.denom()).div_trunc(&g).unwrap();
    }
    let ints: Vec<Integer> = x.iter().map(|v| (v.numer() * &den).div_trunc(v.denom()).unwrap()).collect();
    let g = ints.iter().fold(Integer::ZERO, |g, v| g.gcd(v));
    if g.is_zero() || g.is_one() { ints } else { ints.iter().map(|v| v.div_trunc(&g).unwrap()).collect() }
}

/// A basis of the null space `{x : M x = 0}` of an integer matrix given by
/// its rows (each of length `width`), as primitive integer vectors in
/// echelon form (see [`RowSpace::kernel`]).
pub fn kernel(rows: &[Vec<Integer>], width: usize) -> Vec<Vec<Integer>> {
    let mut space = RowSpace::new(width);
    for r in rows {
        space.try_add(r);
    }
    space.kernel()
}

/// Row reduction modulo the prime `2^31 - 1`, to find independent vectors
/// quickly: vectors independent modulo a prime are independent over ℚ (the
/// converse can fail, rarely; callers fall back to [`RowSpace`]).
#[derive(Clone, Debug)]
pub struct ModRowSpace {
    rows: Vec<(usize, Vec<u64>)>,
}

const PRIME: u64 = 2_147_483_647;

fn mod_p(x: &Integer) -> u64 {
    match x.to_i64() {
        Some(v) => v.rem_euclid(PRIME as i64) as u64,
        None => x.modulo(&Integer::from(PRIME as i64)).unwrap().to_i64().unwrap() as u64,
    }
}

fn inv_mod(a: u64) -> u64 {
    // a^(p-2) mod p
    let (mut base, mut exp, mut acc) = (a % PRIME, PRIME - 2, 1u64);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = acc * base % PRIME;
        }
        base = base * base % PRIME;
        exp >>= 1;
    }
    acc
}

impl ModRowSpace {
    /// An empty row space.
    pub fn new() -> ModRowSpace {
        ModRowSpace { rows: Vec::new() }
    }

    /// Number of kept vectors.
    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    /// Add `v` if it is independent (modulo the prime) of the kept vectors.
    pub fn try_add(&mut self, v: &[Integer]) -> bool {
        let mut r: Vec<u64> = v.iter().map(mod_p).collect();
        for (p, row) in &self.rows {
            let f = r[*p];
            if f == 0 {
                continue;
            }
            for (x, y) in r.iter_mut().zip(row) {
                if *y != 0 {
                    *x = (*x + PRIME - f * y % PRIME) % PRIME;
                }
            }
        }
        let Some(p) = r.iter().position(|&x| x != 0) else { return false };
        let inv = inv_mod(r[p]);
        for x in r.iter_mut() {
            *x = *x * inv % PRIME;
        }
        self.rows.push((p, r));
        true
    }
}

impl Default for ModRowSpace {
    fn default() -> Self {
        Self::new()
    }
}

/// Fast integer coordinates with respect to independent integer vectors
/// `b_1..b_m`, for vectors known to lie in their span: only the pivot
/// columns are used, through `D·B_P^{-1}` with a common denominator `D`.
#[derive(Clone, Debug)]
pub struct Coordinates {
    pivots: Vec<usize>,
    /// `D · B_P^{-1}`, an `m × m` integer matrix.
    adj: Vec<Vec<Integer>>,
    denom: Integer,
}

impl Coordinates {
    /// Prepare coordinates for the (independent) `basis` vectors.
    pub fn new(basis: &[Vec<Integer>]) -> Option<Coordinates> {
        let m = basis.len();
        let width = basis.first().map_or(0, Vec::len);
        let mut space = RowSpace::new(width);
        for b in basis {
            if !space.try_add(b) {
                return None;
            }
        }
        let pivots = space.pivots();
        // Invert the m × m matrix B_P over Q (rows = basis vectors).
        let mut a: Vec<Vec<Rational>> = basis.iter().map(|b| pivots.iter().map(|&p| Rational::from(b[p].clone())).collect()).collect();
        let mut inv: Vec<Vec<Rational>> = (0..m).map(|i| (0..m).map(|j| if i == j { Rational::ONE } else { Rational::ZERO }).collect()).collect();
        for col in 0..m {
            let piv = (col..m).find(|&r| !a[r][col].is_zero())?;
            a.swap(col, piv);
            inv.swap(col, piv);
            let d = a[col][col].clone();
            for x in a[col].iter_mut().chain(inv[col].iter_mut()) {
                *x = x.div(&d).unwrap();
            }
            for r in 0..m {
                if r == col || a[r][col].is_zero() {
                    continue;
                }
                let f = a[r][col].clone();
                let (pa, pi) = (a[col].clone(), inv[col].clone());
                for (x, y) in a[r].iter_mut().zip(&pa) {
                    *x = x.sub(&f.mul(y));
                }
                for (x, y) in inv[r].iter_mut().zip(&pi) {
                    *x = x.sub(&f.mul(y));
                }
            }
        }
        // v = x·B  ⇒  v_P = x·B_P  ⇒  x = v_P·B_P^{-1}.
        let mut denom = Integer::ONE;
        for x in inv.iter().flatten() {
            let g = denom.gcd(x.denom());
            denom = (&denom * x.denom()).div_trunc(&g).unwrap();
        }
        let adj = inv
            .iter()
            .map(|row| row.iter().map(|x| (x.numer() * &denom).div_trunc(x.denom()).unwrap()).collect())
            .collect();
        Some(Coordinates { pivots, adj, denom })
    }

    /// The common denominator `D` of all coordinates of integer vectors in
    /// the span (up to a factor).
    pub fn denominator(&self) -> &Integer {
        &self.denom
    }

    /// `D` times the coordinates of `v` (assumed to lie in the span).
    pub fn scaled_coords(&self, v: &[Integer]) -> Vec<Integer> {
        let mut x = vec![Integer::ZERO; self.pivots.len()];
        for (k, &p) in self.pivots.iter().enumerate() {
            if v[p].is_zero() {
                continue;
            }
            for (xj, a) in x.iter_mut().zip(&self.adj[k]) {
                if !a.is_zero() {
                    *xj += &v[p] * a;
                }
            }
        }
        x
    }

    /// The integer coordinates of `v` (assumed to lie in the span), or
    /// `None` if they are not integers.
    pub fn integer_coords(&self, v: &[Integer]) -> Option<Vec<Integer>> {
        let x = self.scaled_coords(v);
        if self.denom.is_one() {
            return Some(x);
        }
        x.iter().map(|xj| if xj.rem_trunc(&self.denom).unwrap().is_zero() { Some(xj.div_trunc(&self.denom).unwrap()) } else { None }).collect()
    }
}

/// A basis of the lattice spanned by integer vectors (all of the same
/// length), in Hermite normal form: pivots positive, entries above each
/// pivot reduced into `0..pivot`.
pub fn lattice_basis(vectors: &[Vec<Integer>]) -> Vec<Vec<Integer>> {
    let Some(width) = vectors.first().map(Vec::len) else {
        return Vec::new();
    };
    let mut m: Vec<Vec<Integer>> = vectors.iter().filter(|v| v.iter().any(|x| !x.is_zero())).cloned().collect();
    let mut r = 0;
    for col in 0..width {
        loop {
            // The row (from r on) with the smallest non-zero entry in `col`.
            let best = (r..m.len()).filter(|&i| !m[i][col].is_zero()).min_by(|&a, &b| m[a][col].abs().cmp(&m[b][col].abs()));
            let Some(best) = best else { break };
            m.swap(r, best);
            let mut done = true;
            for i in r + 1..m.len() {
                if m[i][col].is_zero() {
                    continue;
                }
                let q = m[i][col].div_trunc(&m[r][col]).unwrap();
                let pivot_row = m[r].clone();
                for (x, y) in m[i].iter_mut().zip(&pivot_row) {
                    *x -= &q * y;
                }
                if !m[i][col].is_zero() {
                    done = false;
                }
            }
            if done {
                if m[r][col].is_negative() {
                    for x in m[r].iter_mut() {
                        *x = -&*x;
                    }
                }
                // Reduce the rows above into 0..pivot.
                for i in 0..r {
                    let q = floor_div(&m[i][col], &m[r][col]);
                    if !q.is_zero() {
                        let pivot_row = m[r].clone();
                        for (x, y) in m[i].iter_mut().zip(&pivot_row) {
                            *x -= &q * y;
                        }
                    }
                }
                r += 1;
                break;
            }
        }
        if r == m.len() {
            break;
        }
    }
    m.truncate(r);
    m
}

fn floor_div(a: &Integer, b: &Integer) -> Integer {
    let q = a.div_trunc(b).unwrap();
    if (&q * b) != *a && (a.is_negative() != b.is_negative()) { q - Integer::ONE } else { q }
}

/// Replace a lattice basis by one of the same lattice with shorter, less
/// skew vectors (LLL reduction). Every step adds an integer multiple of one
/// vector to another or swaps two vectors, exactly; floating point only
/// decides which steps to take, so it can affect the quality of the result
/// but not the lattice.
pub fn reduce_basis(basis: &mut [Vec<Integer>]) {
    let n = basis.len();
    let float = |v: &[Integer]| -> Vec<f64> { v.iter().map(|x| x.to_i64().map_or(f64::MAX.sqrt() / 1e10, |y| y as f64)).collect() };
    let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
    // Gram-Schmidt vectors of rows 0..=k, computed as k advances.
    let mut star: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut norms: Vec<f64> = Vec::with_capacity(n);
    let mut k = 0;
    for _ in 0..200 * (n + 1) * (n + 1) {
        if k >= n {
            break;
        }
        star.truncate(k);
        norms.truncate(k);
        let mut last = 0.0;
        // Size reduction, repeated while large multiples are subtracted.
        for _ in 0..20 {
            let mut changed = false;
            let mut v = float(&basis[k]);
            for j in (0..k).rev() {
                let m = (dot(&v, &star[j]) / norms[j]).round();
                if m != 0.0 && m.abs() < 9e15 {
                    let c = Integer::from(m as i64);
                    let (head, tail) = basis.split_at_mut(k);
                    for (x, y) in tail[0].iter_mut().zip(&head[j]).filter(|(_, y)| !y.is_zero()) {
                        *x -= &c * y;
                    }
                    v = float(&basis[k]);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let mut v = float(&basis[k]);
        for j in 0..k {
            let m = dot(&v, &star[j]) / norms[j];
            if j + 1 == k {
                last = m;
            }
            for (x, y) in v.iter_mut().zip(&star[j]) {
                *x -= m * y;
            }
        }
        let norm = dot(&v, &v);
        if k > 0 && norm < (0.75 - last * last) * norms[k - 1] {
            basis.swap(k, k - 1);
            k -= 1;
        } else {
            star.push(v);
            norms.push(norm.max(f64::MIN_POSITIVE));
            k += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: &[i64]) -> Vec<Integer> {
        x.iter().map(|&a| Integer::from(a)).collect()
    }

    #[test]
    fn row_space_coordinates() {
        let mut s = RowSpace::new(3);
        assert!(s.try_add(&v(&[1, 2, 0])));
        assert!(s.try_add(&v(&[0, 2, 2])));
        assert!(!s.try_add(&v(&[1, 4, 2])));
        assert_eq!(s.rank(), 2);
        let c = s.coords(&v(&[2, 3, -1])).unwrap();
        assert_eq!(c, vec![Rational::from(2), Rational::new((-1).into(), 2.into()).unwrap()]);
        assert!(s.integer_coords(&v(&[2, 3, -1])).is_none());
        assert_eq!(s.integer_coords(&v(&[3, 8, 2])).unwrap(), v(&[3, 1]));
        assert!(s.coords(&v(&[0, 0, 1])).is_none());
    }

    #[test]
    fn row_space_many_vectors() {
        // Random-ish independent vectors: coordinates reproduce the vector.
        let vs: Vec<Vec<Integer>> = (0..6).map(|i| v(&[(i * 7 % 5) - 2, i * i - 3, 1 - i, (i * 3) % 4, 2])).collect();
        let mut s = RowSpace::new(5);
        let kept: Vec<Vec<Integer>> = vs.iter().filter(|x| s.try_add(x)).cloned().collect();
        for x in &vs {
            let c = s.coords(x).unwrap();
            for col in 0..5 {
                let mut sum = Rational::ZERO;
                for (k, y) in kept.iter().enumerate() {
                    sum = sum.add(&c[k].mul(&Rational::from(y[col].clone())));
                }
                assert_eq!(sum, Rational::from(x[col].clone()));
            }
        }
    }

    #[test]
    fn null_spaces() {
        // x + 2y - z = 0, 2x + 4y - 2z = 0: a plane, with basis in echelon form.
        let k = kernel(&[v(&[1, 2, -1]), v(&[2, 4, -2])], 3);
        assert_eq!(k, vec![v(&[-2, 1, 0]), v(&[1, 0, 1])]);
        // Fractions become primitive integer vectors: 2x + 3y = 0.
        assert_eq!(kernel(&[v(&[2, 3])], 2), vec![v(&[-3, 2])]);
        // Full rank: trivial kernel; no equations: everything.
        assert!(kernel(&[v(&[1, 0]), v(&[0, 1])], 2).is_empty());
        assert_eq!(kernel(&[], 2), vec![v(&[1, 0]), v(&[0, 1])]);
        // Every kernel vector solves the system.
        let m = vec![v(&[3, -1, 4, 1]), v(&[1, 5, -9, 2]), v(&[6, 5, 3, -5])];
        for x in kernel(&m, 4) {
            for r in &m {
                let dot = r.iter().zip(&x).fold(Integer::ZERO, |a, (p, q)| a + p * q);
                assert!(dot.is_zero());
            }
        }
    }

    #[test]
    fn modular_independence() {
        let mut s = ModRowSpace::new();
        assert!(s.try_add(&v(&[1, 2, 0])));
        assert!(s.try_add(&v(&[0, 2, 2])));
        assert!(!s.try_add(&v(&[1, 4, 2])));
        assert!(s.try_add(&v(&[0, 0, -7])));
        assert_eq!(s.rank(), 3);
        // A multiple of the prime is zero modulo it.
        let mut s = ModRowSpace::new();
        assert!(!s.try_add(&v(&[2_147_483_647, 0])));
    }

    #[test]
    fn fast_coordinates() {
        let basis = vec![v(&[1, 2, 0, 1]), v(&[0, 2, 2, 3])];
        let c = Coordinates::new(&basis).unwrap();
        assert_eq!(c.integer_coords(&v(&[3, 8, 2, 6])).unwrap(), v(&[3, 1]));
        assert!(c.integer_coords(&v(&[1, 3, 1, 2])).is_none()); // (1, 1/2)
        let c = Coordinates::new(&[v(&[2, 0]), v(&[0, 3])]).unwrap();
        assert_eq!(c.integer_coords(&v(&[4, -6])).unwrap(), v(&[2, -2]));
        assert!(c.integer_coords(&v(&[1, 0])).is_none());
        assert!(Coordinates::new(&[v(&[1, 1]), v(&[2, 2])]).is_none());
    }

    #[test]
    fn hermite_basis() {
        // 2Z ⊕ 3Z spanned redundantly.
        let b = lattice_basis(&[v(&[2, 0]), v(&[0, 3]), v(&[4, 6]), v(&[-2, 3])]);
        assert_eq!(b, vec![v(&[2, 0]), v(&[0, 3])]);
        // (6,4) and (4,6) span a lattice of index 20 in Z^2.
        let b = lattice_basis(&[v(&[6, 4]), v(&[4, 6])]);
        assert_eq!(b, vec![v(&[2, 8]), v(&[0, 10])]);
        // gcd behaviour: 6 and 10 span 2Z.
        assert_eq!(lattice_basis(&[v(&[6]), v(&[10])]), vec![v(&[2])]);
        assert_eq!(lattice_basis(&[v(&[0, 0])]), Vec::<Vec<Integer>>::new());
        assert_eq!(lattice_basis(&[v(&[0, -3]), v(&[0, 5])]), vec![v(&[0, 1])]);
    }

    #[test]
    fn reduced_bases() {
        let v = |x: &[i64]| -> Vec<Integer> { x.iter().map(|&y| Integer::from(y)).collect() };
        let original = vec![v(&[1, 0, 0, 12345]), v(&[0, 1, 0, 6789]), v(&[0, 0, 1, 1011]), v(&[1000, 2000, 3000, 1])];
        let mut b = original.clone();
        reduce_basis(&mut b);
        // The same lattice. It has three short directions; the volume forces
        // the last vector to be longer.
        assert_eq!(lattice_basis(&b), lattice_basis(&original));
        assert!(b[..3].iter().flatten().all(|x| x.abs() < Integer::from(50)), "{b:?}");
        assert!(b[3].iter().all(|x| x.abs() < Integer::from(3000)), "{b:?}");
        reduce_basis(&mut []);
    }
}
