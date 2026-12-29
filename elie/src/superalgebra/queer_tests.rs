use super::*;
use std::collections::BTreeMap;

fn q(n: usize) -> QueerAlgebra {
    QueerAlgebra::new(n).unwrap()
}

fn dual(l: &[Entry]) -> Vec<Entry> {
    l.iter().rev().map(|x| -x).collect()
}

fn dim(n: usize, l: &[Entry]) -> Integer {
    q(n).dim(&q(n).from_partition(l).unwrap()).unwrap()
}

/// Strict partitions with at most `n` parts, all at most `max`, padded with 0.
fn strict(n: usize, max: Entry) -> Vec<Vec<Entry>> {
    (0u32..1 << max)
        .filter(|s| s.count_ones() as usize <= n)
        .map(|s| {
            let mut l: Vec<Entry> = (1..=max).rev().filter(|i| s >> (i - 1) & 1 == 1).collect();
            l.resize(n, 0);
            l
        })
        .collect()
}

#[test]
fn coordinates() {
    let a = q(3);
    assert_eq!(a.even_part().to_string(), "A2T1");
    assert_eq!(a.from_partition(&[2, 1]).unwrap(), [1, 1, 3]);
    assert_eq!(a.to_partition(&[1, 1, 3]).unwrap(), [2, 1, 0]);
    assert_eq!(a.to_partition(&[1, 1, 0]).unwrap(), [1, 0, -1]);
    assert_eq!(a.to_partition(&[0, 0, -3]).unwrap(), [-1, -1, -1]);
    assert!(a.to_partition(&[1, 1, 1]).is_err());
    assert!(a.to_partition(&[1, 1]).is_err());
    assert!(a.from_partition(&[1, 1, 1, 1]).is_err());
    assert_eq!(q(1).even_part().to_string(), "T1");
    assert_eq!(q(1).to_partition(&[-4]).unwrap(), [-4]);
    assert!(QueerAlgebra::new(0).is_err() && QueerAlgebra::new(13).is_err());
}

#[test]
fn highest_weights() {
    let a = q(4);
    let w = |l: &[Entry]| a.from_partition(l).unwrap();
    for (l, finite) in [([3, 1, 0, 0], true), ([1, 1, 0, 0], false), ([2, 0, 0, -1], true), ([0, 0, -1, -1], false), ([0, 1, 0, 0], false), ([0, 0, 0, 0], true)] {
        assert_eq!(a.is_finite_dimensional(&w(&l)).unwrap(), finite, "{l:?}");
        assert_eq!(a.dim(&w(&l)).is_ok(), finite, "{l:?}");
    }
    assert!(a.is_typical(&w(&[4, 2, 1, 0])).unwrap());
    assert!(!a.is_typical(&w(&[4, 2, 0, 0])).unwrap());
    assert!(!a.is_typical(&w(&[4, 2, -1, -2])).unwrap());
    assert!(a.is_type_q(&w(&[4, 2, 1, 0])).unwrap());
    assert!(!a.is_type_q(&w(&[4, 2, 0, 0])).unwrap());
    assert_eq!(a.highest_weight_space_dim(&w(&[4, 2, 1, 0])).unwrap(), Integer::from(4));
}

#[test]
fn small_dimensions() {
    for n in 1..6usize {
        assert_eq!(dim(n, &[1]), Integer::from(2 * n), "the defining module");
        assert_eq!(dim(n, &[]), Integer::ONE);
        // V ⊗ V = 2 V(2).
        assert_eq!(dim(n, &[2]), Integer::from(2 * n * n));
        assert_eq!(q(n).sdim(&q(n).from_partition(&[1]).unwrap()).unwrap(), Integer::ZERO);
        if n > 1 {
            let theta = q(n).adjoint_weight();
            assert_eq!(q(n).dim(&theta).unwrap(), Integer::from(2 * n * n - 2));
            assert_eq!(q(n).adjoint().len(), 2);
        }
    }
    // q(1): every non-zero weight has a module of dimension 1|1.
    assert_eq!(dim(1, &[-7]), Integer::from(2));
}

/// `P_λ(1^n)` by the branching rule for one variable (Macdonald, III.8 and
/// III.(5.5')): `λ/μ` is a horizontal strip, with a factor 2 for each column
/// `j ≥ 1` without a box of the strip such that column `j+1` has one.
fn p_at_one(l: &[Entry], n: usize, seen: &mut HashMap<(Vec<Entry>, usize), Integer>) -> Integer {
    let l: Vec<Entry> = l.iter().copied().filter(|&x| x > 0).collect();
    if n == 0 || l.len() > n {
        return if l.is_empty() { Integer::ONE } else { Integer::ZERO };
    }
    if let Some(x) = seen.get(&(l.clone(), n)) {
        return x.clone();
    }
    let mut mus = vec![Vec::new()];
    for i in 0..l.len() {
        let below = l.get(i + 1).copied().unwrap_or(0);
        mus = mus.into_iter().flat_map(|m: Vec<Entry>| (below..=l[i]).map(move |x| [m.clone(), vec![x]].concat())).collect();
    }
    let mut total = Integer::ZERO;
    for m in mus {
        if m.windows(2).any(|w| w[0] == w[1] && w[0] != 0) {
            continue;
        }
        let boxed = |j: Entry| l.iter().zip(&m).any(|(&a, &b)| b < j && j <= a);
        let k = (1..l.first().copied().unwrap_or(0)).filter(|&j| !boxed(j) && boxed(j + 1)).count();
        total += p_at_one(&m, n - 1, seen) * Integer::from(1i64 << k);
    }
    seen.insert((l, n), total.clone());
    total
}

#[test]
fn schur_p_functions_by_tableaux() {
    let mut seen = HashMap::new();
    let mut count = 0;
    for (n, max) in [(1, 7), (2, 7), (3, 7), (4, 6), (5, 6), (6, 5)] {
        for l in strict(n, max) {
            assert_eq!(dim(n, &l), p_at_one(&l, n, &mut seen) * clifford_dim(&l), "q({n}) {l:?}");
            count += 1;
        }
    }
    assert!(count > 200);
}

#[test]
fn duals() {
    for n in 1..5 {
        for l in strict(n, 4) {
            let (a, b) = (dim(n, &l), dim(n, &dual(&l)));
            assert_eq!(a, b);
        }
    }
    // The same where Penkov's formula applies to both.
    assert_eq!(dim(3, &[4, 1, -2]), dim(3, &[2, -1, -4]));
    assert_eq!(dim(4, &[4, 3, 0, -2]), dim(4, &[2, 0, -3, -4]));
}

fn tensor(n: usize, a: &[Entry], b: &[Entry]) -> Vec<(Vec<Entry>, i64)> {
    let s = q(n);
    let x = |l: &[Entry]| Poly::x(&s.from_partition(l).unwrap());
    let t = s.tensor(&x(a), &x(b)).unwrap();
    let total = t.terms().fold(Integer::ZERO, |d, (v, c)| d + s.dim(v).unwrap() * c);
    assert_eq!(total, dim(n, a) * dim(n, b), "q({n}) {a:?} {b:?}");
    let mut out: Vec<_> = t.terms().map(|(v, c)| (s.to_partition(v).unwrap(), c.to_i64().unwrap())).collect();
    out.sort();
    out
}

#[test]
fn small_tensor_products() {
    // P_1 P_1 = P_2, P_1 P_2 = P_3 + P_21, P_1 P_21 = P_31.
    assert_eq!(tensor(3, &[1], &[1]), [(vec![2, 0, 0], 2)]);
    assert_eq!(tensor(3, &[1], &[2]), [(vec![2, 1, 0], 2), (vec![3, 0, 0], 2)]);
    assert_eq!(tensor(3, &[1], &[2, 1]), [(vec![3, 1, 0], 2)]);
    // V ⊗ V*: the adjoint module and the trivial one twice, all doubled.
    assert_eq!(tensor(3, &[1], &[0, 0, -1]), [(vec![0, 0, 0], 4), (vec![1, 0, -1], 2)]);
    assert_eq!(tensor(1, &[2], &[-2]), [(vec![0], 4)]);
    assert_eq!(tensor(2, &[3, 1], &[]), [(vec![3, 1], 1)]);
}

/// `V^{⊗k}` contains `V(λ)` `2^{k-⌈l/2⌉} g^λ` times, `g^λ` being the number of
/// standard shifted tableaux (Sergeev; hook formula of Schur).
#[test]
fn tensor_powers_of_the_defining_module() {
    let s = q(5);
    let v = Poly::x(&s.from_partition(&[1]).unwrap());
    let mut t = v.clone();
    for k in 2..=9i64 {
        t = s.tensor(&t, &v).unwrap();
        let shapes: Vec<_> = strict(5, k).into_iter().filter(|l| l.iter().sum::<Entry>() == k).collect();
        assert_eq!(t.len(), shapes.len());
        for l in shapes {
            let parts: Vec<Entry> = l.iter().copied().filter(|&x| x > 0).collect();
            let (mut num, mut den) = (Integer::factorial(k as u64), Integer::ONE);
            for (i, &x) in parts.iter().enumerate() {
                den *= Integer::factorial(x as u64);
                for &y in &parts[i + 1..] {
                    num *= Integer::from(x - y);
                    den *= Integer::from(x + y);
                }
            }
            let expected = num.div_trunc(&den).unwrap() * Integer::from(1i64 << k);
            let found = t.coef_of(&s.from_partition(&l).unwrap()).unwrap() * clifford_dim(&l);
            assert_eq!(found, expected, "{l:?}");
        }
    }
}

#[test]
fn tensor_dimensions() {
    for (n, max) in [(2, 4), (3, 4), (4, 3)] {
        let all = strict(n, max);
        for a in &all {
            for b in &all {
                let t = tensor(n, a, b);
                assert_eq!(t, tensor(n, b, a));
                let mut d: Vec<_> = tensor(n, &dual(a), &dual(b)).into_iter().map(|(l, c)| (dual(&l), c)).collect();
                d.sort();
                assert_eq!(t, d);
            }
        }
    }
}

#[test]
fn wrong_restrictions_are_refused() {
    let s = q(3);
    let x = |l: &[Entry]| Poly::x(&s.from_partition(l).unwrap());
    assert!(s.composition_factors(&x(&[1])).is_err(), "not divisible by the Clifford dimension");
    assert!(s.composition_factors(&x(&[1, 1])).is_err());
    let far = q(6).from_partition(&[300, 200, 100, -100, -200, -300]).unwrap();
    assert!(q(6).dim(&far).unwrap_err().to_string().contains("needs a sum"));
}

/// Finite-dimensional highest weights with components in `-max..=max`.
fn weights(n: usize, max: Entry) -> Vec<Vec<Entry>> {
    let mut out = vec![Vec::new()];
    for _ in 0..n {
        out = out.into_iter().flat_map(|l: Vec<Entry>| {
            let top = l.last().map_or(max, |&x| if x == 0 { 0 } else { x - 1 });
            (-max..=top).map(move |x| [&l[..], &[x]].concat()).collect::<Vec<_>>()
        }).collect();
    }
    out
}

/// `R_θ(λ)` with its multiplicity, for all θ.
fn upper(l: &[Entry]) -> Vec<(i64, Vec<Entry>)> {
    let z = |l: &[Entry]| l.iter().filter(|&&x| x == 0).count();
    let (core, p) = pairs(l);
    let mut out: Vec<_> = raised(&core, &p).unwrap().iter().map(|q| with_pairs(&core, q)).map(|m| (1 << ((z(l) - z(&m)) / 2), m)).collect();
    out.sort();
    out
}

/// Brundan, Examples 3.38 and 3.39.
#[test]
fn brundans_examples() {
    let sorted = |v: &[(i64, &[Entry])]| {
        let mut v: Vec<_> = v.iter().map(|(c, l)| (*c, l.to_vec())).collect();
        v.sort();
        v
    };
    assert_eq!(upper(&[5, 3, 2, 1, 0, 0, -1, -4, -6]), sorted(&[(1, &[5, 3, 2, 1, 0, 0, -1, -4, -6]), (1, &[7, 5, 3, 2, 0, 0, -4, -6, -7]), (2, &[8, 5, 3, 2, 1, -1, -4, -6, -8]), (2, &[8, 7, 5, 3, 2, -4, -6, -7, -8])]));
    assert_eq!(upper(&[5, 3, 2, 1, 0, 0, 0, -1, -4, -6]), sorted(&[(1, &[5, 3, 2, 1, 0, 0, 0, -1, -4, -6]), (1, &[7, 5, 3, 2, 0, 0, 0, -4, -6, -7]), (2, &[9, 5, 3, 2, 1, 0, -1, -4, -6, -9]), (2, &[9, 7, 5, 3, 2, 0, -4, -6, -7, -9])]));
    assert_eq!(upper(&[0, 0]), sorted(&[(1, &[0, 0]), (2, &[1, -1])]));
    assert_eq!(upper(&[0, 0, 0]), sorted(&[(1, &[0, 0, 0]), (2, &[2, 0, -2])]));
    assert_eq!(upper(&[0, 0, 0, 0]), sorted(&[(1, &[0, 0, 0, 0]), (2, &[1, 0, 0, -1]), (2, &[3, 0, 0, -3]), (4, &[3, 1, -1, -3])]));
    assert_eq!(upper(&[1, 0, 0, -1]), sorted(&[(1, &[1, 0, 0, -1]), (1, &[2, 0, 0, -2]), (2, &[3, 1, -1, -3]), (2, &[3, 2, -2, -3])]));
}

/// Characters are positive, contain the highest weight as often as the
/// Clifford module says, and give `E(λ)` non-negative factors; duals agree.
#[test]
fn atypical_characters_are_consistent() {
    for (n, max) in [(2, 6), (3, 5), (4, 4), (5, 3), (6, 3)] {
        let s = q(n);
        for l in weights(n, max) {
            let v = s.from_partition(&l).unwrap();
            let b = s.branch(&v).unwrap();
            assert!(b.terms().all(|(_, c)| c.is_positive()), "{l:?}");
            assert_eq!(b.coef_of(&v).unwrap(), clifford_dim(&l), "{l:?}");
            assert_eq!(dim(n, &l), dim(n, &dual(&l)), "{l:?}");
            // L(λ) is a quotient of E(λ): the difference is a module.
            let mut e = PolyAccumulator::new(n);
            for (x, c) in euler(&l).unwrap() {
                e.add_term(&s.from_partition(&x).unwrap(), &(&c * &clifford_dim(&l)));
            }
            s.composition_factors(&e.into_poly().sub(&b).unwrap()).unwrap();
        }
    }
}

#[test]
fn mixed_tensor_products() {
    // The trivial module, the adjoint, and what is left of V(2) ⊗ V(2)*.
    for n in 2..6 {
        let mut low = vec![0; n];
        low[n - 1] = -2;
        let t = tensor(n, &[2], &low);
        assert!(t.len() >= 2 && t.last().unwrap().0[0] == 2, "{t:?}");
    }
    // (V ⊗ V*)^{⊗2} in two orders.
    let s = q(4);
    let x = |l: &[Entry]| Poly::x(&s.from_partition(l).unwrap());
    let (v, d) = (x(&[1]), x(&[0, 0, 0, -1]));
    let t = |a: &Poly, b: &Poly| s.tensor(a, b).unwrap();
    assert_eq!(t(&t(&v, &d), &t(&v, &d)), t(&t(&v, &v), &t(&d, &d)));
}

// ---- comparison with explicit matrices ----

const P: u64 = (1 << 31) - 1;

/// A vector of `V^{⊗a} ⊗ V*^{⊗b}`: coefficients mod `P` by basis tensor. A
/// factor is `2i + parity`.
type Tensor = BTreeMap<Vec<usize>, u64>;

/// The element `E_ij` of `q(n)`, or its odd partner, on a tensor.
fn act(a: usize, i: usize, j: usize, odd: bool, v: &Tensor) -> Tensor {
    let mut out = Tensor::new();
    for (t, &c) in v {
        let mut negative = false;
        for k in 0..t.len() {
            let parity = t[k] & 1;
            let (from, to) = if k < a { (j, i) } else { (i, j) };
            if t[k] >> 1 == from {
                let mut u = t.clone();
                u[k] = 2 * to + if odd { 1 - parity } else { parity };
                // (x f)(v) = -(-1)^{|x||f|} f(x v) on V*.
                let minus = (odd && negative) ^ (k >= a && !(odd && parity == 1));
                let x = out.entry(u).or_insert(0);
                *x = (*x + if minus { P - c } else { c }) % P;
            }
            negative ^= parity == 1;
        }
    }
    out.retain(|_, c| *c != 0);
    out
}

fn inverse(x: u64) -> u64 {
    let (mut r, mut b, mut e) = (1, x, P - 2);
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % P;
        }
        b = b * b % P;
        e >>= 1;
    }
    r
}

/// Independent vectors in echelon form, by leading basis tensor.
#[derive(Default)]
struct Span(BTreeMap<Vec<usize>, Tensor>);

impl Span {
    /// Subtract rows until no key of `v` leads one.
    fn reduce(&self, mut v: Tensor) -> Tensor {
        let mut next = v.keys().next().cloned();
        while let Some(t) = next {
            if let (Some(&c), Some(row)) = (v.get(&t), self.0.get(&t)) {
                for (u, &x) in row {
                    let y = v.entry(u.clone()).or_insert(0);
                    *y = (*y + (P - c) * x) % P;
                }
                v.retain(|_, c| *c != 0);
            }
            next = v.range((std::ops::Bound::Excluded(t), std::ops::Bound::Unbounded)).next().map(|(u, _)| u.clone());
        }
        v
    }

    fn insert(&mut self, mut v: Tensor) -> bool {
        while let Some((t, &c)) = v.first_key_value() {
            let t = t.clone();
            let Some(row) = self.0.get(&t) else {
                let d = inverse(c);
                v.values_mut().for_each(|x| *x = *x * d % P);
                self.0.insert(t, v);
                return true;
            };
            for (u, &x) in row {
                let y = v.entry(u.clone()).or_insert(0);
                *y = (*y + (P - c) * x) % P;
            }
            v.retain(|_, c| *c != 0);
        }
        false
    }
}

/// Dimensions of the irreducible quotient of the module generated by a
/// highest weight vector of weight `l` in `V^{⊗a} ⊗ V*^{⊗b}`, and of its
/// highest weight space. (The quotient is by the vectors from which no
/// raising leads to a non-zero highest weight vector; the highest weight
/// space may hold several copies of the Clifford module.)
fn generated(n: usize, l: &[Entry], a: usize, b: usize) -> (usize, usize) {
    let weight = |t: &[usize]| {
        let mut w = vec![0; n];
        t.iter().enumerate().for_each(|(k, x)| w[x >> 1] += if k < a { 1 } else { -1 });
        w
    };
    let k = a + b;
    let basis: Vec<Vec<usize>> = (0..(2 * n).pow(k as u32))
        .map(|x| (0..k).map(|i| x / (2 * n).pow(i as u32) % (2 * n)).collect::<Vec<_>>())
        .filter(|t| weight(t) == l && t.iter().sum::<usize>() % 2 == 0)
        .collect();
    // The kernel of the raising operators: eliminate on the images, tagged
    // by operator, followed by the vector itself.
    let mut rows = Span::default();
    let mut found = Tensor::new();
    for t in &basis {
        let v = Tensor::from([(t.clone(), 1)]);
        let mut row = Tensor::new();
        for i in 0..n.saturating_sub(1) {
            for odd in [false, true] {
                row.extend(act(a, i, i + 1, odd, &v).into_iter().map(|(u, c)| ([vec![2 * i + odd as usize], u].concat(), c)));
            }
        }
        row.insert([vec![2 * n], t.clone()].concat(), 1);
        rows.insert(row);
    }
    for (m, row) in rows.0.values().filter(|r| r.first_key_value().unwrap().0[0] == 2 * n).enumerate() {
        for (u, c) in row {
            let x = found.entry(u[1..].to_vec()).or_insert(0);
            *x = (*x + c * (12345 + 678 * m as u64 * m as u64)) % P;
        }
    }
    assert!(!found.is_empty(), "no highest weight vector {l:?}");
    let mut spans: BTreeMap<Vec<Entry>, Span> = BTreeMap::new();
    let mut todo = vec![found];
    let mut top = Span::default();
    while let Some(v) = todo.pop() {
        if !v.is_empty() && top.insert(v.clone()) {
            todo.extend((0..n).map(|i| act(a, i, i, true, &v)));
        }
    }
    let hw = top.0.len();
    spans.insert(l.to_vec(), top);
    // `images[w]` gives coordinates in the quotient: each row is a vector of
    // the module (keys starting with 0) minus its coordinates (keys 1).
    let tagged = |v: &Tensor| -> Tensor { v.iter().map(|(t, &c)| ([&[0], &t[..]].concat(), c)).collect() };
    let mut images: BTreeMap<Vec<Entry>, Span> = BTreeMap::new();
    // Lexicographically larger weights are complete before smaller ones.
    let mut total = 0;
    while let Some((w, s)) = spans.pop_last() {
        let raise = |i: usize, by: Entry| {
            let mut u = w.clone();
            u[i] += by;
            u[i + 1] -= by;
            u
        };
        // Coordinates in the quotient, before choosing independent ones.
        let mut image = Vec::new();
        for (m, v) in s.0.values().enumerate() {
            let mut c = Tensor::new();
            if w == l {
                c.insert(vec![1, m], 1);
            }
            for i in 0..n.saturating_sub(1) {
                let Some(above) = images.get(&raise(i, 1)) else { continue };
                for odd in [false, true] {
                    let x = above.reduce(tagged(&act(a, i, i + 1, odd, v)));
                    c.extend(x.into_iter().map(|(t, x)| {
                        assert_eq!(t[0], 1, "not in the module");
                        ([&[1, 2 * i + odd as usize], &t[1..]].concat(), x)
                    }));
                }
            }
            image.push(c);
        }
        let mut independent = Span::default();
        image.iter().for_each(|c| {
            independent.insert(c.clone());
        });
        total += independent.0.len();
        // The pivots are coordinates that determine the others.
        let pivots: BTreeMap<_, _> = independent.0.keys().enumerate().map(|(k, t)| (t, k)).collect();
        let mut here = Span::default();
        for (v, c) in s.0.values().zip(&image) {
            let mut row = tagged(v);
            row.extend(c.iter().filter_map(|(t, &x)| pivots.get(t).map(|&k| (vec![1, k], P - x))));
            here.insert(row);
        }
        images.insert(w.clone(), here);
        for v in s.0.values() {
            for i in 0..n.saturating_sub(1) {
                for odd in [false, true] {
                    let x = act(a, i + 1, i, odd, v);
                    if !x.is_empty() {
                        spans.entry(raise(i, -1)).or_default().insert(x);
                    }
                }
            }
        }
    }
    (total, hw)
}

/// The quotient is a sum of copies of the irreducible module, as many as its
/// highest weight space holds.
#[test]
fn characters_match_explicit_modules() {
    let cases: &[(usize, &[Entry], usize, usize)] = &[
        (1, &[3], 3, 0),
        (2, &[1, 0], 1, 0),
        (2, &[2, 0], 2, 0),
        (2, &[2, 1], 3, 0),
        (2, &[3, 0], 3, 0),
        (2, &[3, 1], 4, 0),
        (2, &[3, 2], 5, 0),
        (2, &[2, -1], 2, 1),
        (2, &[3, -1], 3, 1),
        (2, &[1, -3], 1, 3),
        (2, &[0, -2], 0, 2),
        (3, &[2, 0, 0], 2, 0),
        (3, &[2, 1, 0], 3, 0),
        (3, &[3, 0, 0], 3, 0),
        (3, &[3, 1, 0], 4, 0),
        (3, &[2, 0, -1], 2, 1),
        (3, &[0, -1, -2], 0, 3),
        (4, &[2, 1, 0, 0], 3, 0),
        // Atypical, with both signs.
        (2, &[1, -1], 1, 1),
        (2, &[2, -2], 2, 2),
        (2, &[3, -3], 3, 3),
        (3, &[1, 0, -1], 1, 1),
        (3, &[2, 0, -2], 2, 2),
        (3, &[2, 1, -1], 3, 1),
        (3, &[2, 1, -2], 3, 2),
        (4, &[1, 0, 0, -1], 1, 1),
        (4, &[2, 0, 0, -1], 2, 1),
        (4, &[2, 0, 0, -2], 2, 2),
        (4, &[2, 1, 0, -1], 3, 1),
        (5, &[1, 0, 0, 0, -1], 1, 1),
    ];
    compare(cases);
}

/// Larger cases (two minutes), for `cargo test --release -p elie explicit -- --ignored`.
#[test]
#[ignore = "slow without optimisation"]
fn characters_match_larger_explicit_modules() {
    compare(&[(3, &[3, 0, -3], 3, 3), (4, &[2, 1, -1, -2], 3, 3)]);
}

fn compare(cases: &[(usize, &[Entry], usize, usize)]) {
    std::thread::scope(|s| {
        for &(n, l, a, b) in cases {
            s.spawn(move || {
                let t = std::time::Instant::now();
                let (total, hw) = generated(n, l, a, b);
                println!("q({n}) {l:?}: quotient {total}, top {hw}, formula {}, {:.1?}", dim(n, l), t.elapsed());
                assert_eq!(Integer::from(total) * clifford_dim(l), dim(n, l) * Integer::from(hw), "q({n}) {l:?}: {total}, {hw}");
            });
        }
    });
}
