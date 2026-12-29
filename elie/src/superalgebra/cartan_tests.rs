use super::*;
use crate::representation::Representation;
use crate::sparse::SparseMatrix;

// Explicit modules: tensor fields Λ(n) ⊗ V over the integers modulo P.

const P: u64 = 2_147_483_647;

fn residue(x: Entry) -> u64 {
    x.rem_euclid(P as Entry) as u64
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

type Square = Vec<Vec<u64>>;

fn square(m: &SparseMatrix) -> Square {
    let mut a = vec![vec![0; m.cols()]; m.rows()];
    m.triples().for_each(|(i, j, x)| a[i][j] = residue(x));
    a
}

fn product(a: &Square, b: &Square) -> Square {
    let n = a.len();
    let mut c = vec![vec![0; n]; n];
    for i in 0..n {
        for k in (0..n).filter(|&k| a[i][k] != 0) {
            for j in 0..n {
                c[i][j] = (c[i][j] + a[i][k] * b[k][j]) % P;
            }
        }
    }
    c
}

fn bracket(a: &Square, b: &Square) -> Square {
    let (x, y) = (product(a, b), product(b, a));
    x.iter().zip(&y).map(|(r, s)| r.iter().zip(s).map(|(u, v)| (u + P - v) % P).collect()).collect()
}

/// Rows in echelon form, by pivot.
#[derive(Clone, Default)]
struct Span(BTreeMap<usize, Vec<u64>>);

impl Span {
    fn reduce(&self, v: &mut [u64]) {
        for (&p, row) in &self.0 {
            let c = v[p];
            if c != 0 {
                v.iter_mut().zip(row).skip(p).for_each(|(x, y)| *x = (*x + (P - c) * y) % P);
            }
        }
    }

    fn insert(&mut self, mut v: Vec<u64>) -> bool {
        self.reduce(&mut v);
        let Some(p) = v.iter().position(|&x| x != 0) else { return false };
        let d = inverse(v[p]);
        v.iter_mut().for_each(|x| *x = *x * d % P);
        self.0.insert(p, v);
        true
    }
}

/// `Σ f_i D_i` with monomials: (coefficient, set of ξ, i).
type Field = Vec<(u64, u32, usize)>;

/// `ξ_a ξ_b` for sets, with its sign.
fn wedge(a: u32, b: u32) -> Option<(bool, u32)> {
    if a & b != 0 {
        return None;
    }
    let swaps: u32 = (0..32).filter(|i| b >> i & 1 == 1).map(|i| (a >> (i + 1)).count_ones()).sum();
    Some((swaps % 2 == 1, a | b))
}

/// `D_i ξ_a`.
fn derivative(i: usize, a: u32) -> Option<(bool, u32)> {
    (a >> i & 1 == 1).then(|| ((a & ((1 << i) - 1)).count_ones() % 2 == 1, a & !(1 << i)))
}

fn signed(negative: bool, c: u64) -> u64 {
    if negative { (P - c) % P } else { c }
}

/// The module of tensor fields of type `V`.
struct Fields {
    a: CartanAlgebra,
    /// Weights of `ξ_i` and of the basis of `V`.
    xi: Vec<Vec<Entry>>,
    v: Vec<Vec<Entry>>,
    /// Pairs of matrices of the same element of `g_0`: on the `ξ_i`, on `V`.
    pairs: Vec<(Square, Square)>,
}

impl Fields {
    fn new(a: &CartanAlgebra, weight: &[Entry]) -> Fields {
        let n = a.n;
        let r = a.zero.ss_rank();
        let g = Group::new(a.zero.components().to_vec(), 0);
        let mut one = vec![0; r];
        one[0] = 1;
        let (natural, module) = (Representation::new(&g, &one).unwrap(), Representation::new(&g, &weight[..r]).unwrap());
        assert_eq!(natural.dim(), n);
        let mut pairs: Vec<(Square, Square)> = Vec::new();
        for i in 0..r {
            pairs.push((square(natural.e(i).unwrap()), square(module.e(i).unwrap())));
            pairs.push((square(natural.f(i).unwrap()), square(module.f(i).unwrap())));
        }
        let want = if a.kind == CartanKind::H { n * (n - 1) / 2 } else { n * n - 1 };
        let mut span = Span::default();
        let mut found: Vec<(Square, Square)> = Vec::new();
        let mut queue: std::collections::VecDeque<_> = pairs.clone().into();
        while let Some((x, y)) = queue.pop_front() {
            if span.insert(x.concat()) {
                pairs[..2 * r].iter().for_each(|(u, w)| queue.push_back((bracket(u, &x), bracket(w, &y))));
                found.push((x, y));
            }
        }
        assert_eq!(found.len(), want);
        let with_trace = |w: &[Entry], t: Entry| if a.kind == CartanKind::W { [w, &[t]].concat() } else { w.to_vec() };
        let trace = weight.last().copied().unwrap();
        if a.kind == CartanKind::W {
            // The identity acts on V by the trace.
            let scalar = |k: usize, c: u64| (0..k).map(|i| (0..k).map(|j| if i == j { c } else { 0 }).collect()).collect::<Square>();
            found.push((scalar(n, 1), scalar(module.dim(), residue(trace))));
        }
        Fields { a: a.clone(), xi: natural.weights().iter().map(|w| with_trace(w, 1)).collect(), v: module.weights().iter().map(|w| with_trace(w, trace)).collect(), pairs: found }
    }

    /// A linear field `Σ m_{ji} ξ_j D_i` on `V`.
    fn on_v(&self, m: &Square) -> Square {
        // Solve m = Σ c_k x_k.
        let (n, k) = (self.a.n, self.pairs.len());
        let mut rows: Vec<Vec<u64>> = (0..n * n).map(|e| self.pairs.iter().map(|(x, _)| x[e / n][e % n]).chain([m[e / n][e % n]]).collect()).collect();
        let mut c = vec![0; k];
        let mut done = 0;
        for col in 0..k {
            let p = (done..rows.len()).find(|&p| rows[p][col] != 0).expect("independent");
            rows.swap(done, p);
            let d = inverse(rows[done][col]);
            rows[done].iter_mut().for_each(|x| *x = *x * d % P);
            let row = rows[done].clone();
            for (q, other) in rows.iter_mut().enumerate() {
                if q != done && other[col] != 0 {
                    let f = P - other[col];
                    other.iter_mut().zip(&row).for_each(|(x, y)| *x = (*x + f * y) % P);
                }
            }
            done += 1;
        }
        assert!(rows[done..].iter().all(|r| r[k] == 0), "not in g_0");
        (0..k).for_each(|i| c[i] = rows[i][k]);
        let d = self.v.len();
        let mut out = vec![vec![0; d]; d];
        for (c, (_, y)) in c.iter().zip(&self.pairs).filter(|(c, _)| **c != 0) {
            for (a, b) in out.iter_mut().flatten().zip(y.iter().flatten()) {
                *a = (*a + c * b) % P;
            }
        }
        out
    }

    fn dim(&self) -> usize {
        self.v.len() << self.a.n
    }

    /// The columns of the matrix of a field: `X(g ⊗ v) = X(g) ⊗ v +
    /// (-1)^{|X|} Σ (D_j f_i) g ⊗ E_{ji} v`.
    fn operator(&self, x: &Field) -> Vec<Vec<(usize, u64)>> {
        let (n, d) = (self.a.n, self.v.len());
        let odd = x[0].1.count_ones().is_multiple_of(2);
        // The matrices D_j f_i, by monomial.
        let mut linear: BTreeMap<u32, Square> = BTreeMap::new();
        for &(c, f, i) in x {
            for j in 0..n {
                if let Some((s, e)) = derivative(j, f) {
                    let m = linear.entry(e).or_insert_with(|| vec![vec![0; n]; n]);
                    m[j][i] = (m[j][i] + signed(s, c)) % P;
                }
            }
        }
        let linear: Vec<(u32, Square)> = linear.into_iter().filter(|(_, m)| m.iter().flatten().any(|&x| x != 0)).map(|(e, m)| (e, self.on_v(&m))).collect();
        let mut out = vec![Vec::new(); self.dim()];
        for g in 0..1u32 << n {
            for &(c, f, i) in x {
                if let Some((s, e)) = derivative(i, g)
                    && let Some((t, e)) = wedge(f, e)
                {
                    (0..d).for_each(|k| out[g as usize * d + k].push((e as usize * d + k, signed(s ^ t, c))));
                }
            }
            for (e, m) in &linear {
                if let Some((s, e)) = wedge(*e, g) {
                    for k in 0..d {
                        for l in (0..d).filter(|&l| m[l][k] != 0) {
                            out[g as usize * d + k].push((e as usize * d + l, signed(s ^ odd, m[l][k])));
                        }
                    }
                }
            }
        }
        out
    }

    /// The invariant form of `so(n)` on the span of the `ξ_i`.
    fn form(&self) -> Square {
        let n = self.a.n;
        // x^T J + J x = 0 for all x.
        let mut span = Span::default();
        for (x, _) in &self.pairs {
            for i in 0..n {
                for j in 0..n {
                    let mut row = vec![0; n * n];
                    for k in 0..n {
                        row[k * n + j] = (row[k * n + j] + x[k][i]) % P;
                        row[i * n + k] = (row[i * n + k] + x[k][j]) % P;
                    }
                    span.insert(row);
                }
            }
        }
        assert_eq!(span.0.len(), n * n - 1);
        let free = (0..n * n).find(|p| !span.0.contains_key(p)).unwrap();
        let mut v = vec![0; n * n];
        v[free] = 1;
        for (&p, row) in span.0.iter().rev() {
            let s = row.iter().zip(&v).skip(p + 1).fold(0, |s, (a, b)| (s + a * b) % P);
            v[p] = (P - s) % P;
        }
        v.chunks(n).map(<[u64]>::to_vec).collect()
    }

    /// A basis of the algebra, by degree; for `S~(n)` the first ones are
    /// `(1 - ξ_1..ξ_n) D_i`.
    fn algebra(&self) -> Vec<(Entry, Field)> {
        self.algebra_of(self.a.kind)
    }

    fn algebra_of(&self, kind: CartanKind) -> Vec<(Entry, Field)> {
        let n = self.a.n;
        let mut out: Vec<(Entry, Field)> = Vec::new();
        let degree = |f: u32| f.count_ones() as Entry - 1;
        let all = (1u32 << n) - 1;
        match kind {
            CartanKind::W => (0..=all).for_each(|f| (0..n).for_each(|i| out.push((degree(f), vec![(1, f, i)])))),
            CartanKind::S | CartanKind::SDeformed => {
                // D_i(f) D_j + D_j(f) D_i.
                for f in 0..=all {
                    for i in 0..n {
                        for j in 0..=i {
                            let x: Field = [(i, j), (j, i)].iter().filter_map(|&(a, b)| derivative(a, f).map(|(s, e)| (signed(s, 1), e, b))).collect();
                            if x.is_empty() || x.len() == 2 && x[0].1 == x[1].1 && x[0].2 == x[1].2 && (x[0].0 + x[1].0).is_multiple_of(P) {
                                continue;
                            }
                            let mut x = x;
                            if kind == CartanKind::SDeformed && degree(x[0].1) == -1 {
                                let more: Field = x.iter().map(|&(c, _, i)| (P - c, all, i)).collect();
                                x.extend(more);
                            }
                            out.push((f.count_ones() as Entry - 2, x));
                        }
                    }
                }
            }
            CartanKind::H => {
                let form = self.form();
                for f in (1..=all).filter(|f| *f != all) {
                    let mut x = Field::new();
                    for i in 0..n {
                        if let Some((s, e)) = derivative(i, f) {
                            (0..n).filter(|&j| form[i][j] != 0).for_each(|j| x.push((signed(s, form[i][j]), e, j)));
                        }
                    }
                    out.push((f.count_ones() as Entry - 2, x));
                }
            }
        }
        out
    }

    fn weight(&self, k: usize) -> Vec<Entry> {
        let (g, k) = (k / self.v.len(), k % self.v.len());
        let mut w = self.v[k].clone();
        (0..self.a.n).filter(|i| g >> i & 1 == 1).for_each(|i| w.iter_mut().zip(&self.xi[i]).for_each(|(a, b)| *a += b));
        w
    }

    /// A graded subspace as a module of `g_0`, with the degree counted from
    /// the top (or 0 for all, without grading).
    fn character(&self, pivots: impl Iterator<Item = usize> + Clone, graded: bool) -> Poly {
        let r = self.a.zero.rank();
        let degree = |k: usize| if graded { (k / self.v.len()).count_ones() as Entry } else { 0 };
        let top = pivots.clone().map(degree).max().unwrap();
        let mut acc = PolyAccumulator::new(r + 1);
        for k in pivots {
            let w = self.weight(k);
            if self.a.zero.is_dominant(&w) {
                acc.add_term(&[&w[..], &[top - degree(k)]].concat(), &Integer::ONE);
            }
        }
        rep::decomp(&self.a.graded_group(), &acc.into_poly()).unwrap()
    }
}

fn apply(m: &[Vec<(usize, u64)>], v: &[u64]) -> Vec<u64> {
    let mut out = vec![0; v.len()];
    for (k, &x) in v.iter().enumerate().filter(|(_, x)| **x != 0) {
        m[k].iter().for_each(|&(i, c)| out[i] = (out[i] + c * x) % P);
    }
    out
}

fn transpose(m: &[Vec<(usize, u64)>]) -> Vec<Vec<(usize, u64)>> {
    let mut out = vec![Vec::new(); m.len()];
    m.iter().enumerate().for_each(|(k, col)| col.iter().for_each(|&(i, c)| out[i].push((k, c))));
    out
}

/// The submodule generated by some vectors.
fn generate(operators: &[Vec<Vec<(usize, u64)>>], start: Vec<Vec<u64>>) -> Span {
    let mut span = Span::default();
    let mut queue = start;
    while let Some(v) = queue.pop() {
        if span.insert(v.clone()) {
            queue.extend(operators.iter().map(|m| apply(m, &v)));
        }
    }
    span
}

/// The operators satisfy the relations of the algebra: `[X, Y]` for basis
/// elements is again given by the formula.
#[test]
fn tensor_fields_are_modules() {
    for (name, v) in [("W(3)", vec![1, 0, 1]), ("W(2)", vec![2, 0]), ("S(3)", vec![1, 1]), ("H(5)", vec![1, 0])] {
        let f = Fields::new(&name.parse().unwrap(), &v);
        let algebra = f.algebra();
        // The field [X, Y] from its action on the ξ_i.
        let image = |x: &Field, g: u32| -> BTreeMap<u32, u64> {
            let mut out = BTreeMap::new();
            for &(c, a, i) in x {
                if let Some((s, e)) = derivative(i, g)
                    && let Some((t, e)) = wedge(a, e)
                {
                    let y = out.entry(e).or_insert(0);
                    *y = (*y + signed(s ^ t, c)) % P;
                }
            }
            out
        };
        for (dx, x) in algebra.iter().step_by(3) {
            for (dy, y) in algebra.iter().step_by(5) {
                let odd = dx % 2 != 0 && dy % 2 != 0;
                let mut z = Field::new();
                for i in 0..f.a.n {
                    for (first, second, negative) in [(y, x, false), (x, y, !odd)] {
                        for (g, c) in image(first, 1 << i) {
                            for (e, d) in image(second, g) {
                                z.push((signed(negative, c * d % P), e, i));
                            }
                        }
                    }
                }
                let (a, b) = (f.operator(x), f.operator(y));
                let c = if z.is_empty() { vec![Vec::new(); f.dim()] } else { f.operator(&z) };
                for k in (0..f.dim()).step_by(3) {
                    let mut unit = vec![0; f.dim()];
                    unit[k] = 1;
                    let (ab, ba) = (apply(&a, &apply(&b, &unit)), apply(&b, &apply(&a, &unit)));
                    let sum: Vec<u64> = ab.iter().zip(&ba).map(|(u, v)| if odd { (u + v) % P } else { (u + P - v) % P }).collect();
                    assert_eq!(sum, apply(&c, &unit), "{name} {x:?} {y:?}");
                }
            }
        }
    }
}

fn weights(a: &CartanAlgebra, max: Entry) -> Vec<Vec<Entry>> {
    let r = a.zero.rank();
    let mut out = Vec::new();
    let mut v = vec![0; r];
    loop {
        if a.kind == CartanKind::W {
            // Several traces for the same labels.
            let s: Entry = v[..r - 1].iter().enumerate().map(|(i, x)| x * (i as Entry + 1)).sum();
            if v[r - 1] == 0 {
                out.extend((-max - 1..=2).map(|t| [&v[..r - 1], &[s + t * a.n as Entry]].concat()));
            }
        } else {
            out.push(v.clone());
        }
        let Some(i) = v.iter().position(|&x| x < max) else { return out };
        v[i] += 1;
        v[..i].fill(0);
    }
}

/// `1 ⊗ V` generates the irreducible submodule of the tensor fields.
fn compare(name: &str, max: Entry, limit: usize) -> usize {
    let a: CartanAlgebra = name.parse().unwrap();
    let r = a.zero.rank();
    let mut atypical = 0;
    for v in weights(&a, max) {
        if rep::dim(&a.zero, &v).unwrap() > Integer::from(limit) {
            continue;
        }
        let f = Fields::new(&a, &v);
        let up: Vec<_> = f.algebra().iter().filter(|(d, _)| *d >= 1).map(|(_, x)| f.operator(x)).collect();
        let constants = (0..f.v.len()).map(|k| (0..f.dim()).map(|i| u64::from(i == k)).collect()).collect();
        let span = generate(&up, constants);
        let found = f.character(span.0.keys().copied(), true);
        let tops: Vec<_> = found.terms().filter(|(e, _)| e[r] == 0).collect();
        assert!(tops.len() == 1 && tops[0].1.is_one(), "{name} {v:?}: {found:?}");
        let top = tops[0].0[..r].to_vec();
        assert_eq!(found, a.graded_restriction(&top).unwrap(), "{name} {v:?} -> {top:?}");
        assert_eq!(a.dim(&top).unwrap(), Integer::from(span.0.len()));
        assert_eq!(a.is_typical(&top).unwrap(), span.0.len() == f.dim(), "{name} {v:?} -> {top:?}");
        atypical += !a.is_typical(&top).unwrap() as usize;
    }
    atypical
}

#[test]
fn characters_match_explicit_modules() {
    std::thread::scope(|t| {
        for (name, max, limit, least) in [("W(2)", 4, 6, 8), ("W(3)", 3, 10, 6), ("W(4)", 2, 10, 4), ("S(3)", 4, 15, 8), ("S(4)", 2, 10, 5), ("H(5)", 2, 14, 3), ("H(6)", 1, 6, 2)] {
            t.spawn(move || {
                let n = compare(name, max, limit);
                println!("{name}: {n} atypical");
                assert!(n >= least, "{name}: {n}");
            });
        }
    });
}

#[test]
#[ignore = "slow"]
fn larger_explicit_modules() {
    std::thread::scope(|t| {
        for (name, max, limit) in [("W(4)", 3, 35), ("W(5)", 1, 10), ("S(4)", 4, 35), ("S(5)", 2, 15), ("H(5)", 3, 35), ("H(6)", 2, 20), ("H(7)", 1, 8)] {
            t.spawn(move || println!("{name}: {} atypical", compare(name, max, limit)));
        }
    });
}

/// Irreducible modules of `W(4)`, submodules and quotients of tensor fields,
/// stay irreducible for `S~(4)`. A module in which a weight has multiplicity 1
/// is irreducible if the weight vector generates it, and the same holds for
/// the dual. The same test shows that `S(4)` is different.
#[test]
fn deformed_special_algebra() {
    let a: CartanAlgebra = "S~(4)".parse().unwrap();
    let w: CartanAlgebra = "W(4)".parse().unwrap();
    let mut seen = Vec::new();
    let mut reducible = 0;
    for v in weights(&w, 2) {
        if rep::dim(&w.zero, &v).unwrap() > Integer::from(10) {
            continue;
        }
        let f = Fields::new(&w, &v);
        let up: Vec<_> = f.algebra().iter().filter(|(d, _)| *d >= 1).map(|(_, x)| f.operator(x)).collect();
        let constants: Vec<Vec<u64>> = (0..f.v.len()).map(|k| (0..f.dim()).map(|i| u64::from(i == k)).collect()).collect();
        let n = generate(&up, constants);
        let deformed: Vec<_> = f.algebra_of(CartanKind::SDeformed).iter().map(|(_, x)| f.operator(x)).collect();
        let special: Vec<_> = f.algebra_of(CartanKind::S).iter().map(|(_, x)| f.operator(x)).collect();
        // All of the fields irreducible for W(4), but the weight is atypical
        // for sl(4): the density is lost, and with it irreducibility.
        let lost = n.0.len() == f.dim() && !a.is_typical(&v[..3]).unwrap();
        let mut parts = vec![(n.0.keys().copied().collect::<Vec<_>>(), true)];
        if n.0.len() < f.dim() {
            parts.push(((0..f.dim()).filter(|k| !n.0.contains_key(k)).collect(), false));
        }
        for (keys, is_sub) in parts {
            // The matrices on the submodule or on the quotient, in the basis
            // of the pivots.
            let position: HashMap<usize, usize> = keys.iter().enumerate().map(|(i, &k)| (k, i)).collect();
            let mut full = n.clone();
            // Fully reduced rows, so that coordinates can be read off.
            let pivots: Vec<usize> = full.0.keys().copied().collect();
            for &p in pivots.iter().rev() {
                let row = full.0[&p].clone();
                for (_, other) in full.0.range_mut(..p) {
                    let c = other[p];
                    if c != 0 {
                        other.iter_mut().zip(&row).for_each(|(x, y)| *x = (*x + (P - c) * y) % P);
                    }
                }
            }
            let restrict = |all: &[Vec<Vec<(usize, u64)>>]| -> Vec<Vec<Vec<(usize, u64)>>> {
                let image = |m: &Vec<Vec<(usize, u64)>>, k: usize| {
                    let v = if is_sub { full.0[&k].clone() } else { (0..f.dim()).map(|i| u64::from(i == k)).collect() };
                    let mut w = apply(m, &v);
                    if !is_sub {
                        full.reduce(&mut w);
                    }
                    w.iter().enumerate().filter(|(i, x)| **x != 0 && position.contains_key(i)).map(|(i, &x)| (position[&i], x)).collect()
                };
                all.iter().map(|m| keys.iter().map(|&k| image(m, k)).collect()).collect()
            };
            // Weights of sl(4) only.
            let weight = |k: usize| f.weight(k)[..3].to_vec();
            let multiplicity = |k: usize| keys.iter().filter(|&&j| weight(j) == weight(k)).count();
            let k = keys.iter().position(|&k| multiplicity(k) == 1).unwrap_or_else(|| panic!("{v:?}: no weight of multiplicity 1"));
            let unit: Vec<u64> = (0..keys.len()).map(|i| u64::from(i == k)).collect();
            let irreducible = |all: &[Vec<Vec<(usize, u64)>>]| {
                let dual: Vec<_> = all.iter().map(|m| transpose(m)).collect();
                generate(all, vec![unit.clone()]).0.len() == keys.len() && generate(&dual, vec![unit.clone()]).0.len() == keys.len()
            };
            assert_eq!(irreducible(&restrict(&deformed)), !lost, "{v:?} {is_sub}");
            if lost {
                continue;
            }
            if !irreducible(&restrict(&special)) {
                assert_eq!(keys.len(), 15);
                reducible += 1;
            }
            let found = f.character(keys.iter().copied(), true).map_terms(4, |e| Ok([&e[..3], &[0]].concat())).unwrap();
            let factors = a.composition_factors(&found).unwrap();
            assert!(factors.len() == 1 && factors.terms().all(|(_, c)| c.is_one()), "{v:?} {is_sub}: {factors:?}");
            assert_eq!(a.dim(&factors.terms().next().unwrap().0[..3]).unwrap(), Integer::from(keys.len()));
            seen.push((factors.terms().next().unwrap().0.to_vec(), keys.len()));
        }
    }
    seen.sort();
    seen.dedup();
    assert!(reducible > 0);
    for w in [[0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 2, 0], [1, 0, 0, 0], [2, 0, 0, 0], [0, 1, 0, 0]] {
        assert!(seen.iter().any(|(v, _)| *v == w), "{w:?}");
    }
}

#[test]
fn structure() {
    for (name, dims) in [("W(2)", (4, 4)), ("W(3)", (12, 12)), ("S(3)", (8, 9)), ("S(4)", (25, 24)), ("S~(4)", (25, 24)), ("H(5)", (15, 15)), ("H(6)", (30, 32))] {
        let a: CartanAlgebra = name.parse().unwrap();
        assert_eq!(a.to_string(), name);
        assert_eq!(a.dimensions(), dims, "{name}");
        // The adjoint module; its top is even or odd.
        let v = a.adjoint();
        assert_eq!(a.dim(&v).unwrap(), Integer::from(dims.0 + dims.1), "{name}");
        assert_eq!(a.sdim(&v).unwrap().abs(), Integer::from(dims.0.abs_diff(dims.1)), "{name}");
    }
    for bad in ["W(1)", "S(2)", "S~(5)", "S~(2)", "H(4)", "H(3)", "K(3)", "W(99)", "W3"] {
        assert!(bad.parse::<CartanAlgebra>().is_err(), "{bad}");
    }
    let w: CartanAlgebra = "W(3)".parse().unwrap();
    assert_eq!(w.to_partition(&w.from_partition(&[3, 1, -2]).unwrap()).unwrap(), [3, 1, -2]);
    assert!(w.dim(&[0, 0, 1]).is_err());
    assert!(w.dim(&[-1, 0, 0]).is_err());
}

fn dim(a: &CartanAlgebra, p: &Poly) -> Integer {
    p.terms().fold(Integer::ZERO, |d, (v, c)| d + a.dim(v).unwrap() * c)
}

/// Tensor products, powers and duals of small modules.
#[test]
fn operations() {
    for name in ["W(2)", "W(3)", "W(4)", "S(3)", "S(4)", "S~(4)", "H(5)", "H(6)", "H(7)"] {
        let a: CartanAlgebra = name.parse().unwrap();
        let mut list: Vec<_> = weights(&a, 1).into_iter().filter(|v| a.dim(v).unwrap() <= Integer::from(300)).collect();
        list.extend([a.adjoint(), a.multiple(true, 2, 1)]);
        for v in &list {
            // Every Kac module is a sum of characters, with L(v) once.
            let k = a.kac_factors(v).unwrap();
            assert!(k.terms().all(|(_, c)| c.is_positive()));
            let p = Poly::x(v);
            let dual = a.contragredient(&p).unwrap();
            assert_eq!(dual.len(), 1, "{name} {v:?}");
            assert_eq!(dim(&a, &dual), a.dim(v).unwrap());
            assert_eq!(a.contragredient(&dual).unwrap(), p, "{name} {v:?}");
        }
        for v in list.iter().take(6) {
            for w in list.iter().rev().take(4) {
                let (p, q) = (Poly::x(v), Poly::x(w));
                let t = a.tensor(&p, &q).unwrap();
                assert_eq!(dim(&a, &t), a.dim(v).unwrap() * a.dim(w).unwrap(), "{name} {v:?} {w:?}");
                assert_eq!(t, a.tensor(&q, &p).unwrap());
            }
            let p = Poly::x(v);
            let (two, f) = (a.tensor(&p, &p).unwrap(), |l: &[Entry]| a.plethysm(l, &p).unwrap());
            assert_eq!(f(&[2]).add(&f(&[1, 1])).unwrap(), two, "{name} {v:?}");
            assert_eq!(a.sym_alt_tensor(true, 2, &p).unwrap(), f(&[1, 1]));
            let three = f(&[3]).add(&f(&[2, 1]).scale(&Integer::from(2))).unwrap().add(&f(&[1, 1, 1])).unwrap();
            assert_eq!(three, a.tensor(&two, &p).unwrap(), "{name} {v:?}");
        }
    }
}

/// Larger algebras: positive multiplicities and an irreducible bottom.
#[test]
fn large_characters() {
    for name in ["W(8)", "S(7)", "S~(8)", "H(9)", "H(10)"] {
        let a: CartanAlgebra = name.parse().unwrap();
        for up in [true, false] {
            for b in 0..6 {
                let v = a.multiple(up, b, if up { 1 } else { 0 });
                let p = a.graded_restriction(&v).unwrap();
                assert!(p.terms().all(|(_, c)| c.is_positive()), "{name} {v:?}");
                let last = p.terms().map(|(e, _)| e[e.len() - 1]).max().unwrap();
                assert_eq!(p.terms().filter(|(e, _)| e[e.len() - 1] == last).count(), 1, "{name} {v:?}");
            }
        }
    }
}
