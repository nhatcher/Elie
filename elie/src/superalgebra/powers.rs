//! Symmetric and exterior powers, and other Schur functors.
//!
//! For a module `V = V_0 + V_1`, `S^n(V)` is the sum of
//! `S^i(V_0) ⊗ Λ^{n-i}(V_1)`, and `Λ^n(V)` that of `Λ^i(V_0) ⊗ S^{n-i}(V_1)`.
//! Their characters follow from those of the Adams operations as for groups,
//! with `ψ^k(V) = ψ^k(V_0) + (-1)^{k-1} ψ^k(V_1)`.

use super::{QueerAlgebra, SuperAlgebra};
use crate::error::{invalid, Result};
use crate::group::Group;
use crate::poly::Poly;
use crate::{rep, symmetric, Entry};

/// Which functor to apply.
pub(super) enum Functor<'a> {
    Power { alt: bool, n: Entry },
    Schur(&'a [Entry]),
}

impl Functor<'_> {
    fn degree(&self) -> Result<Entry> {
        match self {
            Functor::Power { n, .. } if *n < 0 => invalid("Cannot take negative tensor power."),
            Functor::Power { n, .. } => Ok(*n),
            Functor::Schur(lambda) => symmetric::check_part(lambda),
        }
    }

    /// Apply it to a module of `g` with the given `ψ^k`.
    pub(super) fn apply(&self, g: &Group, psi: impl Fn(Entry) -> Result<Poly>) -> Result<Poly> {
        let psi: Vec<Poly> = (1..=self.degree()?).map(psi).collect::<Result<_>>()?;
        match self {
            Functor::Power { alt, .. } => rep::sym_alt_from_adams(g, *alt, &psi),
            Functor::Schur(lambda) => rep::plethysm_from_adams(g, lambda, &psi),
        }
    }
}

/// `ψ^k` of a graded module, whose vectors have the parity of their degree,
/// the last coordinate of `g`.
pub(super) fn graded_adams(g: &Group, k: Entry, p: &Poly) -> Result<Poly> {
    let odd = |e: &[Entry]| e[e.len() - 1] % 2 != 0;
    // The degree is multiplied by k, too.
    let signed = p.terms().map(|(e, c)| (e.to_vec(), if k % 2 == 0 && odd(e) { -c.clone() } else { c.clone() }));
    rep::adams(g, k, &Poly::from_terms(p.nvars(), signed.collect::<Vec<_>>())?)
}

impl SuperAlgebra {
    fn functor(&self, f: Functor, p: &Poly) -> Result<Poly> {
        let r = self.rank();
        if p.nvars() != r {
            return invalid(format!("Expected a polynomial in {r} variables."));
        }
        let even = p.terms().try_fold(Poly::zero(r + 1), |t, (v, c)| t.add_scaled(&self.graded_restriction(v)?, c))?;
        let g = self.graded_even_part();
        let result = f.apply(&g, |k| graded_adams(&g, k, &even))?;
        let result = result.map_terms(r + 1, |e| Ok([&e[..r], &[self.degree(e[r])]].concat()))?;
        self.forget_degree(&self.composition_factors(&result)?)
    }

    /// The composition factors of the symmetric (`alt == false`) or exterior
    /// power of a module given by its own composition factors, all of them
    /// with even highest weight vectors. If they are odd instead, the two
    /// powers are exchanged.
    pub fn sym_alt_tensor(&self, alt: bool, n: Entry, p: &Poly) -> Result<Poly> {
        self.functor(Functor::Power { alt, n }, p)
    }

    /// The composition factors of the Schur functor `S^λ` applied to such a
    /// module: `[n]` gives the symmetric and `[1,..,1]` the exterior power.
    pub fn plethysm(&self, lambda: &[Entry], p: &Poly) -> Result<Poly> {
        self.functor(Functor::Schur(lambda), p)
    }
}

impl QueerAlgebra {
    fn functor(&self, f: Functor, p: &Poly) -> Result<Poly> {
        // An irreducible module other than the trivial one has the same even
        // and odd vectors as a module of gl(n) (see `sdim`), so ψ^k is 0 on
        // it for even k. The trivial module is taken to be even.
        let trivial = Poly::monomial(p.coef_of(&vec![0; self.n()])?, &vec![0; self.n()]);
        let all = self.branch_poly(p)?;
        let g = self.even_part();
        let result = f.apply(g, |k| if k % 2 == 0 { Ok(trivial.clone()) } else { rep::adams(g, k, &all) })?;
        self.composition_factors(&result)
    }

    /// The composition factors of the symmetric (`alt == false`) or exterior
    /// power of a module given by its own, up to exchange of even and odd.
    /// Without trivial factors both powers are the same.
    pub fn sym_alt_tensor(&self, alt: bool, n: Entry, p: &Poly) -> Result<Poly> {
        self.functor(Functor::Power { alt, n }, p)
    }

    /// The composition factors of the Schur functor `S^λ`; see
    /// [`QueerAlgebra::sym_alt_tensor`].
    pub fn plethysm(&self, lambda: &[Entry], p: &Poly) -> Result<Poly> {
        self.functor(Functor::Schur(lambda), p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integer::Integer;
    use crate::poly::PolyAccumulator;
    use crate::rational::Rational;
    use crate::superalgebra::SuperModule;
    use std::collections::HashMap;

    fn alg(s: &str) -> SuperAlgebra {
        s.parse().unwrap()
    }

    /// The weights of `S^n` or `Λ^n` counted one basis vector at a time, from
    /// a list of weights with their parities.
    fn count_weights(basis: &[(Vec<Entry>, bool)], alt: bool, n: usize) -> HashMap<Vec<Entry>, i64> {
        let mut by_degree: Vec<HashMap<Vec<Entry>, i64>> = vec![HashMap::new(); n + 1];
        by_degree[0].insert(vec![0; basis[0].0.len()], 1);
        for (w, odd) in basis {
            // Even vectors may be repeated in S^n and odd ones in Λ^n.
            let repeat = *odd == alt;
            let order: Vec<usize> = if repeat { (1..=n).collect() } else { (1..=n).rev().collect() };
            for k in order {
                for (e, c) in by_degree[k - 1].clone() {
                    let e = e.iter().zip(w).map(|(a, b)| a + b).collect();
                    *by_degree[k].entry(e).or_insert(0) += c;
                }
            }
        }
        by_degree.pop().unwrap()
    }

    /// As a module of the even part.
    fn restriction(g: &Group, weights: &HashMap<Vec<Entry>, i64>) -> Poly {
        let mut acc = PolyAccumulator::new(g.rank());
        weights.iter().filter(|(w, _)| g.is_dominant(w)).for_each(|(w, c)| acc.add_term(w, &Integer::from(*c)));
        rep::decomp(g, &acc.into_poly()).unwrap()
    }

    fn branch_all(s: &SuperAlgebra, p: &Poly) -> Poly {
        p.terms().try_fold(Poly::zero(s.rank()), |t, (v, c)| t.add_scaled(&s.branch(v)?, c)).unwrap()
    }

    /// Against the weights of constructed modules.
    #[test]
    fn powers_match_explicit_weights() {
        let cases: &[(&str, &[Entry], usize)] = &[
            ("sl(2|1)", &[1, 1], 4), ("sl(2|1)", &[1, 0], 4), ("sl(2|2)", &[1, 1, 0], 3), ("osp(1|2)", &[1], 5), ("osp(1|2)", &[2], 4), ("osp(1|4)", &[0, 1], 3),
            ("osp(2|2)", &[1, 0], 4), ("osp(2|2)", &[1, 1], 3), ("osp(3|2)", &[0, 1], 5), ("osp(3|2)", &[0, 2], 3), ("osp(4|2)", &[0, 0, 1], 4), ("osp(3|4)", &[0, 1, 0], 3), ("osp(4|4)", &[0, 0, 1, 0], 3),
            ("D(2,1;1/2)", &[2, 0, 0], 3), ("D(2,1;2/3)", &[2, 0, 0], 2), ("F(4)", &[2, 0, 0, 0], 2), ("G(3)", &[2, 0, 0], 3),
        ];
        let mut done = 0;
        for &(name, v, top) in cases {
            let s = alg(name);
            if !s.is_finite_dimensional(v).unwrap() {
                panic!("{name} {v:?}");
            }
            let m = SuperModule::new(&s, v, 100).unwrap();
            let basis: Vec<_> = (0..m.dim()).map(|i| (m.weight(i).to_vec(), m.is_odd(i))).collect();
            for n in 0..=top {
                for alt in [false, true] {
                    let p = s.sym_alt_tensor(alt, n as Entry, &Poly::x(v)).unwrap();
                    let expected = restriction(s.even_part(), &count_weights(&basis, alt, n));
                    assert_eq!(branch_all(&s, &p), expected, "{name} {v:?} {n} {alt}");
                    let lambda = if alt { vec![1; n] } else { vec![n as Entry] };
                    assert_eq!(s.plethysm(&lambda, &Poly::x(v)).unwrap(), p, "{name} {v:?} {lambda:?}");
                    done += 1;
                }
            }
        }
        assert!(done > 100);
    }

    /// `V ⊗ V = S² + Λ²`, and `V ⊗ V ⊗ V = S³ + 2 S^{[2,1]} + Λ³`.
    #[test]
    fn tensor_powers() {
        for (name, v) in [("sl(3|2)", &[1, 0, 0, 1][..]), ("sl(2|2)", &[1, 1, 0]), ("osp(5|2)", &[0, 0, 1]), ("osp(2|4)", &[1, 0, 1]), ("D(2,1;-3)", &[2, 0, 0]), ("F(4)", &[2, 0, 0, 0]), ("G(3)", &[2, 0, 0])] {
            let s = alg(name);
            if !s.is_finite_dimensional(v).unwrap() {
                panic!("{name} {v:?}");
            }
            let v = Poly::x(v);
            let two = s.tensor(&v, &v).unwrap();
            let f = |l: &[Entry]| s.plethysm(l, &v).unwrap();
            assert_eq!(f(&[2]).add(&f(&[1, 1])).unwrap(), two, "{name}");
            let three = f(&[3]).add(&f(&[2, 1]).scale(&Integer::from(2))).unwrap().add(&f(&[1, 1, 1])).unwrap();
            assert_eq!(three, s.tensor(&two, &v).unwrap(), "{name}");
        }
    }

    /// Sergeev, Berele and Regev: `S^λ` of the defining module of `gl(m|n)`
    /// is irreducible, or 0 when `λ_{m+1} > n`.
    #[test]
    fn schur_functors_of_the_defining_module() {
        let mut zero = 0;
        for (m, n) in [(2, 1), (1, 2), (2, 2), (3, 2)] {
            let s = SuperAlgebra::sl(m, n).unwrap();
            // The first m rows of λ, then the columns of the rest.
            let weight = |l: &[Entry]| {
                let mut w: Vec<Entry> = (0..m).map(|i| l.get(i).copied().unwrap_or(0)).collect();
                w.extend((0..n).map(|j| l.iter().skip(m).filter(|&&x| x > j as Entry).count() as Entry));
                let labels: Vec<Rational> = (0..m + n - 1).map(|i| Rational::from(if i + 1 == m { w[i] + w[i + 1] } else { w[i] - w[i + 1] })).collect();
                Poly::x(&s.from_kac_labels(&labels).unwrap())
            };
            let v = weight(&[1]);
            for size in 1..=6 {
                for l in symmetric::partitions(size).unwrap().to_rows() {
                    let p = s.plethysm(&l, &v).unwrap();
                    if l.get(m).is_some_and(|&x| x > n as Entry) {
                        assert!(p.is_zero(), "{s} {l:?}: {p:?}");
                        zero += 1;
                    } else {
                        assert_eq!(p, weight(&l), "{s} {l:?}");
                    }
                }
            }
        }
        assert_eq!(zero, 2);
    }

    /// With an even highest weight vector the defining module of `osp(M|2n)`
    /// has `sp(2n)` acting on even vectors, so its symmetric square is the
    /// adjoint module. For `M = 2` the highest weight is that of `so(2)`, and
    /// it is the exterior square.
    #[test]
    fn adjoint_of_osp() {
        for (m, n) in [(1, 2), (1, 6), (3, 2), (4, 2), (5, 4), (6, 4), (8, 2), (7, 6)] {
            let s = SuperAlgebra::osp(m, n).unwrap();
            let mut v = vec![0; s.rank()];
            v[m / 2] = 1;
            assert_eq!(s.sym_alt_tensor(false, 2, &Poly::x(&v)).unwrap(), Poly::x(&s.adjoint()), "{s}");
        }
        for n in [2, 4, 6] {
            let s = SuperAlgebra::osp(2, n).unwrap();
            let mut v = vec![0; s.rank()];
            *v.last_mut().unwrap() = 1;
            assert_eq!(s.dim(&v).unwrap(), Integer::from(2 + n as i64), "{s}");
            assert_eq!(s.sym_alt_tensor(true, 2, &Poly::x(&v)).unwrap(), Poly::x(&s.adjoint()), "{s}");
        }
    }

    #[test]
    fn sums_and_errors() {
        let s = alg("osp(3|2)");
        // S²(V + W) = S²(V) + V ⊗ W + S²(W).
        let (v, w) = (Poly::x(&[0, 1]), Poly::x(&[0, 2]));
        for alt in [false, true] {
            let f = |p: &Poly| s.sym_alt_tensor(alt, 2, p).unwrap();
            let sum = f(&v).add(&f(&w)).unwrap().add(&s.tensor(&v, &w).unwrap()).unwrap();
            assert_eq!(f(&v.add(&w).unwrap()), sum);
        }
        assert!(s.sym_alt_tensor(false, -1, &v).is_err());
        assert!(s.sym_alt_tensor(false, 2, &Poly::x(&[1])).is_err());
        assert!(s.sym_alt_tensor(false, 2, &Poly::x(&[1, 0])).is_err());
        assert!(s.plethysm(&[1, 2], &v).is_err());
        let s = QueerAlgebra::new(2).unwrap();
        assert!(s.sym_alt_tensor(true, 2, &Poly::x(&[1])).is_err());
        assert!(s.plethysm(&[1, 2], &Poly::x(&[1, 1])).is_err());
    }

    /// All weights of an irreducible module, half of them even.
    fn queer_basis(s: &QueerAlgebra, v: &[Entry]) -> Vec<(Vec<Entry>, bool)> {
        let g = s.even_part();
        let mut out = Vec::new();
        for (e, c) in s.branch(v).unwrap().terms() {
            for (d, m) in rep::dom_char(g, e).unwrap().terms() {
                let copies = (m * c).to_i64().unwrap();
                for w in g.weyl_orbit(d).unwrap().to_rows() {
                    (0..copies).for_each(|_| out.push((w.clone(), false)));
                }
            }
        }
        out.sort();
        // Nothing is left over: each weight occurs an even number of times.
        assert!(out.chunks(2).all(|x| x[0] == x[1]));
        out.iter_mut().skip(1).step_by(2).for_each(|x| x.1 = true);
        out
    }

    #[test]
    fn queer_powers() {
        for (n, l, top) in [(2, &[1, 0][..], 5), (3, &[1, 0, 0], 5), (2, &[2, 0], 4), (2, &[2, 1], 4), (3, &[2, 1, 0], 3), (3, &[1, 0, -1], 2), (2, &[1, -1], 4), (4, &[1, 0, 0, 0], 4)] {
            let s = QueerAlgebra::new(n).unwrap();
            let v = s.from_partition(l).unwrap();
            let basis = queer_basis(&s, &v);
            for k in 0..=top {
                for alt in [false, true] {
                    let p = s.sym_alt_tensor(alt, k as Entry, &Poly::x(&v)).unwrap();
                    let expected = restriction(s.even_part(), &count_weights(&basis, alt, k));
                    assert_eq!(s.branch_poly(&p).unwrap(), expected, "{s} {l:?} {k}");
                }
            }
            let v = Poly::x(&v);
            let f = |l: &[Entry]| s.plethysm(l, &v).unwrap();
            let three = f(&[3]).add(&f(&[2, 1]).scale(&Integer::from(2))).unwrap().add(&f(&[1, 1, 1])).unwrap();
            assert_eq!(three, s.tensor(&s.tensor(&v, &v).unwrap(), &v).unwrap(), "{s} {l:?}");
            // S²(V + 1) = S²(V) + V + 1, and Λ²(V + 1) = Λ²(V) + V.
            let one = Poly::one(n);
            let plus = v.add(&one).unwrap();
            assert_eq!(s.sym_alt_tensor(false, 2, &plus).unwrap(), f(&[2]).add(&plus).unwrap());
            assert_eq!(s.sym_alt_tensor(true, 2, &plus).unwrap(), f(&[1, 1]).add(&v).unwrap());
        }
        // The symmetric powers of the defining module are irreducible.
        let s = QueerAlgebra::new(3).unwrap();
        for k in 1..8 {
            let p = s.sym_alt_tensor(false, k, &Poly::x(&s.from_partition(&[1]).unwrap())).unwrap();
            assert_eq!(p, Poly::x(&s.from_partition(&[k]).unwrap()));
        }
    }
}
