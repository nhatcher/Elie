use super::*;
use crate::superalgebra::SuperModule;

fn d(places: &[Entry], tail: usize) -> Diagram {
    Diagram { places: places.to_vec(), tail }
}

/// The example `osp(6|6)`, `λ = (2,1,0|2,1,0)` of GS, section 12. The matrix
/// `D` is printed there with 2 instead of 3 and 3 instead of 2, which does
/// not agree with the graph, nor with the modules: see
/// `the_example_of_gruson_and_serganova_constructed` and `SUPERALGEBRAS.md`.
#[test]
fn example_of_gruson_and_serganova() {
    let (l, m, n, k) = (d(&[2, 1], 1), d(&[2], 2), d(&[1], 2), d(&[], 3));
    let row = |x: &Diagram| {
        let e = x.euler_expansion(0).unwrap();
        [&k, &n, &m, &l].map(|y| e.get(y).map_or(0, |c| c.to_i64().unwrap()))
    };
    assert_eq!(row(&k), [1, 0, 0, 0]);
    assert_eq!(row(&n), [-2, 1, 0, 0]);
    assert_eq!(row(&m), [3, -1, 1, 0]);
    assert_eq!(row(&l), [-4, 2, -2, 1]);
}

/// The chains for atypicality 1 (GS, section 12).
#[test]
fn atypicality_one() {
    // osp(2|2): L_a = Σ (-1)^{a+j} E_j.
    let e = d(&[5], 0).euler_expansion(0).unwrap();
    assert_eq!(e.len(), 6);
    assert!(e.iter().all(|(x, c)| c.to_i64().unwrap() == if x.places.first().unwrap_or(&0) % 2 == 1 { 1 } else { -1 }));
    // osp(3|2): L_p = Σ_{i≥1} (-1)^{p+i} E_i - 2 (-1)^p E_0 for p ≥ 2.
    let e = d(&[4], 0).euler_expansion(1).unwrap();
    let c = |x: &[Entry], t: usize| e[&d(x, t)].to_i64().unwrap();
    assert_eq!([c(&[4], 0), c(&[3], 0), c(&[2], 0), c(&[1], 0), c(&[], 1)], [1, -1, 1, -1, -2]);
    let e = d(&[1], 0).euler_expansion(1).unwrap();
    assert_eq!(e[&d(&[], 1)], Integer::ONE);
}

/// Compare with constructed modules: all atypical weights in a box, up to a
/// dimension.
fn compare(name: &str, max: Entry, limit: i64) -> (usize, usize) {
    let s: SuperAlgebra = name.parse().unwrap();
    let r = s.rank();
    let mut v = vec![0; r];
    let (mut count, mut highest) = (0, 0);
    loop {
        if s.is_finite_dimensional(&v).unwrap() {
            let k = s.atypicality(&v).unwrap();
            if k > 0 {
                let p = s.osp_restriction(&v).unwrap();
                let (even, odd) = s.graded_dims(&p).unwrap();
                assert!(p.terms().all(|(_, c)| c.is_positive()), "{name} {v:?}: {p:?}");
                if (even + odd).to_i64().is_some_and(|x| x <= limit) {
                    let m = SuperModule::new(&s, &v, 20 * limit as usize).unwrap();
                    assert_eq!(p, s.module_restriction(&m).unwrap(), "{name} {v:?}");
                    count += 1;
                    highest = highest.max(k);
                }
            }
        }
        let Some(i) = v.iter().position(|&x| x < max) else { break };
        v[i] += 1;
        v[..i].fill(0);
    }
    (count, highest)
}

#[test]
fn characters_match_constructed_modules() {
    let runs = [("osp(3|2)", 9, 400), ("osp(4|2)", 5, 400), ("osp(5|2)", 4, 400), ("osp(6|2)", 3, 400), ("osp(3|4)", 4, 300), ("osp(4|4)", 3, 300), ("osp(5|4)", 3, 300), ("osp(7|2)", 2, 300), ("osp(6|4)", 2, 300), ("osp(3|6)", 2, 200)];
    std::thread::scope(|t| {
        for (name, max, limit) in runs {
            t.spawn(move || {
                let (count, highest) = compare(name, max, limit);
                assert!(count >= 3 && highest == max_atypicality(name), "{name}: {count}, {highest}");
            });
        }
    });
}

/// The largest atypicality in `osp(M|2n)`.
fn max_atypicality(name: &str) -> usize {
    let s: SuperAlgebra = name.parse().unwrap();
    let &Family::Osp { m, n } = s.family() else { panic!() };
    n.min(m / 2)
}

/// Highest weights of the block of the trivial module, by diagrams with
/// places up to `max`.
fn principal_block(s: &SuperAlgebra, max: usize) -> Vec<(Diagram, Vec<Entry>)> {
    let &Family::Osp { m, n } = s.family() else { panic!() };
    let g = Osp { s, m: m / 2, n, odd: m % 2 == 1 };
    let (b, zero) = g.diagram(&g.mixed(&vec![0; s.rank()]));
    let k = zero.tail;
    let mut out = Vec::new();
    for set in 0u32..1 << max {
        let places: Vec<Entry> = (1..=max as Entry).rev().filter(|i| set >> (i - 1) & 1 == 1).collect();
        if places.len() > k {
            continue;
        }
        let x = d(&places, k - places.len());
        let mut y = g.weight(&b, &x);
        for i in (0..g.m).rev() {
            for j in (0..g.n).filter(|&j| g.before(i, j)) {
                if y[j] + y[g.n + i] == 0 {
                    y[j] -= 2;
                    y[g.n + i] += 2;
                }
            }
        }
        let v: Vec<Entry> = y.iter().zip(g.double_rho(false)).map(|(a, r)| (a - r) / 2).collect();
        let v = g.join(&v);
        assert!(s.is_finite_dimensional(&v).unwrap());
        assert_eq!(g.diagram(&g.mixed(&g.split(&v).unwrap())).1, x);
        out.push((x, v));
    }
    out
}

/// `L(λ) ⊗ V`, projected to a block other than that of `λ` and not more
/// atypical, is irreducible or 0 (GS, lemma 17). For `osp(2m|2n)`, a core
/// symbol that leaves the position 0 gives a weight and its mirror image.
fn check_translations(name: &str, max: usize) {
    let s: SuperAlgebra = name.parse().unwrap();
    let &Family::Osp { m, n } = s.family() else { panic!() };
    let g = Osp { s: &s, m: m / 2, n, odd: m % 2 == 1 };
    let block = |v: &[Entry]| {
        let b = g.diagram(&g.mixed(&g.split(v).unwrap())).0;
        let mut c = b.core_b;
        c.sort();
        (b.core_a, c, b.negative)
    };
    let mut unit = vec![0; s.rank()];
    unit[0] = 1;
    let v = g.join(&unit);
    for (x, l) in principal_block(&s, max) {
        let t = s.tensor(&Poly::x(&l), &Poly::x(&v)).unwrap();
        let mut seen = std::collections::HashSet::new();
        for (e, c) in t.terms() {
            if block(e) != block(&l) && s.atypicality(e).unwrap() <= s.atypicality(&l).unwrap() {
                assert!(c.is_one() && seen.insert(block(e)), "{name} {x:?} {l:?}: {t:?}");
            }
        }
    }
}

#[test]
fn translations_are_irreducible() {
    std::thread::scope(|t| {
        for (name, max) in [("osp(4|4)", 4), ("osp(5|4)", 4), ("osp(6|4)", 3), ("osp(3|4)", 4), ("osp(6|6)", 3), ("osp(7|6)", 3), ("osp(5|6)", 3)] {
            t.spawn(move || check_translations(name, max));
        }
    });
}

#[test]
#[ignore = "slow"]
fn the_example_of_gruson_and_serganova_constructed() {
    let s: SuperAlgebra = "osp(6|6)".parse().unwrap();
    let v = [0, 0, 0, 0, 0, 2];
    assert_eq!(s.dim(&v).unwrap(), Integer::from(14700));
    let m = SuperModule::new(&s, &v, 40_000).unwrap();
    assert_eq!(s.module_restriction(&m).unwrap(), s.osp_restriction(&v).unwrap());
}
