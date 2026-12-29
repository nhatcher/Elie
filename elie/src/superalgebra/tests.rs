use super::*;
use crate::poly::Poly;

fn alg(s: &str) -> SuperAlgebra {
    s.parse().unwrap()
}

/// One of each family, and the small cases that use isomorphic groups.
pub(super) const ALL: &[&str] = &[
    "sl(2|1)", "sl(1|2)", "sl(1|3)", "sl(3|2)", "sl(2|2)", "sl(3|3)", "osp(1|2)", "osp(1|4)", "osp(1|6)", "osp(2|2)", "osp(2|4)", "osp(2|6)",
    "osp(3|2)", "osp(3|4)", "osp(4|2)", "osp(4|4)", "osp(5|2)", "osp(5|4)", "osp(6|2)", "osp(6|4)", "osp(7|2)", "osp(8|2)", "D(2,1;1)", "D(2,1;2/3)", "D(2,1;-3)",
    "F(4)", "G(3)",
];

fn mat(rows: &[&[Entry]]) -> Vec<Vec<Rational>> {
    rows.iter().map(|r| rationals(r)).collect()
}

/// The transpose of the Cartan matrix, which is what the Dictionary prints.
fn printed(s: &str) -> Vec<Vec<Rational>> {
    let c = alg(s).cartan();
    (0..c.len()).map(|i| c.iter().map(|r| r[i].clone()).collect()).collect()
}

#[test]
fn dimensions_and_even_parts() {
    // (name, even part, dim G0, dim G1): Dictionary, tables 4-12.
    for (name, even, d0, d1) in [
        ("sl(2|1)", "A1T1", 4, 4),
        ("sl(3|2)", "A2A1T1", 12, 12),
        ("sl(2|2)", "A1A1T1", 7, 8),
        ("osp(1|2)", "A1", 3, 2),
        ("osp(1|4)", "C2", 10, 4),
        ("osp(2|4)", "C2T1", 11, 8),
        ("osp(3|2)", "A1A1", 6, 6),
        ("osp(4|2)", "A1A1A1", 9, 8),
        ("osp(5|4)", "B2C2", 20, 20),
        ("osp(6|2)", "D3A1", 18, 12),
        ("D(2,1;2/3)", "A1A1A1", 9, 8),
        ("F(4)", "A1B3", 24, 16),
        ("G(3)", "A1G2", 17, 14),
    ] {
        let s = alg(name);
        assert_eq!(s.even_part().to_string(), even, "{name}");
        assert_eq!(s.dimensions(), (d0, d1), "{name}");
        assert_eq!(s.to_string(), name);
        assert_eq!(s.even_part().dimension().unwrap() as usize, d0, "{name}");
    }
}

#[test]
fn even_roots_match_the_even_part() {
    for name in ALL {
        let s = alg(name);
        let g = s.even_part();
        assert_eq!(g.rank(), s.rank(), "{name}");
        // The positive even roots, as weights, are those of the group.
        let c = g.cartan();
        let mut expected: Vec<Vec<Entry>> = g.positive_roots().iter_rows().map(|r| c.vec_mul(r).unwrap()).collect();
        let mut found: Vec<Vec<Entry>> = s.positive_even_roots().iter().map(|r| s.root_weight(r).unwrap()).collect();
        expected.sort();
        found.sort();
        assert_eq!(found, expected, "{name}");
        // The simple ones, in the same order.
        for (i, b) in s.even_simple_roots().iter().enumerate() {
            assert_eq!(s.root_weight(b).unwrap(), c.row(i), "{name}");
        }
        // The labels of the simple roots computed from their weights are the
        // rows of the Cartan matrix.
        for (row, w) in s.cartan().iter().zip(s.simple_root_weights().iter_rows()) {
            let l: Vec<Rational> = s.label_rows().iter().map(|r| dot(r, &rationals(w))).collect();
            assert_eq!(&l, row, "{name}");
        }
    }
}

#[test]
fn cartan_matrices() {
    // Dictionary, tables 7-12.
    assert_eq!(printed("osp(1|4)"), mat(&[&[2, -1], &[-2, 2]]));
    assert_eq!(printed("osp(2|4)"), mat(&[&[0, 1, 0], &[-1, 2, -2], &[0, -1, 2]]));
    assert_eq!(printed("F(4)"), mat(&[&[0, 1, 0, 0], &[-1, 2, -2, 0], &[0, -1, 2, -1], &[0, 0, -1, 2]]));
    assert_eq!(printed("G(3)"), mat(&[&[0, 1, 0], &[-1, 2, -3], &[0, -1, 2]]));
    assert_eq!(printed("D(2,1;2/3)"), vec![vec![q(0, 1), q(1, 1), q(2, 3)], rationals(&[-1, 2, 0]), rationals(&[-1, 0, 2])]);
}

#[test]
fn longest_roots() {
    // -α_0 in tables 7-12.
    for (name, root) in [("osp(1|4)", vec![2, 2]), ("F(4)", vec![2, 3, 2, 1]), ("G(3)", vec![2, 4, 2]), ("D(2,1;1)", vec![2, 1, 1]), ("osp(2|4)", vec![1, 2, 1])] {
        let s = alg(name);
        let best = s.positive_even_roots().iter().chain(s.positive_odd_roots()).max_by_key(|r| r.iter().sum::<Entry>()).unwrap();
        assert_eq!(*best, root, "{name}");
    }
}

#[test]
fn simple_systems() {
    // With fixed positive even roots: orderings of ε's and δ's for sl(m|n)
    // and osp(2m+1|2n).
    for (name, n) in [("sl(2|1)", 3), ("sl(3|2)", 10), ("sl(2|2)", 6), ("osp(1|4)", 1), ("osp(3|2)", 2), ("osp(3|4)", 3), ("osp(5|4)", 6), ("D(2,1;2/3)", 4), ("F(4)", 6), ("G(3)", 4)] {
        assert_eq!(alg(name).simple_systems().unwrap().len(), n, "{name}");
    }
    for name in ALL {
        let s = alg(name);
        let roots: Vec<&Vec<Entry>> = s.positive_even_roots().iter().chain(s.positive_odd_roots()).collect();
        for x in s.simple_systems().unwrap() {
            for (i, r) in x.roots.iter().enumerate() {
                let neg: Vec<Entry> = r.iter().map(|x| -x).collect();
                assert!(roots.contains(&r) || roots.contains(&&neg), "{name}: {r:?} is not a root");
                if x.is_isotropic(&s, i) {
                    // Reflecting twice comes back.
                    let back = x.reflect(&s, i).unwrap().reflect(&s, i).unwrap();
                    assert_eq!(back, x, "{name}");
                }
            }
            // The positive even roots stay non-negative combinations.
            let basis: Vec<Vec<Rational>> = x.roots.iter().map(|r| rationals(r)).collect();
            for r in s.positive_even_roots() {
                let c = coordinates(&basis, &rationals(r)).unwrap();
                assert!(c.iter().all(|x| x.is_integer() && !x.numer().is_negative()), "{name}");
            }
        }
        for b in s.even_simple_roots() {
            s.chain_to(b).unwrap();
        }
    }
}

#[test]
fn numbers_of_dynkin_diagrams() {
    // Dictionary, table 14 (rank ≤ 4).
    for (name, n) in [
        ("sl(1|2)", 2), ("osp(1|2)", 1), ("osp(1|4)", 1), ("osp(2|2)", 2), ("osp(3|2)", 2), ("sl(1|3)", 2), ("osp(1|6)", 1), ("osp(2|4)", 3),
        ("osp(3|4)", 3), ("osp(4|2)", 3), ("osp(5|2)", 3),
    ] {
        assert_eq!(alg(name).dynkin_classes().unwrap().len(), n, "{name}");
    }
}

#[test]
fn diagrams() {
    assert_eq!(alg("sl(3|2)").diagram(), "\nO---O---X---O\n1   2   3   4   \nsl(3|2)\n\n");
    assert_eq!(alg("osp(3|2)").diagram(), "\nX=>=O\n1   2   \nosp(3|2)\n\n");
    assert_eq!(alg("osp(1|4)").diagram(), "\nO=>=@\n1   2   \nosp(1|4)\n\n");
    assert_eq!(alg("osp(2|4)").diagram(), "\nX---O=<=O\n1   2   3   \nosp(2|4)\n\n");
    assert_eq!(alg("osp(4|4)").diagram(), "\n    O 3\n    |\n    |\nO---X---O\n1   2   4   \nosp(4|4)\n\n");
    assert_eq!(alg("F(4)").diagram(), "\nX---O=<=O---O\n1   2   3   4   \nF(4)\n\n");
    assert_eq!(alg("G(3)").diagram(), "\n      3\nX---O=<=O\n1   2   3   \nG(3)\n\n");
}

#[test]
fn names() {
    for (a, b) in [("A(1,0)", "sl(2|1)"), ("B(1,1)", "osp(3|2)"), ("B(0,2)", "osp(1|4)"), ("C(3)", "osp(2|4)"), ("D(2,1)", "osp(4|2)"), (" D( 2,1 ; -4/6 )", "D(2,1;-2/3)")] {
        assert_eq!(alg(a).to_string(), b);
    }
    for bad in ["sl(1|1)", "sl(2,1)", "osp(3|3)", "A(1,1)", "D(2,1;0)", "D(2,1;-1)", "D(3,1;2)", "D(1,1)", "F(5)", "E(8)", "sl(2|1", "sl(0|3)", "osp(0|2)", "D(2,1;1/0)", "", "sl(999999999999|2)", "sl(50|2)"] {
        assert!(bad.parse::<SuperAlgebra>().is_err(), "{bad}");
    }
    assert!(SuperAlgebra::with_charge_unit(Family::F4, 2).is_err());
    assert!(SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 0).is_err());
}

/// All vectors with entries in `0..=max`.
fn weight_box(n: usize, max: Entry) -> Vec<Vec<Entry>> {
    (0..n).fold(vec![vec![]], |acc, _| acc.iter().flat_map(|v| (0..=max).map(move |x| [v.clone(), vec![x]].concat())).collect())
}

fn labels(s: &SuperAlgebra, v: &[Entry]) -> Vec<Rational> {
    s.kac_labels(v).unwrap()
}

#[test]
fn kac_labels() {
    // The defining modules have highest weight [1,0,..] or ε_1, δ_1.
    for (name, v, l) in [
        ("sl(2|1)", vec![1, 1], vec![1, 0]),
        ("sl(3|2)", vec![1, 0, 0, 2], vec![1, 0, 0, 0]),
        ("osp(3|2)", vec![0, 1], vec![1, 0]),
        ("osp(5|4)", vec![0, 0, 1, 0], vec![1, 0, 0, 0]),
        ("osp(2|4)", vec![0, 0, 1], vec![1, 0, 0]),
        ("osp(1|4)", vec![1, 0], vec![1, 0]),
        ("osp(1|2)", vec![1], vec![2]),
    ] {
        assert_eq!(labels(&alg(name), &v), rationals(&l), "{name}");
    }
    // Half-integral labels for spinors of so(3).
    assert_eq!(labels(&alg("osp(3|2)"), &[1, 1]), [q(3, 2), q(1, 1)]);
    for name in ALL {
        let s = alg(name);
        for v in weight_box(s.rank(), 1) {
            assert_eq!(s.from_kac_labels(&labels(&s, &v)).unwrap(), v, "{name}");
        }
    }
    // A fractional label on the odd node needs a charge unit.
    let l = [q(1, 1), q(1, 3)];
    let e = alg("sl(2|1)").from_kac_labels(&l).unwrap_err().to_string();
    assert!(e.contains("multiple of 3"), "{e}");
    let s = SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 3).unwrap();
    let v = s.from_kac_labels(&l).unwrap();
    assert_eq!(labels(&s, &v), l);
}

#[test]
fn finite_dimensionality_conditions() {
    // Dictionary, §33 and §36, with b the coordinate of the hidden root.
    let check = |name: &str, max: Entry, cond: &dyn Fn(&[Entry]) -> bool| {
        let s = alg(name);
        for v in weight_box(s.rank(), max) {
            assert_eq!(s.is_finite_dimensional(&v).unwrap(), cond(&v), "{name} {v:?}");
        }
    };
    let zero = |v: &[Entry]| v.iter().all(|&x| x == 0);
    check("F(4)", 4, &|v| match v[0] {
        0 => zero(v),
        1 => false,
        2 => v[1] == 0 && v[3] == 0,
        3 => v[3] == 2 * v[1] + 1,
        _ => true,
    });
    check("G(3)", 4, &|v| match v[0] {
        0 => zero(v),
        1 => false,
        2 => v[1] == 0,
        _ => true,
    });
    for (n, d) in [(1, 1), (2, 3), (-3, 1), (-1, 2), (3, 2)] {
        check(&format!("D(2,1;{n}/{d})"), 5, &|v| match v[0] {
            0 => zero(v),
            1 => (n * (v[2] + 1)).abs() == (d * (v[1] + 1)).abs(),
            _ => true,
        });
    }
    for (m, n) in [(3, 2), (3, 4), (5, 2), (5, 4), (7, 2), (4, 2), (4, 4), (6, 2), (8, 2)] {
        let k = m / 2;
        check(&format!("osp({m}|{n})"), 2, &|v| {
            let b = v[v.len() - 1] as usize;
            let so = &v[..k];
            if m % 2 == 1 || b + 2 <= k { b >= k || zero(&so[b..]) } else { b >= k || so[k - 2] == so[k - 1] }
        });
    }
    // Type I: every dominant weight, of any charge.
    let s = alg("sl(3|2)");
    assert!(s.is_finite_dimensional(&[1, 0, 2, -7]).unwrap() && !s.is_finite_dimensional(&[1, 0, -1, 0]).unwrap());
    assert!(s.check_highest_weight(&[1, 0]).is_err());
}

#[test]
fn atypicality_conditions() {
    let count = |s: &SuperAlgebra, v: &[Entry]| s.atypical_roots(v).unwrap().len();
    // The value a_1 must take for each root (Dictionary, §33).
    let f4 = alg("F(4)");
    for v in weight_box(4, 4) {
        let l = labels(&f4, &v);
        let (a4, a3, a2) = (v[1], v[2], v[3]);
        let values = [0, a2 + 1, a2 + 2 * a3 + 3, a2 + 2 * a3 + 2 * a4 + 5, 2 * a2 + 2 * a3 + 4, 2 * a2 + 2 * a3 + 2 * a4 + 6, 2 * a2 + 4 * a3 + 2 * a4 + 8, 3 * a2 + 4 * a3 + 2 * a4 + 9];
        assert_eq!(count(&f4, &v), values.iter().filter(|&&x| l[0] == q(x, 1)).count(), "{v:?}");
        if f4.is_finite_dimensional(&v).unwrap() && count(&f4, &v) == 0 {
            let p = (a2 + 1) * (a3 + 1) * (a4 + 1) * (a2 + a3 + 2) * (a3 + a4 + 2) * (a2 + 2 * a3 + 3) * (a2 + a3 + a4 + 3) * (a2 + 2 * a3 + 2 * a4 + 5) * (a2 + 2 * a3 + a4 + 4);
            // 2a_1 - 3a_2 - 4a_3 - 2a_4 - 9 = 3b - 9. The printed constant
            // 32/45 contradicts the general formula of §39 (and the modules
            // themselves, see `f4_typical_module`): it is 6 times too large.
            assert_eq!(Rational::from(f4.typical_dim(&v).unwrap()), q(16 * p * (3 * v[0] - 9), 135), "{v:?}");
        }
    }
    let g3 = alg("G(3)");
    for v in weight_box(3, 5) {
        let l = labels(&g3, &v);
        let (a2, a3) = (v[1], v[2]);
        let values = [0, a2 + 1, a2 + 3 * a3 + 4, 3 * a2 + 3 * a3 + 6, 3 * a2 + 6 * a3 + 9, 4 * a2 + 6 * a3 + 10];
        assert_eq!(count(&g3, &v), values.iter().filter(|&&x| l[0] == q(x, 1)).count(), "{v:?}");
        if g3.is_finite_dimensional(&v).unwrap() && count(&g3, &v) == 0 {
            let p = (a2 + 1) * (a3 + 1) * (a2 + a3 + 2) * (a2 + 3 * a3 + 4) * (a2 + 2 * a3 + 3) * (2 * a2 + 3 * a3 + 5);
            assert_eq!(Rational::from(g3.typical_dim(&v).unwrap()), q(8 * p * (2 * v[0] - 5), 15), "{v:?}");
        }
    }
    let alpha = q(2, 3);
    let d = alg("D(2,1;2/3)");
    for v in weight_box(3, 5) {
        let l = labels(&d, &v);
        let y = alpha.mul(&q(v[2] + 1, 1));
        let x = q(v[1] + 1, 1);
        let values = [Rational::ZERO, x.clone(), y.clone(), x.add(&y)];
        assert_eq!(count(&d, &v), values.iter().filter(|x| l[0] == **x).count(), "{v:?}");
        if v[0] > 1 && count(&d, &v) == 0 {
            // 16/(1+α) (a_2+1)(a_3+1)((1+α)b - 1 - α)
            assert_eq!(d.typical_dim(&v).unwrap(), Integer::from(16 * (v[1] + 1) * (v[2] + 1) * (v[0] - 1)), "{v:?}");
        }
    }
}

#[test]
fn degrees_of_atypicality() {
    // The trivial module has the largest possible degree, the defect.
    for (name, defect) in [("sl(2|1)", 1), ("sl(3|2)", 2), ("sl(3|3)", 3), ("osp(1|4)", 0), ("osp(3|2)", 1), ("osp(5|4)", 2), ("osp(4|4)", 2), ("osp(2|6)", 1), ("F(4)", 1), ("G(3)", 1), ("D(2,1;2/3)", 1)] {
        let s = alg(name);
        assert_eq!(s.atypicality(&vec![0; s.rank()]).unwrap(), defect, "{name}");
    }
    for v in weight_box(2, 6) {
        assert!(alg("osp(1|4)").is_typical(&v).unwrap());
        assert!(alg("osp(2|2)").atypicality(&v).unwrap() <= 1);
    }
}

#[test]
fn typical_dimensions_of_small_algebras() {
    // sl(1|2): π(b, j) has dimension 8j; osp(1|2): R_j has dimension 4j+1.
    let s = alg("sl(2|1)");
    for a in 0..5 {
        for c in -6..6 {
            let v = [a, c];
            // sl(2) spin a/2 at the top: j = (a+1)/2.
            match s.typical_dim(&v) {
                Ok(d) => assert_eq!(d, Integer::from(4 * (a + 1))),
                Err(_) => assert_eq!(s.atypicality(&v).unwrap(), 1),
            }
        }
    }
    for j2 in 0..9 {
        assert_eq!(alg("osp(1|2)").typical_dim(&[j2]).unwrap(), Integer::from(2 * j2 + 1));
    }
}

/// The dimension and superdimension of the module, from its construction,
/// after checking that both ways to restrict it to the even part agree.
fn build(s: &SuperAlgebra, v: &[Entry]) -> (usize, Entry) {
    let m = SuperModule::new(s, v, 3000).unwrap();
    let r = s.module_restriction(&m).unwrap();
    let (even, odd) = s.graded_dims(&r).unwrap();
    assert_eq!((&even + &odd, even - odd), (Integer::from(m.dim()), Integer::from(m.sdim())), "{s} {v:?}");
    // For sl(m|n) this is Brundan's formula.
    assert_eq!(s.graded_restriction(v).unwrap(), r, "{s} {v:?}");
    let a = s.atypical_roots(v).unwrap();
    if a.is_empty() || (a.len() == 1 && s.is_type_one()) {
        assert_eq!(s.formula_restriction(v, a.first().map(Vec::as_slice)).unwrap(), r, "{s} {v:?}");
    }
    if a.is_empty() {
        assert_eq!(s.typical_dim(v).unwrap(), Integer::from(m.dim()), "{s} {v:?}");
    }
    (m.dim(), m.sdim())
}

#[test]
fn adjoint_and_defining_modules() {
    for name in ALL {
        let s = alg(name);
        let (d0, d1) = s.dimensions();
        let (d, sd) = build(&s, &s.adjoint());
        assert_eq!(d, d0 + d1 - usize::from(s.is_degenerate()), "{name}");
        assert_eq!(sd.unsigned_abs(), (d0 - usize::from(s.is_degenerate())).abs_diff(d1) as u64, "{name}");
        let l = match s.family() {
            Family::Sl { m, n } => Some((m + n, *m as Entry - *n as Entry, usize::from(*m > 1))),
            Family::Osp { m, n } => Some((m + 2 * n, *m as Entry - 2 * *n as Entry, 1)),
            _ => None,
        };
        // Defining module: highest weight ε_1 (δ_1 for osp of type II).
        if let Some((d, sd, _)) = l {
            let r = s.rank();
            let mut labels = vec![Rational::ZERO; r];
            labels[0] = Rational::from(if s.is_odd(&crate::entry::unit_vec(r, 0)) && name.starts_with("osp(1") { 2 } else { 1 });
            let v = s.from_kac_labels(&labels).unwrap();
            let sign = if s.is_type_one() { 1 } else { -1 };
            assert_eq!(build(&s, &v), (d, sign * sd), "{name}");
        }
        assert_eq!(build(&s, &vec![0; s.rank()]), (1, 1), "{name}");
    }
}

#[test]
fn small_modules() {
    // Constructed modules against the formulas (inside `build`).
    for (name, max) in [("sl(2|1)", 3), ("osp(1|2)", 5), ("osp(1|4)", 2), ("osp(2|2)", 4), ("osp(3|2)", 3), ("osp(2|4)", 1), ("sl(2|2)", 1), ("D(2,1;2/3)", 2), ("D(2,1;1)", 2), ("sl(3|1)", 1)] {
        let s = alg(name);
        for v in weight_box(s.rank(), max).iter().filter(|v| s.is_finite_dimensional(v).unwrap()) {
            build(&s, v);
        }
    }
    // Atypical sl(1|2): 4j+1; the supersymmetric square of the module of
    // sl(3|2): 6 + 6 + 1.
    let s = alg("sl(2|1)");
    for j2 in 1..6 {
        let v = s.from_kac_labels(&rationals(&[j2, 0])).unwrap();
        assert_eq!(build(&s, &v), (2 * j2 as usize + 1, 1));
    }
    let s = alg("sl(3|2)");
    assert_eq!(build(&s, &s.from_kac_labels(&rationals(&[2, 0, 0, 0])).unwrap()), (13, 1));
}

/// Characters of `sl(m|n)` by Brundan's formula and by construction.
#[test]
fn sl_characters_match_constructed_modules() {
    let compare = |name: &str, max: Entry, charges: Entry, atypicality: usize, limit: i64| {
        let s = alg(name);
        let r = s.rank();
        let mut count = 0;
        for l in weight_box(r - 1, max) {
            for c in -charges..=charges {
                let v = [&l[..], &[c]].concat();
                if s.atypicality(&v).unwrap() >= atypicality && s.dim(&v).unwrap().to_i64().is_some_and(|d| d <= limit) {
                    build(&s, &v);
                    count += 1;
                }
            }
        }
        count
    };
    std::thread::scope(|t| {
        let runs = [("sl(2|1)", 3, 5, 0, 300, 20), ("sl(1|3)", 2, 6, 1, 300, 10), ("sl(2|2)", 3, 3, 0, 400, 20), ("sl(3|2)", 1, 8, 2, 400, 8), ("sl(2|3)", 1, 8, 2, 400, 8), ("sl(3|3)", 1, 2, 2, 300, 10), ("sl(4|2)", 1, 4, 2, 300, 10)];
        for (name, max, charges, atypicality, limit, least) in runs {
            t.spawn(move || {
                let n = compare(name, max, charges, atypicality, limit);
                assert!(n >= least, "{name}: only {n} weights");
            });
        }
    });
}

/// `dim` of the module of the partition `l` in the tensor powers of the
/// defining module of `gl(m|n)`: `det h_{l_i - i + j}`, with `Σ h_k t^k =
/// (1+t)^n / (1-t)^m`.
fn hook_schur_dim(l: &[Entry], m: usize, n: usize) -> Integer {
    let top = l[0] as usize + l.len();
    let mut h = vec![Integer::ZERO; top + 1];
    h[0] = Integer::ONE;
    for _ in 0..n {
        (1..=top).rev().for_each(|k| h[k] = &h[k] + &h[k - 1]);
    }
    for _ in 0..m {
        (1..=top).for_each(|k| h[k] = &h[k] + &h[k - 1]);
    }
    let size = l.len();
    let entry = |i: usize, j: usize| usize::try_from(l[i] - i as Entry + j as Entry).map_or(Rational::ZERO, |k| Rational::from(h[k].clone()));
    let mut a: Vec<Vec<Rational>> = (0..size).map(|i| (0..size).map(|j| entry(i, j)).collect()).collect();
    let mut det = Rational::ONE;
    for i in 0..size {
        let Some(p) = (i..size).find(|&p| !a[p][i].is_zero()) else { return Integer::ZERO };
        if p != i {
            a.swap(i, p);
            det = det.neg();
        }
        det = det.mul(&a[i][i]);
        for r in i + 1..size {
            let f = a[r][i].div(&a[i][i]).unwrap();
            for c in i..size {
                a[r][c] = a[r][c].sub(&f.mul(&a[i][c]));
            }
        }
    }
    det.to_integer().unwrap()
}

/// Polynomial modules, up to `sl(6|6)`, against the determinant formula, and
/// the general shape of characters too large to construct.
#[test]
fn large_sl_characters() {
    let cases: &[(usize, usize, &[Entry])] = &[
        (2, 2, &[1]), (2, 2, &[2, 1]), (3, 3, &[2, 2, 1]), (3, 3, &[4, 3, 1, 1]), (3, 2, &[5, 3, 2, 2, 1, 1]), (2, 4, &[3, 1, 1, 1]), (4, 4, &[3, 2, 1]), (4, 4, &[4, 4, 2, 2, 1]),
        (5, 5, &[3, 2, 2, 1]), (5, 5, &[5, 3, 3, 2, 1, 1, 1]), (6, 6, &[4, 2, 1, 1]), (6, 4, &[2, 2, 2, 1, 1, 1, 1]), (4, 6, &[7, 3, 1, 1, 1, 1]),
    ];
    let mut atypical = 0;
    for &(m, n, l) in cases {
        let s = SuperAlgebra::sl(m, n).unwrap();
        let row = |i: usize| l.get(i).copied().unwrap_or(0);
        // The first m rows, then the columns of the rest.
        let mut w: Vec<Entry> = (0..m).map(row).collect();
        w.extend((0..n).map(|j| (m..l.len()).filter(|&i| row(i) > j as Entry).count() as Entry));
        let labels: Vec<Rational> = (0..m + n - 1).map(|i| q(if i + 1 == m { w[i] + w[i + 1] } else { w[i] - w[i + 1] }, 1)).collect();
        let v = s.from_kac_labels(&labels).unwrap();
        atypical += (s.atypicality(&v).unwrap() > 1) as usize;
        let p = s.graded_restriction(&v).unwrap();
        let (even, odd) = s.graded_dims(&p).unwrap();
        assert_eq!(&even + &odd, hook_schur_dim(l, m, n), "sl({m}|{n}) {l:?}");
        assert_eq!(even - odd, s.sdim(&v).unwrap());
    }
    assert!(atypical >= 7, "{atypical}");
    for (name, v) in [("sl(4|4)", &[1, 0, 1, 0, 1, 0, 0][..]), ("sl(5|5)", &[1, 0, 0, 1, 1, 0, 0, 1, 0]), ("sl(5|3)", &[0, 1, 0, 0, 2, 0, 1]), ("sl(20|20)", &{
        let mut v = [0; 39];
        v[0] = 1;
        v[37] = 1;
        v
    })] {
        let s = alg(name);
        let p = s.graded_restriction(v).unwrap();
        assert!(p.terms().all(|(_, c)| c.is_positive()));
        // The top and the bottom are irreducible.
        let last = p.terms().map(|(e, _)| e[e.len() - 1]).max().unwrap();
        for d in [0, last] {
            let ends: Vec<_> = p.terms().filter(|(e, _)| e[e.len() - 1] == d).collect();
            assert!(ends.len() == 1 && ends[0].1.is_one(), "{name} {v:?}");
        }
    }
    // The adjoint module of sl(20|20) modulo its centre.
    let s = alg("sl(20|20)");
    assert_eq!(s.dim(&s.adjoint()).unwrap(), Integer::from(1598));
}

#[test]
fn large_modules_are_refused_at_once() {
    for (name, v) in [("sl(4|3)", &[1, 0, 0, 1, 1, 7][..]), ("sl(5|5)", &[1, 0, 0, 1, 1, 0, 0, 1, 0]), ("F(4)", &[9, 3, 3, 3])] {
        let e = SuperModule::new(&alg(name), v, 20_000).unwrap_err().to_string();
        assert!(e.contains("too large to construct"), "{name}: {e}");
    }
}

#[test]
fn fractional_charges() {
    let s = SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 6).unwrap();
    for k in -9..9 {
        let v = s.from_kac_labels(&[q(1, 1), q(k, 6)]).unwrap();
        let (d, _) = build(&s, &v);
        assert_eq!(d == 8, k != 0 && k != -12, "{k}");
    }
    // The even part acts as for unit 1.
    let (a, b) = (alg("sl(2|1)"), SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 2).unwrap());
    let scaled = a.branch(&[1, 4]).unwrap().map_terms(2, |e| Ok(vec![e[0], 2 * e[1]])).unwrap();
    assert_eq!(b.branch(&[1, 8]).unwrap(), scaled);
}

#[test]
fn f4_typical_module() {
    // Settles the constant of the Dictionary's formula (see
    // `atypicality_conditions`): the printed one gives 3072 here, and 12288
    // in the next test.
    let s = alg("F(4)");
    assert_eq!(build(&s, &[5, 0, 0, 0]), (512, 0));
}

#[test]
fn f4_typical_module_with_spin() {
    assert_eq!(build(&alg("F(4)"), &[4, 0, 0, 1]), (2048, 0));
}

#[test]
fn g3_typical_module() {
    assert_eq!(build(&alg("G(3)"), &[4, 0, 0]), (192, 0));
}

#[test]
fn matrix_entries_stay_small() {
    // Without lattice reduction the entries of this module overflow.
    let m = SuperModule::new(&alg("G(3)"), &[4, 1, 0], 3000).unwrap();
    assert_eq!(m.dim(), 1344);
    let largest = m.e.iter().chain(&m.f).flat_map(|x| x.triples()).map(|t| t.2.abs()).max().unwrap();
    assert!(largest < 100_000, "{largest}");
}

#[test]
fn restriction_of_the_adjoint() {
    let s = alg("F(4)");
    assert_eq!(s.branch_parity(&s.adjoint(), false).unwrap().to_string(), "1X[2,0,0,0] +1X[0,0,1,0]");
    assert_eq!(s.branch_parity(&s.adjoint(), true).unwrap().to_string(), "1X[1,0,0,1]");
    let e = s.dim(&[1, 0, 0, 0]).unwrap_err().to_string();
    assert!(e.contains("not the highest weight"), "{e}");
    assert!(SuperModule::new(&s, &[4, 0, 0, 0], 100).is_err());
}

fn tensor(s: &SuperAlgebra, v: &[Entry], w: &[Entry]) -> Poly {
    s.tensor(&Poly::x(v), &Poly::x(w)).unwrap()
}

/// The dimension and superdimension of `V ⊗ W` against its factors.
fn check_tensor(s: &SuperAlgebra, v: &[Entry], w: &[Entry]) {
    let t = s.graded_tensor(v, w).unwrap();
    let r = s.rank();
    let (mut d, mut sd) = (Integer::ZERO, Integer::ZERO);
    for (e, c) in t.terms() {
        d += s.dim(&e[..r]).unwrap() * c;
        let x = s.sdim(&e[..r]).unwrap() * c;
        if e[r].rem_euclid(2) == 0 { sd += x } else { sd -= x }
    }
    assert_eq!(d, s.dim(v).unwrap() * s.dim(w).unwrap(), "{s} {v:?} {w:?}");
    assert_eq!(sd, s.sdim(v).unwrap() * s.sdim(w).unwrap(), "{s} {v:?} {w:?}");
    let swapped = s.graded_tensor(w, v).unwrap();
    assert_eq!(t, swapped, "{s} {v:?} {w:?}");
}

#[test]
fn tensor_products_osp12() {
    // R_i ⊗ R_j = ⊕ R_k, k = |i-j|, |i-j|+1/2, .., i+j (Dictionary, §52).
    let s = alg("osp(1|2)");
    for i in 0..5 {
        for j in 0..5 {
            let expected = Poly::from_terms(1, ((i - j as Entry).abs()..=i + j).map(|k| (vec![k], Integer::ONE))).unwrap();
            assert_eq!(tensor(&s, &[i], &[j]), expected);
        }
    }
}

#[test]
fn tensor_products_sl21() {
    // Typical ⊗ typical without atypical factors (Dictionary, §53):
    // ⊕_{n=0}^{2 min} π(b, j-n) ⊕_{n=1}^{2 min - 1} π(b, j-n)
    // ⊕_{n=0}^{2 min - 1} (π(b+½, j-½-n) ⊕ π(b-½, j-½-n)).
    // Here π(b, j) has top sl(2)-spin j - ½ and labels a_1 = 2j - 1,
    // a_2 = -b - j: b = ∓j gives (λ+ρ, β) = 0 for the two odd roots.
    let s = SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 5).unwrap();
    let pi = |b: &Rational, j2: Entry| s.from_kac_labels(&[q(j2 - 1, 1), b.neg().sub(&q(j2, 2))]).unwrap();
    for (j1, j2) in [(1, 1), (1, 2), (2, 2), (3, 2), (3, 3)] {
        let (b1, b2) = (q(1, 5), q(2, 5));
        let b = b1.add(&b2);
        let m = j1.min(j2);
        let mut terms = Vec::new();
        for n in 0..=m {
            terms.extend((j1 + j2 - 2 * n > 0).then(|| pi(&b, j1 + j2 - 2 * n)));
        }
        for n in 1..m {
            terms.push(pi(&b, j1 + j2 - 2 * n));
        }
        for n in 0..m {
            for h in [q(1, 2), q(-1, 2)] {
                terms.push(pi(&b.add(&h), j1 + j2 - 1 - 2 * n));
            }
        }
        let expected = Poly::from_terms(2, terms.into_iter().map(|v| (v, Integer::ONE))).unwrap();
        let t = tensor(&s, &pi(&b1, j1), &pi(&b2, j2));
        assert_eq!(t, expected, "{j1} {j2}");
        assert!(s.splits(&t).unwrap());
    }
}

#[test]
fn tensor_products_of_defining_modules() {
    // V ⊗ V = S²V + Λ²V for sl(m|n), of dimensions known from super
    // Young tableaux; V ⊗ V* has the trivial module as a factor, twice for
    // sl(n|n).
    let s = alg("sl(3|2)");
    let v = s.from_kac_labels(&rationals(&[1, 0, 0, 0])).unwrap();
    let t = tensor(&s, &v, &v);
    let mut dims: Vec<Integer> = t.terms().map(|(e, _)| s.dim(e).unwrap()).collect();
    dims.sort();
    assert_eq!(dims, [Integer::from(12), Integer::from(13)]);
    let dual = |s: &SuperAlgebra| {
        // Highest weight -δ_n.
        let r = s.rank();
        let mut l = vec![Rational::ZERO; r];
        l[r - 1] = Rational::ONE;
        s.from_kac_labels(&l).unwrap()
    };
    assert_eq!(tensor(&s, &v, &dual(&s)), Poly::x(&s.adjoint()).add(&Poly::x(&[0; 4])).unwrap());
    let s = alg("sl(2|2)");
    let v = s.from_kac_labels(&rationals(&[1, 0, 0])).unwrap();
    let t = tensor(&s, &v, &dual(&s));
    assert_eq!(t, Poly::x(&s.adjoint()).add(&Poly::monomial(Integer::from(2), &[0; 3])).unwrap());
    assert!(!s.splits(&t).unwrap());
    // osp(M|2n): the same with the invariant form; Λ² or S² is the adjoint.
    let s = alg("osp(3|2)");
    let t = tensor(&s, &[0, 1], &[0, 1]);
    assert_eq!(t.coef_of(&s.adjoint()).unwrap(), Integer::ONE);
    assert_eq!(t.coef_of(&[0, 0]).unwrap(), Integer::ONE);
    assert_eq!(t.len(), 3);
}

#[test]
fn tensor_products_small() {
    for name in ["sl(2|1)", "sl(2|2)", "osp(1|4)", "osp(2|2)", "osp(3|2)", "osp(4|2)", "D(2,1;2/3)", "sl(3|1)"] {
        let s = alg(name);
        let v: Vec<_> = weight_box(s.rank(), 2).into_iter().filter(|v| v.iter().sum::<Entry>() <= 3 && s.is_finite_dimensional(v).unwrap()).take(9).collect();
        for (i, a) in v.iter().enumerate() {
            for b in &v[i..] {
                check_tensor(&s, a, b);
            }
        }
    }
}

#[test]
fn tensor_squares_of_adjoints() {
    for name in ["F(4)", "G(3)", "sl(3|2)", "sl(2|2)", "osp(5|2)", "osp(2|4)", "osp(1|6)"] {
        let s = alg(name);
        check_tensor(&s, &s.adjoint(), &s.adjoint());
    }
}

#[test]
fn not_a_restriction() {
    let s = alg("osp(3|2)");
    assert!(s.composition_factors(&Poly::x(&[1, 1, 0])).is_err());
}

fn assert_verified(s: &SuperAlgebra, v: &[Entry]) {
    let m = SuperModule::new(s, v, 3000).unwrap();
    for c in m.verify().unwrap() {
        assert!(c.passed, "{s} {v:?}: {}", c.name);
    }
}

#[test]
fn relations_in_adjoint_modules() {
    for name in ALL {
        let s = alg(name);
        assert_verified(&s, &s.adjoint());
        assert_verified(&s, &vec![0; s.rank()]);
    }
}

#[test]
fn relations_in_small_modules() {
    for (name, max) in [("sl(2|1)", 3), ("osp(1|2)", 5), ("osp(1|4)", 2), ("osp(2|2)", 3), ("osp(3|2)", 3), ("osp(2|4)", 1), ("sl(2|2)", 1), ("D(2,1;2/3)", 2), ("D(2,1;-3)", 2), ("osp(3|4)", 1)] {
        let s = alg(name);
        for v in weight_box(s.rank(), max).iter().filter(|v| s.is_finite_dimensional(v).unwrap()) {
            assert_verified(&s, v);
        }
    }
    // Labels that need the odd generator to be rescaled.
    let s = SuperAlgebra::with_charge_unit(Family::Sl { m: 2, n: 1 }, 3).unwrap();
    let v = s.from_kac_labels(&[q(2, 1), q(1, 3)]).unwrap();
    assert_eq!(SuperModule::new(&s, &v, 100).unwrap().odd_scale(), 3);
    assert_verified(&s, &v);
}

#[test]
fn relations_in_larger_modules() {
    for (name, v) in [("F(4)", vec![4, 0, 0, 0]), ("G(3)", vec![4, 0, 0]), ("G(3)", vec![4, 1, 0]), ("sl(3|2)", vec![1, 1, 1, 2]), ("osp(5|4)", vec![0, 0, 1, 1])] {
        assert_verified(&alg(name), &v);
    }
}

#[test]
fn a_wrong_module_is_detected() {
    let s = alg("osp(3|2)");
    let mut m = SuperModule::new(&s, &s.adjoint(), 100).unwrap();
    let (i, j, _) = m.e[1].triples().next().unwrap();
    m.e[1].add_at(i, j, 1).unwrap();
    assert!(m.verify().unwrap().iter().any(|c| !c.passed));
}

#[test]
fn root_vectors() {
    let s = alg("osp(1|2)");
    let m = SuperModule::new(&s, &[1], 10).unwrap();
    // [e, e] = 2e² is a root vector for the even root 2δ.
    let e = m.e(0).unwrap();
    assert_eq!(m.root_vector(&[2]).unwrap(), e.mul(e).unwrap().scale(2).unwrap());
    assert!(m.root_vector(&[3]).is_err() && m.root_vector(&[0]).is_err() && m.root_vector(&[1, 0]).is_err());
    let s = alg("sl(2|1)");
    let m = SuperModule::new(&s, &[1, 1], 10).unwrap();
    assert_eq!(m.root_vector(&[-1, -1]).unwrap().nnz(), 1);
}

#[test]
fn casimir_eigenvalues() {
    // Zero on the trivial and the adjoint module when the Killing form
    // vanishes: osp(2n+2|2n), D(2,1;α) (Dictionary, §23).
    for name in ["osp(4|2)", "osp(6|4)", "D(2,1;2/3)"] {
        let s = alg(name);
        assert!(s.casimir(&s.adjoint()).unwrap().is_zero(), "{name}");
    }
    for name in ["F(4)", "G(3)", "sl(3|2)", "osp(3|2)", "osp(1|4)"] {
        let s = alg(name);
        assert!(!s.casimir(&s.adjoint()).unwrap().is_zero(), "{name}");
    }
    // Atypical modules of sl(1|2) and trivial modules: 0.
    let s = alg("sl(2|1)");
    for j in 0..5 {
        assert!(s.casimir(&s.from_kac_labels(&rationals(&[j, 0])).unwrap()).unwrap().is_zero());
    }
    // osp(1|2): proportional to j(j+1/2).
    let s = alg("osp(1|2)");
    for j2 in 0..6 {
        assert_eq!(s.casimir(&[j2]).unwrap(), q(j2 * (j2 + 1), 1));
    }
    assert!(alg("sl(2|2)").casimir(&[0; 3]).is_err());
}
