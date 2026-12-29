use super::*;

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
