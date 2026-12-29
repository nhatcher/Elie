//! Times the construction of atypical modules of superalgebras.
use elie::superalgebra::SuperModule;
use elie::SuperAlgebra;
use std::time::Instant;

fn main() {
    let cases: &[(&str, &[i64])] = &[
        ("sl(3|2)", &[1, 1, 1, 2]),
        ("sl(3|3)", &[1, 0, 0, 1, 0]),
        ("osp(3|2)", &[8, 9]),
        ("osp(5|4)", &[0, 0, 1, 1]),
        ("F(4)", &[4, 0, 0, 0]),
        ("F(4)", &[4, 0, 0, 1]),
        ("G(3)", &[4, 1, 0]),
        ("D(2,1;2/3)", &[4, 4, 4]),
        ("osp(6|4)", &[0, 0, 0, 2, 0]),
        ("sl(3|3)", &[2, 1, 1, 1, 1]),
        ("osp(5|4)", &[1, 0, 0, 2]),
        ("osp(5|4)", &[0, 0, 1, 2]),
        // Not finished after 100 s: ("sl(4|3)", &[1, 0, 0, 1, 1, 7]).
        ("F(4)", &[4, 0, 1, 0]),
        ("F(4)", &[4, 1, 0, 0]),
    ];
    // One thread per case; each prints when it is done.
    std::thread::scope(|scope| {
        for (name, v) in cases {
            scope.spawn(move || {
                let s: SuperAlgebra = name.parse().unwrap();
                let t = Instant::now();
                match SuperModule::new(&s, v, 20_000) {
                    Ok(m) => {
                        let most = m.weight_spaces().iter().map(|w| w.dim).max().unwrap();
                        println!("{name} {v:?}: dim {}, largest multiplicity {most}, atypicality {}, {:.2?}", m.dim(), s.atypicality(v).unwrap(), t.elapsed())
                    }
                    Err(e) => println!("{name} {v:?}: {e} ({:.2?})", t.elapsed()),
                }
            });
        }
    });
}
