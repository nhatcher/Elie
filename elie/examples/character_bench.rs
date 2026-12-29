//! Times atypical characters.
use elie::SuperAlgebra;
use std::time::Instant;

fn main() {
    let cases: &[(&str, &[i64])] = &[
        ("sl(3|3)", &[2, 1, 1, 1, 1]),
        ("sl(4|3)", &[1, 0, 0, 1, 1, 7]),
        ("sl(4|4)", &[1, 1, 1, 1, 1, 1, 0]),
        ("sl(5|5)", &[0, 0, 0, 0, 0, 0, 0, 0, 0]),
        ("sl(5|5)", &[1, 0, 0, 1, 1, 0, 0, 1, 0]),
        ("sl(6|6)", &[1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0]),
        ("sl(10|2)", &[1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 10]),
        ("sl(8|8)", &[0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0]),
        ("sl(6|6)", &[1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1]),
        ("sl(20|20)", &[1; 39]),
        ("osp(5|4)", &[1, 0, 1, 2]),
        ("osp(6|6)", &[0, 1, 1, 0, 1, 2]),
        ("osp(7|6)", &[0, 0, 0, 0, 0, 3]),
        ("osp(8|6)", &[0, 0, 0, 0, 0, 1, 1]),
        ("osp(8|8)", &[0, 0, 0, 0, 0, 0, 1, 0]),
        ("osp(9|8)", &[0, 0, 0, 0, 0, 0, 1, 1]),
        ("osp(10|10)", &[0, 0, 0, 0, 0, 0, 0, 0, 1, 0]),
        ("osp(3|2)", &[400, 199]),
        ("D(2,1;1)", &[40, 76, 0]),
        ("F(4)", &[4, 0, 1, 0]),
        ("F(4)", &[4, 0, 9, 0]),
        ("G(3)", &[3, 0, 2]),
        ("G(3)", &[3, 0, 20]),
    ];
    // One thread per case; each prints when it is done.
    std::thread::scope(|scope| {
        for (name, v) in cases {
            scope.spawn(move || {
                let s: SuperAlgebra = name.parse().unwrap();
                let t = Instant::now();
                match s.graded_restriction(v) {
                    Ok(p) => println!("{name} {v:?}: dim {}, {} components, atypicality {}, {:.2?}", s.dim(v).unwrap(), p.len(), s.atypicality(v).unwrap(), t.elapsed()),
                    Err(e) => println!("{name} {v:?}: {e} ({:.2?})", t.elapsed()),
                }
            });
        }
    });
}
