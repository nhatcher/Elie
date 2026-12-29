//! Times characters of modules of `q(n)`.
use elie::QueerAlgebra;
use std::time::Instant;

fn main() {
    for l in [&[4, 3, 2, 1, 0, 0][..], &[7, 5, 4, 2, 1, 0], &[8, 7, 5, 4, 2, 1, 0, 0], &[8, 7, 6, 5, 4, 3, 2, 1], &[5, 4, 3, 2, 1, 0, 0, 0, 0, 0], &[3, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0]] {
        let q = QueerAlgebra::new(l.len()).unwrap();
        let v = q.from_partition(l).unwrap();
        let t = Instant::now();
        println!("{q} {l:?}: dim {}, {} terms, {:.2?}", q.dim(&v).unwrap(), q.branch(&v).unwrap().len(), t.elapsed());
    }
}
