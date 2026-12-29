//! Times characters of modules of `q(n)`.
use elie::QueerAlgebra;
use std::time::Instant;

fn main() {
    for l in [&[4, 3, 2, 1, 0, 0][..], &[7, 5, 4, 2, 1, 0], &[8, 7, 5, 4, 2, 1, 0, 0], &[8, 7, 6, 5, 4, 3, 2, 1], &[5, 4, 3, 2, 1, 0, 0, 0, 0, 0], &[3, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        // Atypical, with both signs.
        &[1, 0, 0, 0, 0, 0, 0, -1], &[100, -100], &[9, 6, 3, -3, -6, -9], &[20, 10, 0, 0, -10, -20], &[7, 5, 3, 1, -1, -3, -5, -7], &[3, 1, 0, 0, 0, 0, 0, 0, -1, -3], &[2, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, -2]] {
        let q = QueerAlgebra::new(l.len()).unwrap();
        let v = q.from_partition(l).unwrap();
        let t = Instant::now();
        println!("{q} {l:?}: dim {}, {} terms, {:.2?}", q.dim(&v).unwrap(), q.branch(&v).unwrap().len(), t.elapsed());
    }
}
