//! Rough timing of a few heavy computations (compare with the C LiE).
//! Run with `cargo run --release --example bench`.

use elie::{rep, Group, Poly};
use std::time::Instant;

fn main() -> elie::Result<()> {
    let f4: Group = "F4".parse()?;
    let t = Instant::now();
    let dc = rep::dom_char(&f4, &[6, 6, 6, 6])?;
    println!("dom_char([6,6,6,6],F4): {} terms in {:?}", dc.len(), t.elapsed());

    let e8: Group = "E8".parse()?;
    let t = Instant::now();
    let p = rep::tensor(&e8, &Poly::x(&[1, 1, 0, 0, 0, 0, 1, 1]), &Poly::x(&[1, 0, 0, 0, 0, 0, 1, 1]))?;
    println!("tensor(E8): {} terms in {:?}", p.len(), t.elapsed());

    let a5: Group = "A5".parse()?;
    let t = Instant::now();
    let p = rep::sym_alt_tensor(&a5, false, 6, &Poly::x(&[0, 1, 0, 0, 0]))?;
    println!("sym_tensor(6,[0,1,0,0,0],A5): {} terms in {:?}", p.len(), t.elapsed());
    Ok(())
}
