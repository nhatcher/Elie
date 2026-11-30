//! Find Kazhdan–Lusztig polynomials with large degree or coefficients
//! (used to pick golden test cases). `cargo run --release --example kl_search`
use elie::{coxeter, Group};

fn main() -> elie::Result<()> {
    for name in ["D4", "A5", "B4"] {
        let g: Group = name.parse()?;
        let long = g.long_word()?;
        let mut found = 0;
        // y = prefixes of the long word, x = prefixes with a letter removed.
        for ly in (6..=long.len()).rev() {
            let y = g.reduce(&long[..ly])?;
            for lx in 0..ly.min(6) {
                let x = g.reduce(&long[..lx])?;
                let p = coxeter::kl_poly(&g, &x, &y)?;
                let big = p.terms().any(|(e, c)| e[0] >= 2 || c.to_i64().unwrap_or(9) >= 2);
                if big && found < 3 {
                    println!("KL_poly({:?},{:?},{name}) = {p}", x, y);
                    found += 1;
                }
            }
        }
    }
    Ok(())
}
