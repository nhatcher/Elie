//! Multiplicities for large weights (the C LiE truncates intermediate
//! products to 16 bits in Freudenthal's formula and gets these wrong).
use elie::{rep, Group};
fn main() -> elie::Result<()> {
    let a1: Group = "A1".parse()?;
    println!("A1 [70000] mult of [0]: {}", rep::dom_char_mult(&a1, &[70000], &[0])?);
    println!("A1 [40000] mult of [0]: {}", rep::dom_char_mult(&a1, &[40000], &[0])?);
    let a2: Group = "A2".parse()?;
    println!("A2 [300,300] mult of [0,0]: {}", rep::dom_char_mult(&a2, &[300, 300], &[0, 0])?);
    Ok(())
}
