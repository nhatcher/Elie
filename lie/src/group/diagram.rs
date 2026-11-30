//! Text drawing of Dynkin diagrams (port of `box/diagram.c`).

use super::{Group, LieType};
use std::fmt::Write;

/// The Dynkin diagram of `g`, exactly as LiE's `diagram` prints it.
pub fn diagram(g: &Group) -> String {
    let mut o = String::from("\n");
    let mut offset = 0;
    for c in g.components() {
        let r = c.rank();
        let t = c.lie_type();
        let labels = |o: &mut String, range: std::ops::RangeInclusive<usize>| {
            for i in range {
                write!(o, "{:<4}", offset + i).unwrap();
            }
        };
        if r < 12 {
            match t {
                LieType::A => {
                    o.push_str(&"O---".repeat(r - 1));
                    o.push_str("O\n");
                    labels(&mut o, 1..=r);
                    o.push('\n');
                }
                LieType::B | LieType::C => {
                    o.push_str(&"O---".repeat(r - 2));
                    o.push_str(if t == LieType::B { "O=>=O\n" } else { "O=<=O\n" });
                    labels(&mut o, 1..=r);
                    o.push('\n');
                }
                LieType::D => {
                    for j in 0..3 {
                        o.push_str(&" ".repeat(4 * (r - 3)));
                        if j > 0 {
                            o.push_str("|\n");
                        } else {
                            writeln!(o, "O {}", offset + r - 1).unwrap();
                        }
                    }
                    o.push_str(&"O---".repeat(r - 2));
                    o.push_str("O\n");
                    labels(&mut o, 1..=r - 2);
                    writeln!(o, "{}", offset + r).unwrap();
                }
                LieType::E => {
                    writeln!(o, "        O {}\n        |\n        |", offset + 2).unwrap();
                    o.push_str(&"O---".repeat(r - 2));
                    o.push_str("O\n");
                    for i in (1..=r).filter(|&i| i != 2) {
                        write!(o, "{:<4}", offset + i).unwrap();
                    }
                    o.push('\n');
                }
                LieType::F => {
                    o.push_str("O---O=>=O---O\n");
                    labels(&mut o, 1..=4);
                    o.push('\n');
                }
                LieType::G => {
                    writeln!(o, "  3\nO=<=O\n{:<4}{}", offset + 1, offset + 2).unwrap();
                }
            }
        } else {
            if t == LieType::D {
                for i in 0..3 {
                    o.push_str(&" ".repeat(32));
                    if i > 0 {
                        o.push_str("|\n");
                    } else {
                        writeln!(o, "O {}", offset + r - 1).unwrap();
                    }
                }
            }
            let bond = match t {
                LieType::B => "=>=",
                LieType::C => "=<=",
                _ => "---",
            };
            writeln!(o, "O---O---O---O-- . . . --O---O---O{bond}O").unwrap();
            labels(&mut o, 1..=4);
            o.push_str(&" ".repeat(8));
            let from = r - if t == LieType::D { 4 } else { 3 };
            for i in from..=r {
                if t != LieType::D || i != r - 1 {
                    write!(o, "{:<4}", offset + i).unwrap();
                }
            }
            o.push('\n');
        }
        writeln!(o, "{c}\n").unwrap();
        offset += r;
    }
    let t = g.toral_dim();
    if t > 0 {
        if g.num_components() > 0 {
            writeln!(o, "With {t}-dimensional central torus.\n").unwrap();
        } else {
            writeln!(o, "A {t}-dimensional torus.\n").unwrap();
        }
    } else if g.num_components() == 0 {
        o.push_str("Trivial group.\n\n");
    }
    o
}

#[cfg(test)]
mod tests {
    #[test]
    fn d5b2t1() {
        let g: crate::group::Group = "D5B2T1".parse().unwrap();
        let expected = "\n        O 4\n        |\n        |\nO---O---O---O\n1   2   3   5\nD5\n\nO=>=O\n6   7   \nB2\n\nWith 1-dimensional central torus.\n\n";
        assert_eq!(super::diagram(&g), expected);
    }
}
