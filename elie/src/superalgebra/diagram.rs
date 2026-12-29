//! Dynkin diagrams of simple root systems.

use super::{SimpleSystem, SuperAlgebra};
use crate::rational::Rational;
use crate::Entry;
use std::fmt::Write;

/// The kind of a node.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NodeKind {
    /// An even root (white, `O`).
    Even,
    /// An odd root of length zero (grey, `X`).
    Isotropic,
    /// An odd root of non-zero length (black, `@`).
    NonIsotropic,
}

/// A bond between nodes `from < to` (0-based).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bond {
    pub from: usize,
    pub to: usize,
    /// Number of lines: the larger of `|α_i(h_j)|` and `|α_j(h_i)|`, counting
    /// only `h`'s of non-isotropic roots; 1 between two isotropic roots.
    pub lines: usize,
    /// For a multiple bond, the end with the shorter root.
    pub short: Option<usize>,
}

/// A Dynkin diagram.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dynkin {
    pub nodes: Vec<NodeKind>,
    pub bonds: Vec<Bond>,
}

/// `|x|` for a label at a non-isotropic root, which is an integer.
fn magnitude(x: &Rational) -> usize {
    x.numer().abs().to_i64().unwrap_or(1) as usize
}

impl SimpleSystem {
    /// The Dynkin diagram.
    pub fn dynkin(&self, s: &SuperAlgebra) -> Dynkin {
        let kind = |i: usize| match (s.is_odd(&self.roots[i]), self.is_isotropic(s, i)) {
            (false, _) => NodeKind::Even,
            (true, true) => NodeKind::Isotropic,
            (true, false) => NodeKind::NonIsotropic,
        };
        let nodes: Vec<NodeKind> = (0..self.roots.len()).map(kind).collect();
        let cartan = self.cartan(s);
        let mut bonds = Vec::new();
        for i in 0..nodes.len() {
            for j in i + 1..nodes.len() {
                if cartan[i][j].is_zero() && cartan[j][i].is_zero() {
                    continue;
                }
                // α_i(h_j) is large when α_j is short.
                let at = |x: usize, y: usize| if nodes[y] == NodeKind::Isotropic { 0 } else { magnitude(&cartan[x][y]) };
                let (toward_j, toward_i) = (at(i, j), at(j, i));
                let lines = toward_i.max(toward_j).max(1);
                let short = (lines > 1 && toward_i != toward_j).then_some(if toward_j > toward_i { j } else { i });
                bonds.push(Bond { from: i, to: j, lines, short });
            }
        }
        Dynkin { nodes, bonds }
    }
}

impl NodeKind {
    /// The character used in text diagrams.
    pub fn symbol(self) -> char {
        match self {
            NodeKind::Even => 'O',
            NodeKind::Isotropic => 'X',
            NodeKind::NonIsotropic => '@',
        }
    }
}

impl SuperAlgebra {
    /// The distinguished Dynkin diagram as text, in the style of
    /// [`crate::Group::diagram`]: `O` even, `X` odd isotropic, `@` odd
    /// non-isotropic.
    pub fn diagram(&self) -> String {
        let d = self.distinguished().dynkin(self);
        let r = d.nodes.len();
        let bond = |i: usize, j: usize| d.bonds.iter().find(|b| (b.from, b.to) == (i, j));
        // A chain, except that the last two nodes may both hang off one node.
        let fork = r >= 3 && bond(r - 2, r - 1).is_none();
        let chain: Vec<usize> = (0..r).filter(|&i| !fork || i != r - 2).collect();
        let mut o = String::from("\n");
        if fork {
            let pad = " ".repeat(4 * (r - 3));
            writeln!(o, "{pad}{} {}\n{pad}|\n{pad}|", d.nodes[r - 2].symbol(), r - 1).unwrap();
        }
        for (k, &i) in chain.iter().enumerate() {
            o.push(d.nodes[i].symbol());
            if let Some(&j) = chain.get(k + 1) {
                o.push_str(match bond(i, j).expect("a connected diagram") {
                    Bond { lines: 1, .. } => "---",
                    Bond { short: Some(s), .. } if *s == j => "=>=",
                    Bond { short: Some(_), .. } => "=<=",
                    _ => "===",
                });
            }
        }
        // Multiplicity of triple bonds, above them.
        for b in d.bonds.iter().filter(|b| b.lines > 2) {
            o.insert_str(1, &format!("{}{}\n", " ".repeat(4 * b.from + 2), b.lines));
        }
        o.push('\n');
        for i in chain {
            write!(o, "{:<4}", i + 1).unwrap();
        }
        writeln!(o, "\n{self}\n").unwrap();
        o
    }

    /// The simple root systems up to isomorphism of their Dynkin diagrams
    /// (compared through the form on the simple roots, up to a factor and to
    /// the order of the roots), distinguished one first.
    pub fn dynkin_classes(&self) -> crate::Result<Vec<SimpleSystem>> {
        let mut out: Vec<(Vec<Vec<Rational>>, Vec<bool>, SimpleSystem)> = Vec::new();
        for x in self.simple_systems()? {
            let gram: Vec<Vec<Rational>> = x.roots.iter().map(|a| x.roots.iter().map(|b| self.form(a, b)).collect()).collect();
            let odd: Vec<bool> = x.roots.iter().map(|a| self.is_odd(a)).collect();
            if !out.iter().any(|(g, o, _)| isomorphic(g, o, &gram, &odd)) {
                out.push((gram, odd, x));
            }
        }
        Ok(out.into_iter().map(|(_, _, x)| x).collect())
    }
}

/// Whether some reordering makes `b` proportional to `a`, with the same
/// parities. Backtracking; diagrams are connected and nearly linear, so this
/// is fast.
fn isomorphic(a: &[Vec<Rational>], pa: &[bool], b: &[Vec<Rational>], pb: &[bool]) -> bool {
    fn extend(a: &[Vec<Rational>], pa: &[bool], b: &[Vec<Rational>], pb: &[bool], order: &[usize], map: &mut Vec<usize>, factor: Option<Rational>) -> bool {
        let k = map.len();
        if k == order.len() {
            return true;
        }
        let i = order[k];
        (0..b.len()).any(|j| {
            if map.contains(&j) || pa[i] != pb[j] {
                return false;
            }
            let mut f = factor.clone();
            map.push(j);
            let fits = (0..=k).all(|l| {
                let (x, y) = (&a[i][order[l]], &b[j][map[l]]);
                match (x.is_zero(), y.is_zero(), &f) {
                    (true, true, _) => true,
                    (false, false, Some(f)) => x.mul(f) == *y,
                    (false, false, None) => {
                        f = y.div(x).ok();
                        true
                    }
                    _ => false,
                }
            });
            let ok = fits && extend(a, pa, b, pb, order, map, f);
            map.pop();
            ok
        })
    }
    // Visit the nodes of `a` so that each is joined to an earlier one.
    let mut order = vec![0];
    while order.len() < a.len() {
        let next = (0..a.len()).find(|i| !order.contains(i) && order.iter().any(|&j| !a[*i][j].is_zero()));
        order.push(next.unwrap_or_else(|| (0..a.len()).find(|i| !order.contains(i)).expect("nodes left")));
    }
    extend(a, pa, b, pb, &order, &mut Vec::new(), None)
}

impl SimpleSystem {
    /// The roots as text, e.g. `α1+α2, -α2`.
    pub fn describe(&self) -> String {
        self.roots.iter().map(|r| root_name(r)).collect::<Vec<_>>().join(", ")
    }
}

fn root_name(r: &[Entry]) -> String {
    let mut s = String::new();
    for (i, &c) in r.iter().enumerate().filter(|&(_, &c)| c != 0) {
        if c < 0 {
            s.push('-');
        } else if !s.is_empty() {
            s.push('+');
        }
        if c.abs() != 1 {
            write!(s, "{}", c.abs()).unwrap();
        }
        write!(s, "α{}", i + 1).unwrap();
    }
    s
}
