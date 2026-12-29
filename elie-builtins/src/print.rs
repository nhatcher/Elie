//! Printing values exactly as LiE does (port of `print_vector`,
//! `print_matrix` and `print_poly` from `print.c`, without the 5-column
//! left margin of the LiE console).

use crate::value::Value;
use elie::{Entry, Integer, Matrix, Order, Poly};
use std::fmt::Write;

/// LiE wraps vectors and polynomials at this column.
const RIGHT_MARGIN: usize = 70;

/// LiE's console prints values after a 5-column margin, and counts columns
/// from the start of the line. We do not print the margin but count it, so
/// that lines wrap at the same places.
const LMARGIN: usize = 5;

/// Column widths: the width of the maximum, or of the minimum if it is
/// "more negative" than the maximum is positive (LiE's `max_entry_widths`).
fn max_entry_widths(rows: &[&[Entry]], ncols: usize) -> Vec<usize> {
    (0..ncols)
        .map(|j| {
            let (mut min, mut max) = (0, 0);
            for r in rows {
                let e = r[j];
                if e > max {
                    max = e;
                } else if e < min {
                    min = e;
                }
            }
            (if min < -(max / 10) { min } else { max }).to_string().len()
        })
        .collect()
}

/// Print a row starting at column `start_col`; returns the column reached
/// (or the right margin if the row wrapped).
fn print_row(out: &mut String, v: &[Entry], width: Option<&[usize]>, start_col: usize) -> usize {
    let mut wrapped = false;
    out.push('[');
    let mut col = start_col + 1;
    for (i, &x) in v.iter().enumerate() {
        let s = match width {
            Some(w) => format!("{x:>w$}", w = w[i]),
            None => x.to_string(),
        };
        col += s.len();
        out.push_str(&s);
        if i + 1 < v.len() {
            out.push(',');
            col += 1;
            if col >= RIGHT_MARGIN {
                out.push('\n');
                out.push_str(&" ".repeat(start_col + 1 - LMARGIN));
                col = start_col + 1;
                wrapped = true;
            }
        }
    }
    out.push(']');
    if wrapped { RIGHT_MARGIN } else { col + 1 }
}

/// A vector: `[1,2,3]`.
pub fn format_vec(v: &[Entry]) -> String {
    let mut s = String::new();
    print_row(&mut s, v, None, LMARGIN);
    s
}

/// A matrix, one row per line with aligned columns; `null(0,c)` if empty.
pub fn format_mat(m: &Matrix) -> String {
    if m.rows() == 0 {
        return format!("null(0,{})", m.cols());
    }
    let widths = max_entry_widths(&m.iter_rows().collect::<Vec<_>>(), m.cols());
    let mut s = String::from("[");
    for (i, r) in m.iter_rows().enumerate() {
        print_row(&mut s, r, Some(&widths), LMARGIN + 1);
        s.push('\n');
        s.push(if i + 1 < m.rows() { ',' } else { ']' });
    }
    s
}

fn integer_str(c: &Integer, width: usize) -> String {
    format!("{:>width$}", c.to_string())
}

/// A polynomial, terms in LiE's default order (lexicographically
/// increasing), wrapping at the right margin.
pub fn format_pol(p: &Poly) -> String {
    let terms: Vec<(Vec<Entry>, Integer)> = if p.is_zero() {
        vec![(vec![0; p.nvars()], Integer::ZERO)]
    } else {
        p.terms_in_order(&Order::LexIncr).into_iter().map(|(e, c)| (e.to_vec(), c.clone())).collect()
    };
    let widths = max_entry_widths(&terms.iter().map(|t| t.0.as_slice()).collect::<Vec<_>>(), p.nvars());
    let max_c = terms.iter().map(|t| &t.1).filter(|c| c.is_positive()).max().cloned().unwrap_or(Integer::ZERO);
    let min_c = terms.iter().map(|t| &t.1).filter(|c| !c.is_positive()).min().cloned().unwrap_or(Integer::ZERO);
    let coef_width = max_c.to_string().len().max(min_c.to_string().len());
    let mut s = String::new();
    s.push_str(&integer_str(&terms[0].1, coef_width));
    s.push('X');
    let mut col = LMARGIN + coef_width + 1;
    col = print_row(&mut s, &terms[0].0, Some(&widths), col);
    let rowsize = col - LMARGIN;
    for (e, c) in &terms[1..] {
        if col + rowsize >= RIGHT_MARGIN {
            s.push_str(" +\n");
            let t = integer_str(c, coef_width);
            col = LMARGIN + t.len();
            s.push_str(&t);
        } else {
            let t = integer_str(&c.abs(), coef_width);
            s.push_str(if c.is_negative() { " -" } else { " +" });
            s.push_str(&t);
            col += 2 + t.len();
        }
        s.push('X');
        col += 1;
        col = print_row(&mut s, e, Some(&widths), col);
    }
    s
}

/// Any value as LiE prints it; `void` prints as an empty string.
pub fn format(v: &Value) -> String {
    match v {
        Value::Int(i) => i.to_string(),
        Value::Vec(v) => format_vec(v),
        Value::Mat(m) => format_mat(m),
        Value::Pol(p) => format_pol(p),
        Value::Grp(g) => g.to_string(),
        Value::Tex(t) => t.clone(),
        Value::Rep(r) => format_rep(r),
        Value::Sup(s) => s.to_string(),
        Value::Queer(q) => q.to_string(),
        Value::Cartan(c) => c.to_string(),
        Value::SRep(m) => format_srep(m),
        Value::Void => String::new(),
    }
}

/// Format a value on a single line (for short summaries).
pub fn format_inline(v: &Value) -> String {
    let mut s = String::new();
    match v {
        Value::Mat(m) => write!(s, "{m}").unwrap(),
        Value::Pol(p) => write!(s, "{p}").unwrap(),
        other => s = format(other),
    }
    s
}

/// A representation prints as a summary line (its matrices are obtained
/// with `e`, `f`, `h`, or all at once with `show_matrices`).
pub fn format_rep(r: &elie::representation::Representation) -> String {
    format!("Representation {} of {}, dimension {}", format_vec(r.highest_weight()), r.group(), r.dim())
}

/// A representation of a superalgebra, as a summary line.
pub fn format_srep(m: &elie::superalgebra::SuperModule) -> String {
    let odd = (0..m.dim()).filter(|&v| m.is_odd(v)).count();
    format!("Representation {} of {}, dimension {}|{}", format_vec(m.highest_weight()), m.algebra(), m.dim() - odd, odd)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn like_lie() {
        let m = Matrix::from_rows(&[[2, -1, 0], [-1, 2, -2], [0, -1, 2]]).unwrap();
        assert_eq!(format_mat(&m), "[[ 2,-1, 0]\n,[-1, 2,-2]\n,[ 0,-1, 2]\n]");
        let m = Matrix::from_rows(&[[1, 2, 8], [3, 4, 18]]).unwrap();
        assert_eq!(format_mat(&m), "[[1,2, 8]\n,[3,4,18]\n]");
        let p = Poly::from_terms(2, [(vec![2, 1], Integer::ONE), (vec![0, 2], Integer::ONE), (vec![1, 0], Integer::ONE)]).unwrap();
        assert_eq!(format_pol(&p), "1X[0,2] +1X[1,0] +1X[2,1]");
        assert_eq!(format_pol(&Poly::zero(2)), "0X[0,0]");
        let p = Poly::from_terms(
            2,
            [
                (vec![-1, -1], Integer::from(-5)),
                (vec![-1, 0], Integer::from(5)),
                (vec![0, -1], Integer::from(5)),
                (vec![0, 1], Integer::from(1)),
                (vec![0, 2], Integer::from(-1)),
                (vec![1, 0], Integer::from(-1)),
                (vec![2, 0], Integer::from(1)),
            ],
        )
        .unwrap();
        assert_eq!(
            format_pol(&p),
            "-5X[-1,-1] + 5X[-1, 0] + 5X[ 0,-1] + 1X[ 0, 1] - 1X[ 0, 2] +\n-1X[ 1, 0] + 1X[ 2, 0]"
        );
    }
}
