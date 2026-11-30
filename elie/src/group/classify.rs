//! Identification of root systems from their Cartan matrices.
//!
//! Given the Cartan matrix `C[i][j] = <alpha_i, alpha_j^vee>` of a set of
//! simple roots, determine the connected components of the Dynkin diagram,
//! their types, and the order of the nodes that matches the standard
//! (Bourbaki/LiE) numbering.

use super::simple::{LieType, SimpleGroup};
use crate::error::{invalid, Result};
use crate::matrix::Matrix;

/// A classified connected component: its type and the nodes (indices into
/// the input matrix) in standard order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Component {
    /// The simple type.
    pub group: SimpleGroup,
    /// Input indices in standard order.
    pub nodes: Vec<usize>,
}

/// Classify the Dynkin diagram of a Cartan matrix into simple components,
/// listed in order of their smallest node.
pub fn classify_cartan(c: &Matrix) -> Result<Vec<Component>> {
    let n = c.rows();
    if c.cols() != n {
        return invalid("Cartan matrix should be square.");
    }
    let mut seen = vec![false; n];
    let mut result = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut comp = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < comp.len() {
            let i = comp[k];
            for j in 0..n {
                if !seen[j] && j != i && c.get(i, j) != 0 {
                    seen[j] = true;
                    comp.push(j);
                }
            }
            k += 1;
        }
        comp.sort_unstable();
        result.push(classify_connected(c, &comp)?);
    }
    Ok(result)
}

fn classify_connected(c: &Matrix, nodes: &[usize]) -> Result<Component> {
    let n = nodes.len();
    let adj = |i: usize| -> Vec<usize> { nodes.iter().copied().filter(|&j| j != i && c.get(i, j) != 0).collect() };
    let bond = |i: usize, j: usize| c.get(i, j) * c.get(j, i);
    let mk = |t: LieType, order: Vec<usize>| -> Result<Component> { Ok(Component { group: SimpleGroup::new(t, n)?, nodes: order }) };
    let bad = || invalid("I don't recognize this Cartan Type");
    for &i in nodes {
        if c.get(i, i) != 2 {
            return bad();
        }
    }
    if n == 1 {
        return mk(LieType::A, nodes.to_vec());
    }
    let degrees: Vec<usize> = nodes.iter().map(|&i| adj(i).len()).collect();
    if degrees.iter().any(|&d| d > 3) {
        return bad();
    }
    // Walk an arm from `from` away from `prev` until an end node.
    let walk = |prev: usize, from: usize| -> Vec<usize> {
        let mut arm = vec![from];
        let (mut p, mut cur) = (prev, from);
        loop {
            let next: Vec<usize> = adj(cur).into_iter().filter(|&j| j != p).collect();
            if next.len() != 1 {
                break;
            }
            p = cur;
            cur = next[0];
            arm.push(cur);
        }
        arm
    };
    if let Some(pos) = degrees.iter().position(|&d| d == 3) {
        let b = nodes[pos];
        if degrees.iter().filter(|&&d| d == 3).count() > 1 {
            return bad();
        }
        let mut arms: Vec<Vec<usize>> = adj(b).into_iter().map(|j| walk(b, j)).collect();
        for arm in &arms {
            for w in std::iter::once(b).chain(arm.iter().copied()).collect::<Vec<_>>().windows(2) {
                if bond(w[0], w[1]) != 1 {
                    return bad();
                }
            }
        }
        arms.sort_by_key(|a| (a.len(), a[0]));
        let lens: Vec<usize> = arms.iter().map(|a| a.len()).collect();
        if lens[0] == 1 && lens[1] == 1 {
            // Ties (D4): the arm with the smallest node becomes the tail.
            arms.sort_by_key(|a| (a.len(), std::cmp::Reverse(a[0])));
            // D_n: tail (from far end towards b), b, then the two short arms.
            let mut order: Vec<usize> = arms[2].iter().rev().copied().collect();
            order.push(b);
            let (x, y) = (arms[0][0], arms[1][0]);
            order.push(x.min(y));
            order.push(x.max(y));
            return mk(LieType::D, order);
        }
        if lens[0] == 1 && lens[1] == 2 && (2..=4).contains(&lens[2]) {
            // E_n: alpha1, alpha3 on the arm of length 2, alpha2 the short arm,
            // alpha4 the branch node, then the long arm.
            let mut order = vec![arms[1][1], arms[0][0], arms[1][0], b];
            order.extend(arms[2].iter().copied());
            return mk(LieType::E, order);
        }
        return bad();
    }
    // A path: start from an end node.
    let ends: Vec<usize> = nodes.iter().copied().zip(&degrees).filter(|&(_, &d)| d == 1).map(|(i, _)| i).collect();
    if ends.len() != 2 {
        return bad();
    }
    let mut path = vec![ends[0]];
    path.extend(walk(ends[0], adj(ends[0])[0]));
    let bonds: Vec<i64> = path.windows(2).map(|w| bond(w[0], w[1])).collect();
    let multiple: Vec<usize> = (0..bonds.len()).filter(|&k| bonds[k] != 1).collect();
    match multiple.as_slice() {
        [] => mk(LieType::A, path),
        [k] => {
            let k = *k;
            let m = bonds[k];
            // In C[i][j] = <alpha_i, alpha_j^vee>, |C[i][j]| > 1 means alpha_j is shorter.
            let short_is_right = c.get(path[k], path[k + 1]) < -1;
            match (m, n) {
                (3, 2) => {
                    // G2: alpha1 short, alpha2 long.
                    let order = if short_is_right { vec![path[1], path[0]] } else { path };
                    mk(LieType::G, order)
                }
                (2, 4) if k == 1 => {
                    // F4: long roots alpha1, alpha2 first.
                    let order = if short_is_right { path } else { path.into_iter().rev().collect() };
                    mk(LieType::F, order)
                }
                (2, _) if k == 0 || k == n - 2 => {
                    // Put the double bond at the end of the path.
                    let (path, short_last) =
                        if k == n - 2 { (path, short_is_right) } else { (path.into_iter().rev().collect::<Vec<_>>(), !short_is_right) };
                    if n == 2 {
                        // B2: alpha2 short.
                        let order = if short_last { path } else { path.into_iter().rev().collect() };
                        return mk(LieType::B, order);
                    }
                    mk(if short_last { LieType::B } else { LieType::C }, path)
                }
                _ => bad(),
            }
        }
        _ => bad(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::group::Group;

    #[test]
    fn recognises_all_types() {
        for name in ["A1", "A5", "B2", "B5", "C3", "C5", "D4", "D6", "E6", "E7", "E8", "F4", "G2"] {
            let g: Group = name.parse().unwrap();
            let comps = classify_cartan(&g.cartan()).unwrap();
            assert_eq!(comps.len(), 1);
            assert_eq!(comps[0].group.to_string(), name);
            let n = g.rank();
            assert_eq!(comps[0].nodes, (0..n).collect::<Vec<_>>(), "{name}");
        }
    }

    #[test]
    fn permuted() {
        // E6 with nodes reversed is still E6, and the order maps back.
        let g: Group = "E6".parse().unwrap();
        let c = g.cartan();
        let p = [5, 4, 3, 2, 1, 0];
        let mut pc = Matrix::zero(6, 6);
        for i in 0..6 {
            for j in 0..6 {
                pc.set(i, j, c.get(p[i], p[j]));
            }
        }
        let comps = classify_cartan(&pc).unwrap();
        assert_eq!(comps[0].group.to_string(), "E6");
        // Reordering the permuted matrix by the returned nodes gives the
        // standard Cartan matrix (up to the diagram automorphism).
        let nodes = &comps[0].nodes;
        let mut back = Matrix::zero(6, 6);
        for i in 0..6 {
            for j in 0..6 {
                back.set(i, j, pc.get(nodes[i], nodes[j]));
            }
        }
        assert_eq!(back, c);
    }
}
