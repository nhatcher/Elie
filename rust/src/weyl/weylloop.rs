//! Traversal of Weyl group orbits without storing them
//! (port of `box/weylloop.c`).
//!
//! The orbit of a weight of a simple group is traversed by converting the
//! weight to "epsilon coordinates", in which the Weyl group (or a large
//! subgroup of it, for exceptional types) acts by permutations and sign
//! changes. For the exceptional types the orbit is a union of suborbits of
//! such a classical subgroup; representatives are obtained from a few fixed
//! Weyl group elements (powers of a Coxeter element `cox` and a small set
//! `X`). This allows traversing e.g. E8 orbits of size 696729600 in
//! constant memory.

use crate::error::{LieError, Result};
use crate::group::{LieType, SimpleGroup};
use crate::matrix::Matrix;
use crate::ordering::{unique_rows, Order};
use crate::Entry;

/// Bound on the absolute value of weight entries accepted by
/// [`WeylLoop::for_each`]; it guarantees that the coordinate conversions
/// (which multiply by small constants) cannot overflow.
const BOUND: Entry = 1 << 40;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    A,
    B,
    C,
    D,
    E68,
    F4,
    G2,
    E7,
}

/// Iterator over the Weyl group orbit of weights of a simple group.
#[derive(Clone, Debug)]
pub struct WeylLoop {
    rnk: usize,
    eps_dim: usize,
    perm_size: usize,
    subtype: char,
    kind: Kind,
    cox: Option<Matrix>,
    cox_order: usize,
    x_elts: Vec<Matrix>,
}

fn nextperm(w: &mut [Entry]) -> bool {
    let n = w.len();
    if n <= 1 {
        return false;
    }
    let mut i = n - 2;
    while w[i] >= w[i + 1] {
        if i == 0 {
            return false;
        }
        i -= 1;
    }
    let mut j = n - 1;
    while w[i] >= w[j] {
        j -= 1;
    }
    w.swap(i, j);
    w[i + 1..].reverse();
    true
}

impl WeylLoop {
    /// Prepare the traversal for the simple group `g` (LiE's `Weylloopinit`).
    pub fn new(g: &SimpleGroup) -> Result<WeylLoop> {
        let rnk = g.rank();
        let kind = match (g.lie_type(), rnk) {
            (LieType::A, _) => Kind::A,
            (LieType::B, _) => Kind::B,
            (LieType::C, _) => Kind::C,
            (LieType::D, _) => Kind::D,
            (LieType::E, 7) => Kind::E7,
            (LieType::E, _) => Kind::E68,
            (LieType::F, _) => Kind::F4,
            (LieType::G, _) => Kind::G2,
        };
        let subtype = match kind {
            Kind::A | Kind::G2 | Kind::E7 => 'A',
            Kind::B | Kind::F4 => 'B',
            Kind::C => 'C',
            Kind::D | Kind::E68 => 'D',
        };
        let eps_dim = if subtype == 'A' { rnk + 1 } else { rnk };
        let perm_size = if kind == Kind::E68 && rnk == 6 { eps_dim - 1 } else { eps_dim };
        let grp: crate::group::Group = (*g).into();
        let wm = |s: &str| -> Result<Matrix> {
            let word: Vec<Entry> = s.bytes().map(|b| (b - b'0') as Entry).collect();
            grp.weyl_matrix(&word)
        };
        let mut x_elts = vec![Matrix::identity(rnk)];
        let (cox, cox_order) = match kind {
            Kind::A | Kind::B | Kind::C | Kind::D => (None, 1),
            Kind::E68 if rnk == 6 => {
                x_elts.push(wm("2431")?);
                x_elts.push(wm("1452431")?);
                (Some(wm("625431")?), 12)
            }
            Kind::E7 => {
                let x1 = wm("76543215342")?;
                let x2 = x1.mul(&x1)?;
                let x5 = x2.mul(&x2)?.mul(&x1)?;
                x_elts.extend([x1, x2, x5]);
                (Some(wm("1234567")?), 18)
            }
            Kind::E68 => {
                let x1 = wm("743245613452431")?;
                let t = x1.mul(&x1)?;
                let x3 = t.mul(&x1)?;
                let x4 = t.mul(&t)?;
                x_elts.extend([x1, x3, x4]);
                let y = wm("867563452431")?;
                x_elts.push(y.clone());
                for _ in 5..9 {
                    let next = y.mul(x_elts.last().unwrap())?;
                    x_elts.push(next);
                }
                (Some(wm("75328641")?), 15)
            }
            Kind::F4 => (Some(wm("1234")?), 3),
            Kind::G2 => (Some(wm("12")?), 2),
        };
        Ok(WeylLoop { rnk, eps_dim, perm_size, subtype, kind, cox, cox_order, x_elts })
    }

    fn weight_to_eps(&self, w: &[Entry], e: &mut [Entry]) {
        let r = self.rnk;
        let u = self.perm_size;
        match self.kind {
            Kind::A => {
                let mut sum = 0;
                e[r] = 0;
                for i in (0..r).rev() {
                    sum += w[i];
                    e[i] = sum;
                }
            }
            Kind::B | Kind::D => {
                let mut sum = if self.kind == Kind::B { w[r - 1] } else { w[r - 1] - w[r - 2] };
                e[r - 1] = sum;
                for i in (0..r - 1).rev() {
                    sum += 2 * w[i];
                    e[i] = sum;
                }
            }
            Kind::C => {
                let mut sum = w[r - 1];
                e[r - 1] = sum;
                for i in (0..r - 1).rev() {
                    sum += w[i];
                    e[i] = sum;
                }
            }
            Kind::E68 => {
                let mut sum = w[1] - w[2];
                e[u - 1] = sum;
                let mut sumsum = 4 * w[0] - sum;
                for i in 2..r {
                    sum += 2 * w[i];
                    e[u - i] = sum;
                    sumsum += sum;
                }
                e[if r == 6 { 5 } else { 0 }] = -sumsum;
            }
            Kind::E7 => {
                let mut sum = 0;
                e[7] = 0;
                for i in (2..=6).rev() {
                    sum += w[i];
                    e[i] = sum;
                }
                e[1] = sum + w[0];
                e[0] = e[6] + e[5] + e[4] - e[3] - e[2] - e[1] - 2 * w[1];
            }
            Kind::F4 => {
                e[3] = w[2];
                e[2] = e[3] + 2 * w[1];
                e[1] = e[2] + 2 * w[0];
                e[0] = -2 * w[3] - e[1] - e[2] - e[3];
            }
            Kind::G2 => {
                e[2] = 0;
                e[1] = w[1];
                e[0] = -w[0] - e[1];
            }
        }
    }

    fn eps_to_weight(&self, e: &[Entry], w: &mut [Entry]) {
        let r = self.rnk;
        let u = self.perm_size;
        match self.kind {
            Kind::A => (0..r).for_each(|i| w[i] = e[i] - e[i + 1]),
            Kind::B => {
                (0..r - 1).for_each(|i| w[i] = (e[i] - e[i + 1]) / 2);
                w[r - 1] = e[r - 1];
            }
            Kind::C => {
                (0..r - 1).for_each(|i| w[i] = e[i] - e[i + 1]);
                w[r - 1] = e[r - 1];
            }
            Kind::D => {
                (0..r - 1).for_each(|i| w[i] = (e[i] - e[i + 1]) / 2);
                w[r - 1] = w[r - 2] + e[r - 1];
            }
            Kind::E68 => {
                let mut sum = e[if r == 6 { 5 } else { 0 }];
                for i in (2..r).rev() {
                    sum += e[u - i];
                    w[i] = (e[u - i] - e[u - i + 1]) / 2;
                }
                w[1] = w[2] + e[u - 1];
                w[0] = (e[u - 1] - sum) / 4;
            }
            Kind::E7 => {
                w[0] = e[1] - e[2];
                (2..7).for_each(|i| w[i] = e[i] - e[i + 1]);
                w[1] = (e[7] + e[6] + e[5] + e[4] - e[3] - e[2] - e[1] - e[0]) / 2;
            }
            Kind::F4 => {
                w[2] = e[3];
                w[1] = (e[2] - e[3]) / 2;
                w[0] = (e[1] - e[2]) / 2;
                w[3] = -(e[0] + e[1] + e[2] + e[3]) / 2;
            }
            Kind::G2 => {
                w[1] = e[1] - e[2];
                w[0] = e[2] - w[1] - e[0];
            }
        }
    }

    fn normal_form(&self, w: &mut [Entry]) {
        let w = &mut w[..self.perm_size];
        if self.subtype == 'A' {
            w.sort_unstable();
            let w0 = w[0];
            if w0 != 0 {
                w.iter_mut().for_each(|x| *x -= w0);
            }
        } else {
            let mut parity = 0;
            for x in w.iter_mut() {
                if *x < 0 {
                    *x = -*x;
                    parity += 1;
                }
            }
            w.sort_unstable();
            if self.subtype == 'D' && parity % 2 == 1 {
                w[0] = -w[0];
            }
        }
    }

    /// Representatives of the suborbits, in epsilon coordinates.
    fn suborbit_reps(&self, v: &[Entry]) -> Result<Matrix> {
        let mut reps = Matrix::zero(0, self.eps_dim);
        let mut cur = v.to_vec();
        let mut e = vec![0; self.eps_dim];
        let mut k = 0;
        loop {
            for x in &self.x_elts {
                let alt = x.vec_mul(&cur)?;
                self.weight_to_eps(&alt, &mut e);
                self.normal_form(&mut e);
                reps.push_row(&e)?;
            }
            k += 1;
            if k >= self.cox_order {
                break;
            }
            cur = self.cox.as_ref().unwrap().vec_mul(&cur)?;
        }
        Ok(unique_rows(&reps, &Order::LexDecr))
    }

    /// Call `action` once for every element of the Weyl group orbit of the
    /// weight `v` (LiE's `Weylloop`). The order of traversal is unspecified.
    pub fn for_each(&self, v: &[Entry], mut action: impl FnMut(&[Entry]) -> Result<()>) -> Result<()> {
        if v.len() != self.rnk {
            return Err(LieError::DimensionMismatch { expected: self.rnk, found: v.len() });
        }
        if v.iter().any(|x| x.unsigned_abs() > BOUND as u64) {
            return Err(LieError::Overflow);
        }
        let reps = self.suborbit_reps(v)?;
        let n = self.perm_size;
        let mut tmp = vec![0; self.rnk];
        for k in 0..reps.rows() {
            let mut w = reps.row(k).to_vec();
            if self.subtype == 'A' {
                loop {
                    self.eps_to_weight(&w, &mut tmp);
                    action(&tmp)?;
                    if !nextperm(&mut w[..n]) {
                        break;
                    }
                }
                continue;
            }
            let alternate = self.subtype == 'D' && w[0] != 0;
            loop {
                // indices of non-zero entries, terminated by None
                let inx: Vec<usize> = (0..n).filter(|&i| w[i] != 0).collect();
                let mut signcount: u64 = 0;
                loop {
                    self.eps_to_weight(&w, &mut tmp);
                    action(&tmp)?;
                    let mut i = 0usize;
                    let mut bits = signcount;
                    signcount += 1;
                    if alternate {
                        w[0] = -w[0];
                        i += 1;
                    }
                    while i < inx.len() && bits & 1 == 1 {
                        bits >>= 1;
                        i += 1;
                    }
                    if i >= inx.len() {
                        if i > 0 {
                            w[inx[i - 1]] = -w[inx[i - 1]];
                        }
                        break;
                    }
                    w[inx[i]] = -w[inx[i]];
                }
                let minus = alternate && w[0] < 0;
                if minus {
                    w[0] = -w[0];
                }
                if !nextperm(&mut w[..n]) {
                    break;
                }
                if minus {
                    w[0] = -w[0];
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::group::Group;
    use std::collections::HashSet;

    fn check(name: &str, v: &[Entry]) {
        let g: Group = name.parse().unwrap();
        let lp = WeylLoop::new(&g.components()[0]).unwrap();
        let mut seen = Vec::new();
        lp.for_each(v, |w| {
            seen.push(w.to_vec());
            Ok(())
        })
        .unwrap();
        let set: HashSet<Vec<Entry>> = seen.iter().cloned().collect();
        assert_eq!(set.len(), seen.len(), "{name} {v:?}: duplicates");
        let orbit: HashSet<Vec<Entry>> = g.weyl_orbit(v).unwrap().to_rows().into_iter().collect();
        assert_eq!(set, orbit, "{name} {v:?}");
    }

    #[test]
    fn matches_stored_orbits() {
        check("A3", &[1, 0, 2]);
        check("A4", &[0, 0, 0, 0]);
        check("B3", &[1, 0, 1]);
        check("C3", &[0, 2, 1]);
        check("D4", &[1, 0, 1, 0]);
        check("D5", &[1, 1, 0, 0, 1]);
        check("D4", &[1, 1, 1, 1]);
        check("G2", &[1, 1]);
        check("G2", &[0, 1]);
        check("F4", &[1, 0, 0, 1]);
        check("F4", &[1, 1, 1, 1]);
        check("E6", &[1, 0, 0, 0, 0, 1]);
        check("E6", &[0, 1, 0, 0, 0, 0]);
        check("E7", &[1, 0, 0, 0, 0, 0, 1]);
        check("E8", &[1, 0, 0, 0, 0, 0, 0, 0]);
        check("E8", &[0, 0, 0, 0, 0, 0, 0, 1]);
    }
}
