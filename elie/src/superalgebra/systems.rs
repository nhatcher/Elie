//! Simple root systems and odd reflections.

use super::{label_factor, SuperAlgebra};
use crate::error::{check_len, invalid, Result};
use crate::rational::Rational;
use crate::Entry;
use std::collections::{HashSet, VecDeque};

/// A simple root system, as combinations of the distinguished simple roots.
/// All the systems considered here have the same positive even roots.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SimpleSystem {
    pub roots: Vec<Vec<Entry>>,
}

impl SimpleSystem {
    /// The Cartan matrix: entry `(i, j)` is `α_i(h_j)`.
    pub fn cartan(&self, s: &SuperAlgebra) -> Vec<Vec<Rational>> {
        let factors: Vec<Rational> = self.roots.iter().map(|b| label_factor(&s.form(b, b))).collect();
        self.roots.iter().map(|a| self.roots.iter().zip(&factors).map(|(b, c)| s.form(a, b).mul(c)).collect()).collect()
    }

    /// Whether root `i` is odd of length zero, so that an odd reflection
    /// exists.
    pub fn is_isotropic(&self, s: &SuperAlgebra, i: usize) -> bool {
        let a = &self.roots[i];
        s.is_odd(a) && s.form(a, a).is_zero()
    }

    /// The odd reflection in the isotropic simple root `i`: `α_i` becomes
    /// `-α_i`, and `α_j` becomes `α_j + α_i` when `(α_i, α_j) ≠ 0`.
    pub fn reflect(&self, s: &SuperAlgebra, i: usize) -> Result<SimpleSystem> {
        if i >= self.roots.len() || !self.is_isotropic(s, i) {
            return invalid("Odd reflections exist only for isotropic odd simple roots.");
        }
        let a = &self.roots[i];
        let roots = self
            .roots
            .iter()
            .enumerate()
            .map(|(j, b)| {
                if j == i {
                    a.iter().map(|x| -x).collect()
                } else if s.form(a, b).is_zero() {
                    b.clone()
                } else {
                    b.iter().zip(a).map(|(x, y)| x + y).collect()
                }
            })
            .collect();
        Ok(SimpleSystem { roots })
    }
}

/// Largest number of systems listed by [`SuperAlgebra::simple_systems`].
const MAX_SYSTEMS: usize = 5000;

impl SuperAlgebra {
    /// The distinguished simple root system.
    pub fn distinguished(&self) -> SimpleSystem {
        let r = self.rank();
        SimpleSystem { roots: (0..r).map(|i| crate::entry::unit_vec(r, i)).collect() }
    }

    /// All simple root systems with the same positive even roots, starting
    /// with the distinguished one. Every simple root system is conjugate to
    /// one of these under the Weyl group.
    pub fn simple_systems(&self) -> Result<Vec<SimpleSystem>> {
        let key = |x: &SimpleSystem| {
            let mut v = x.roots.clone();
            v.sort();
            v
        };
        let first = self.distinguished();
        let mut seen = HashSet::from([key(&first)]);
        let mut queue = VecDeque::from([first]);
        let mut out = Vec::new();
        while let Some(x) = queue.pop_front() {
            for i in (0..self.rank()).filter(|&i| x.is_isotropic(self, i)) {
                let y = x.reflect(self, i)?;
                if seen.insert(key(&y)) {
                    queue.push_back(y);
                }
            }
            out.push(x);
            if seen.len() > MAX_SYSTEMS {
                return invalid(format!("{self} has more than {MAX_SYSTEMS} simple root systems."));
            }
        }
        Ok(out)
    }

    /// A chain of simple root systems, each the odd reflection of the one
    /// before, from the distinguished one to one in which the even root
    /// `target` or its half is simple. Returns the roots reflected in, and
    /// the last system.
    pub fn chain_to(&self, target: &[Entry]) -> Result<(Vec<Vec<Entry>>, SimpleSystem)> {
        check_len(self.rank(), target.len())?;
        let positive = |x: &Rational| x.numer().is_positive();
        let sign = positive(&self.form(target, target));
        let half: Option<Vec<Entry>> = target.iter().all(|x| x % 2 == 0).then(|| target.iter().map(|x| x / 2).collect());
        let mut system = self.distinguished();
        let mut chain = Vec::new();
        while !system.roots.iter().any(|r| r == target || Some(r) == half.as_ref()) {
            // Reflecting in a simple root on the same side as the target
            // brings it closer to being simple.
            let next = (0..self.rank()).find(|&i| {
                let p = self.form(&system.roots[i], target);
                system.is_isotropic(self, i) && !p.is_zero() && positive(&p) == sign
            });
            let Some(i) = next.filter(|_| chain.len() <= self.positive_odd_roots().len()) else {
                return invalid("Internal error: no chain of odd reflections reaches an even simple root.");
            };
            chain.push(system.roots[i].clone());
            system = system.reflect(self, i)?;
        }
        Ok((chain, system))
    }
}
