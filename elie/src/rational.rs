//! Exact rational numbers on top of [`Integer`].
//!
//! Used internally by the exact linear algebra of [`crate::linalg`]; the
//! representation matrices themselves are integral.

use crate::error::{LieError, Result};
use crate::integer::Integer;
use std::fmt;

/// A rational number `num/den` in lowest terms with `den > 0`.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Rational {
    num: Integer,
    den: Integer,
}

impl Rational {
    /// The rational `0`.
    pub const ZERO: Rational = Rational { num: Integer::ZERO, den: Integer::ONE };
    /// The rational `1`.
    pub const ONE: Rational = Rational { num: Integer::ONE, den: Integer::ONE };

    /// `num/den`, reduced. Fails if `den` is zero.
    pub fn new(num: Integer, den: Integer) -> Result<Rational> {
        if den.is_zero() {
            return Err(LieError::DivisionByZero);
        }
        let g = num.gcd(&den);
        let (mut n, mut d) = if g.is_one() || g.is_zero() { (num, den) } else { (num.div_trunc(&g)?, den.div_trunc(&g)?) };
        if d.is_negative() {
            n = -n;
            d = -d;
        }
        Ok(Rational { num: n, den: d })
    }

    /// The numerator (in lowest terms).
    pub fn numer(&self) -> &Integer {
        &self.num
    }

    /// The denominator (positive, in lowest terms).
    pub fn denom(&self) -> &Integer {
        &self.den
    }

    /// Whether the value is zero.
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    /// Whether the value is an integer.
    pub fn is_integer(&self) -> bool {
        self.den.is_one()
    }

    /// The value as an integer, if it is one.
    pub fn to_integer(&self) -> Option<Integer> {
        self.is_integer().then(|| self.num.clone())
    }

    /// `self + other`.
    pub fn add(&self, other: &Rational) -> Rational {
        if self.den == other.den {
            return Rational::new(&self.num + &other.num, self.den.clone()).unwrap();
        }
        Rational::new(&self.num * &other.den + &other.num * &self.den, &self.den * &other.den).unwrap()
    }

    /// `self - other`.
    pub fn sub(&self, other: &Rational) -> Rational {
        self.add(&other.neg())
    }

    /// `self * other`.
    pub fn mul(&self, other: &Rational) -> Rational {
        if self.is_zero() || other.is_zero() {
            return Rational::ZERO;
        }
        Rational::new(&self.num * &other.num, &self.den * &other.den).unwrap()
    }

    /// `self / other`; fails when `other` is zero.
    pub fn div(&self, other: &Rational) -> Result<Rational> {
        Rational::new(&self.num * &other.den, &self.den * &other.num)
    }

    /// `-self`.
    pub fn neg(&self) -> Rational {
        Rational { num: -&self.num, den: self.den.clone() }
    }
}

impl From<Integer> for Rational {
    fn from(n: Integer) -> Rational {
        Rational { num: n, den: Integer::ONE }
    }
}

impl From<i64> for Rational {
    fn from(n: i64) -> Rational {
        Rational::from(Integer::from(n))
    }
}

impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den.is_one() { write!(f, "{}", self.num) } else { write!(f, "{}/{}", self.num, self.den) }
    }
}

impl fmt::Debug for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64, d: i64) -> Rational {
        Rational::new(n.into(), d.into()).unwrap()
    }

    #[test]
    fn arithmetic() {
        assert_eq!(q(2, 4), q(1, 2));
        assert_eq!(q(1, -2), q(-1, 2));
        assert_eq!(q(1, 2).add(&q(1, 3)), q(5, 6));
        assert_eq!(q(1, 2).sub(&q(1, 2)), Rational::ZERO);
        assert_eq!(q(2, 3).mul(&q(3, 4)), q(1, 2));
        assert_eq!(q(2, 3).div(&q(4, 3)).unwrap(), q(1, 2));
        assert!(q(1, 2).div(&Rational::ZERO).is_err());
        assert!(Rational::new(1.into(), 0.into()).is_err());
        assert_eq!(q(6, 3).to_integer(), Some(Integer::from(2)));
        assert_eq!(q(-7, 3).to_string(), "-7/3");
        assert_eq!(q(0, -5), Rational::ZERO);
    }

    #[test]
    fn big_values() {
        let big: Integer = "123456789012345678901234567890".parse().unwrap();
        let x = Rational::new(big.clone(), Integer::from(10)).unwrap();
        assert_eq!(x.mul(&Rational::from(10)), Rational::from(big));
    }
}
