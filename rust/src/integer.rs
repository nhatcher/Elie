//! Arbitrary precision integers (port of `bigint.c`).
//!
//! [`Integer`] keeps values that fit in an `i64` inline (no allocation) and
//! falls back to [`num_bigint::BigInt`] otherwise. The representation is
//! canonical: a value is stored as `Big` only if it does not fit in `i64`, so
//! derived equality and hashing are correct.
//!
//! Semantics follow LiE: [`Integer::div_trunc`] truncates towards zero,
//! [`Integer::modulo`] requires a positive modulus and returns a value in
//! `0..m`.

use crate::error::{LieError, Result};
use crate::Entry;
use num_bigint::BigInt;
use num_integer::Integer as _;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub, SubAssign};
use std::str::FromStr;

#[derive(Clone, PartialEq, Eq, Hash)]
enum Repr {
    Small(i64),
    Big(BigInt),
}

/// An arbitrary precision integer with an allocation-free fast path.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Integer(Repr);

impl Integer {
    /// The integer `0`.
    pub const ZERO: Integer = Integer(Repr::Small(0));
    /// The integer `1`.
    pub const ONE: Integer = Integer(Repr::Small(1));

    fn from_big(b: BigInt) -> Integer {
        match b.to_i64() {
            Some(s) => Integer(Repr::Small(s)),
            None => Integer(Repr::Big(b)),
        }
    }

    fn to_big(&self) -> BigInt {
        match &self.0 {
            Repr::Small(s) => BigInt::from(*s),
            Repr::Big(b) => b.clone(),
        }
    }

    /// Whether the value is zero.
    pub fn is_zero(&self) -> bool {
        matches!(self.0, Repr::Small(0))
    }

    /// Whether the value is one.
    pub fn is_one(&self) -> bool {
        matches!(self.0, Repr::Small(1))
    }

    /// Sign: `-1`, `0` or `1`.
    pub fn signum(&self) -> i32 {
        match &self.0 {
            Repr::Small(s) => s.signum() as i32,
            Repr::Big(b) => {
                if b.is_negative() {
                    -1
                } else {
                    1
                }
            }
        }
    }

    /// Whether the value is strictly negative.
    pub fn is_negative(&self) -> bool {
        self.signum() < 0
    }

    /// Whether the value is strictly positive.
    pub fn is_positive(&self) -> bool {
        self.signum() > 0
    }

    /// Absolute value.
    pub fn abs(&self) -> Integer {
        if self.is_negative() { -self } else { self.clone() }
    }

    /// The value as a machine integer, if it fits.
    pub fn to_i64(&self) -> Option<i64> {
        match &self.0 {
            Repr::Small(s) => Some(*s),
            Repr::Big(_) => None,
        }
    }

    /// The value as an [`Entry`]; LiE's `bigint2entry` ("Integer too big").
    pub fn to_entry(&self) -> Result<Entry> {
        self.to_i64().ok_or(LieError::IntegerTooBig)
    }

    /// Conversion to a [`BigInt`].
    pub fn to_bigint(&self) -> BigInt {
        self.to_big()
    }

    /// Quotient truncated towards zero (LiE's `/` on integers).
    pub fn div_trunc(&self, d: &Integer) -> Result<Integer> {
        if d.is_zero() {
            return Err(LieError::DivisionByZero);
        }
        if let (Repr::Small(a), Repr::Small(b)) = (&self.0, &d.0)
            && let Some(q) = a.checked_div(*b) {
                return Ok(Integer::from(q));
            }
        Ok(Integer::from_big(self.to_big() / d.to_big()))
    }

    /// Remainder with the sign of the dividend (C semantics).
    pub fn rem_trunc(&self, d: &Integer) -> Result<Integer> {
        if d.is_zero() {
            return Err(LieError::DivisionByZero);
        }
        if let (Repr::Small(a), Repr::Small(b)) = (&self.0, &d.0)
            && let Some(r) = a.checked_rem(*b) {
                return Ok(Integer::from(r));
            }
        Ok(Integer::from_big(self.to_big() % d.to_big()))
    }

    /// LiE's `mod`: the modulus must be positive, the result lies in `0..m`.
    pub fn modulo(&self, m: &Integer) -> Result<Integer> {
        if !m.is_positive() {
            return Err(LieError::InvalidArgument(
                "Remainder should be modulo positive number.".into(),
            ));
        }
        let r = self.rem_trunc(m)?;
        Ok(if r.is_negative() { r + m } else { r })
    }

    /// `self` raised to a non-negative power, by repeated squaring.
    pub fn pow(&self, exp: &Integer) -> Result<Integer> {
        if exp.is_negative() {
            return Err(LieError::InvalidArgument(
                "Negative exponent; I cannot compute that power.".into(),
            ));
        }
        // Trivial bases first: they allow arbitrarily large exponents.
        match self.to_i64() {
            Some(0) => return Ok(if exp.is_zero() { Integer::ONE } else { Integer::ZERO }),
            Some(1) => return Ok(Integer::ONE),
            Some(-1) => {
                return Ok(if exp.to_bigint().is_even() { Integer::ONE } else { Integer::from(-1) });
            }
            _ => {}
        }
        let e = exp.to_i64().and_then(|e| u32::try_from(e).ok()).ok_or(LieError::Overflow)?;
        Ok(Integer::from_big(num_traits::pow(self.to_big(), e as usize)))
    }

    /// Greatest common divisor (non-negative).
    pub fn gcd(&self, other: &Integer) -> Integer {
        if let (Repr::Small(a), Repr::Small(b)) = (&self.0, &other.0)
            && *a != i64::MIN && *b != i64::MIN {
                return Integer::from(a.gcd(b));
            }
        Integer::from_big(self.to_big().gcd(&other.to_big()))
    }

    /// Factorial `n!` (LiE's `fac`).
    pub fn factorial(n: u64) -> Integer {
        let mut r = Integer::ONE;
        for i in 2..=n {
            r *= Integer::from(i as i64);
        }
        r
    }

    /// Prime factorisation of the absolute value, as `(prime, exponent)` pairs
    /// in increasing order (LiE's `factor`). Zero and units give an empty list.
    pub fn factor(&self) -> Vec<(Integer, u32)> {
        let mut n = self.abs().to_big();
        let mut result = Vec::new();
        if n.is_zero() {
            return result;
        }
        let mut push = |p: BigInt, n: &mut BigInt| {
            let mut k = 0;
            while (&*n % &p).is_zero() {
                *n /= &p;
                k += 1;
            }
            if k > 0 {
                result.push((Integer::from_big(p), k));
            }
        };
        for p in [2u32, 3, 5] {
            push(BigInt::from(p), &mut n);
        }
        // Wheel modulo 30 as in factor.c: candidates 7, 11, 13, ...
        const INC: [u32; 8] = [4, 2, 4, 2, 4, 6, 2, 6];
        let mut p = BigInt::from(7u32);
        let mut i = 0;
        while &p * &p <= n {
            push(p.clone(), &mut n);
            p += INC[i];
            i = (i + 1) % INC.len();
        }
        if !n.is_one() {
            result.push((Integer::from_big(n), 1));
        }
        result
    }
}

impl Default for Integer {
    fn default() -> Self {
        Integer::ZERO
    }
}

impl From<i64> for Integer {
    fn from(v: i64) -> Self {
        Integer(Repr::Small(v))
    }
}

impl From<i32> for Integer {
    fn from(v: i32) -> Self {
        Integer(Repr::Small(v as i64))
    }
}

impl From<u64> for Integer {
    fn from(v: u64) -> Self {
        Integer::from_big(BigInt::from(v))
    }
}

impl From<usize> for Integer {
    fn from(v: usize) -> Self {
        Integer::from(v as u64)
    }
}

impl From<BigInt> for Integer {
    fn from(v: BigInt) -> Self {
        Integer::from_big(v)
    }
}

impl Ord for Integer {
    fn cmp(&self, other: &Self) -> Ordering {
        match (&self.0, &other.0) {
            (Repr::Small(a), Repr::Small(b)) => a.cmp(b),
            _ => self.to_big().cmp(&other.to_big()),
        }
    }
}

impl PartialOrd for Integer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq<i64> for Integer {
    fn eq(&self, other: &i64) -> bool {
        self.to_i64() == Some(*other)
    }
}

impl Neg for &Integer {
    type Output = Integer;
    fn neg(self) -> Integer {
        match &self.0 {
            Repr::Small(s) => match s.checked_neg() {
                Some(n) => Integer::from(n),
                None => Integer::from_big(-BigInt::from(*s)),
            },
            Repr::Big(b) => Integer::from_big(-b),
        }
    }
}

impl Neg for Integer {
    type Output = Integer;
    fn neg(self) -> Integer {
        -&self
    }
}

macro_rules! binop {
    ($Trait:ident, $method:ident, $checked:ident, $op:tt, $Assign:ident, $assign:ident) => {
        impl $Trait<&Integer> for &Integer {
            type Output = Integer;
            fn $method(self, rhs: &Integer) -> Integer {
                if let (Repr::Small(a), Repr::Small(b)) = (&self.0, &rhs.0) {
                    if let Some(r) = a.$checked(*b) {
                        return Integer(Repr::Small(r));
                    }
                }
                Integer::from_big(self.to_big() $op rhs.to_big())
            }
        }
        impl $Trait<Integer> for Integer {
            type Output = Integer;
            fn $method(self, rhs: Integer) -> Integer {
                &self $op &rhs
            }
        }
        impl $Trait<&Integer> for Integer {
            type Output = Integer;
            fn $method(self, rhs: &Integer) -> Integer {
                &self $op rhs
            }
        }
        impl $Trait<Integer> for &Integer {
            type Output = Integer;
            fn $method(self, rhs: Integer) -> Integer {
                self $op &rhs
            }
        }
        impl $Assign<&Integer> for Integer {
            fn $assign(&mut self, rhs: &Integer) {
                *self = &*self $op rhs;
            }
        }
        impl $Assign<Integer> for Integer {
            fn $assign(&mut self, rhs: Integer) {
                *self = &*self $op &rhs;
            }
        }
    };
}

binop!(Add, add, checked_add, +, AddAssign, add_assign);
binop!(Sub, sub, checked_sub, -, SubAssign, sub_assign);
binop!(Mul, mul, checked_mul, *, MulAssign, mul_assign);

impl std::iter::Sum for Integer {
    fn sum<I: Iterator<Item = Integer>>(iter: I) -> Integer {
        iter.fold(Integer::ZERO, |a, b| a + b)
    }
}

impl std::iter::Product for Integer {
    fn product<I: Iterator<Item = Integer>>(iter: I) -> Integer {
        iter.fold(Integer::ONE, |a, b| a * b)
    }
}

impl fmt::Display for Integer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            Repr::Small(s) => fmt::Display::fmt(s, f),
            Repr::Big(b) => fmt::Display::fmt(b, f),
        }
    }
}

impl fmt::Debug for Integer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

impl FromStr for Integer {
    type Err = LieError;
    fn from_str(s: &str) -> Result<Integer> {
        BigInt::from_str(s.trim())
            .map(Integer::from_big)
            .map_err(|_| LieError::InvalidArgument(format!("Not an integer: {s}")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn i(s: &str) -> Integer {
        s.parse().unwrap()
    }

    #[test]
    fn promotion_and_demotion() {
        let max = Integer::from(i64::MAX);
        let big = &max + &Integer::ONE;
        assert_eq!(big.to_string(), "9223372036854775808");
        assert_eq!(big.to_i64(), None);
        let back = big - Integer::ONE;
        assert_eq!(back.to_i64(), Some(i64::MAX));
        assert_eq!(back, max);
        assert_eq!(-Integer::from(i64::MIN), i("9223372036854775808"));
    }

    #[test]
    fn division_semantics() {
        let d = |a: i64, b: i64| Integer::from(a).div_trunc(&Integer::from(b)).unwrap();
        assert_eq!(d(7, 2), 3);
        assert_eq!(d(-7, 2), -3);
        let m = |a: i64, b: i64| Integer::from(a).modulo(&Integer::from(b)).unwrap();
        assert_eq!(m(-7, 3), 2);
        assert_eq!(m(7, 3), 1);
        assert_eq!(m(-6, 3), 0);
        assert!(Integer::from(1).div_trunc(&Integer::ZERO).is_err());
        assert!(Integer::from(1).modulo(&Integer::from(-3)).is_err());
        let big = i("-100000000000000000000000000001");
        assert_eq!(big.modulo(&Integer::from(10)).unwrap(), 9);
        assert_eq!(Integer::from(i64::MIN).div_trunc(&Integer::from(-1)).unwrap(), i("9223372036854775808"));
    }

    #[test]
    fn powers() {
        assert_eq!(Integer::from(2).pow(&Integer::from(100)).unwrap(), i("1267650600228229401496703205376"));
        assert_eq!(Integer::from(-1).pow(&i("100000000000000000001")).unwrap(), -1);
        assert_eq!(Integer::ZERO.pow(&Integer::ZERO).unwrap(), 1);
        assert!(Integer::from(2).pow(&Integer::from(-1)).is_err());
    }

    #[test]
    fn factorisation() {
        let f = Integer::from(696729600).factor();
        let s: Vec<_> = f.iter().map(|(p, k)| (p.to_i64().unwrap(), *k)).collect();
        assert_eq!(s, vec![(2, 14), (3, 5), (5, 2), (7, 1)]);
        assert_eq!(Integer::from(97).factor(), vec![(Integer::from(97), 1)]);
    }
}
