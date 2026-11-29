//! Checked arithmetic on machine integers and integer vectors.
//!
//! The C version of LiE uses `long` arithmetic that silently wraps on
//! overflow. Here every operation that can grow is checked and reports
//! [`LieError::Overflow`]. Vectors are plain slices / `Vec<Entry>`; this module
//! holds the row operations of `box/matrix.c` and the vector built-ins of
//! `static/static1.c` and `static/static5.c`.

use crate::error::{check_len, LieError, Result};
use crate::Entry;

/// Checked `a + b`.
#[inline]
pub fn add(a: Entry, b: Entry) -> Result<Entry> {
    a.checked_add(b).ok_or(LieError::Overflow)
}

/// Checked `a - b`.
#[inline]
pub fn sub(a: Entry, b: Entry) -> Result<Entry> {
    a.checked_sub(b).ok_or(LieError::Overflow)
}

/// Checked `a * b`.
#[inline]
pub fn mul(a: Entry, b: Entry) -> Result<Entry> {
    a.checked_mul(b).ok_or(LieError::Overflow)
}

/// Checked `-a`.
#[inline]
pub fn neg(a: Entry) -> Result<Entry> {
    a.checked_neg().ok_or(LieError::Overflow)
}

/// Checked `a / b`, truncating towards zero.
#[inline]
pub fn div(a: Entry, b: Entry) -> Result<Entry> {
    if b == 0 {
        return Err(LieError::DivisionByZero);
    }
    a.checked_div(b).ok_or(LieError::Overflow)
}

/// Checked `a * b + c`.
#[inline]
pub fn mul_add(a: Entry, b: Entry, c: Entry) -> Result<Entry> {
    add(mul(a, b)?, c)
}

/// LiE's `mod` on machine integers: `n` must be positive, result in `0..n`.
pub fn modulo(x: Entry, n: Entry) -> Result<Entry> {
    if n <= 0 {
        return Err(LieError::InvalidArgument("Modulus must be positive number.".into()));
    }
    Ok(x.rem_euclid(n))
}

/// Greatest common divisor of two machine integers (non-negative).
pub fn gcd(a: Entry, b: Entry) -> Result<Entry> {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    Entry::try_from(a).map_err(|_| LieError::Overflow)
}

/// Inner product `Σ v[i]*w[i]` (LiE's `inprow` and `v*w` on vectors).
pub fn inner(v: &[Entry], w: &[Entry]) -> Result<Entry> {
    check_len(v.len(), w.len())?;
    v.iter().zip(w).try_fold(0, |s, (&a, &b)| mul_add(a, b, s))
}

/// Component-wise `v + w`.
pub fn add_vec(v: &[Entry], w: &[Entry]) -> Result<Vec<Entry>> {
    check_len(v.len(), w.len())?;
    v.iter().zip(w).map(|(&a, &b)| add(a, b)).collect()
}

/// Component-wise `v - w`.
pub fn sub_vec(v: &[Entry], w: &[Entry]) -> Result<Vec<Entry>> {
    check_len(v.len(), w.len())?;
    v.iter().zip(w).map(|(&a, &b)| sub(a, b)).collect()
}

/// `f * v`.
pub fn scale_vec(f: Entry, v: &[Entry]) -> Result<Vec<Entry>> {
    v.iter().map(|&a| mul(f, a)).collect()
}

/// `-v`.
pub fn neg_vec(v: &[Entry]) -> Result<Vec<Entry>> {
    v.iter().map(|&a| neg(a)).collect()
}

/// `v / d`, component-wise truncating division.
pub fn div_vec(v: &[Entry], d: Entry) -> Result<Vec<Entry>> {
    v.iter().map(|&a| div(a, d)).collect()
}

/// `v % n`, component-wise LiE `mod` (requires `n > 0`).
pub fn mod_vec(v: &[Entry], n: Entry) -> Result<Vec<Entry>> {
    v.iter().map(|&a| modulo(a, n)).collect()
}

/// In place `v += f*w` (LiE's `add_xrow_to`).
pub fn add_scaled_to(v: &mut [Entry], f: Entry, w: &[Entry]) -> Result<()> {
    check_len(v.len(), w.len())?;
    for (a, &b) in v.iter_mut().zip(w) {
        *a = mul_add(f, b, *a)?;
    }
    Ok(())
}

/// In place `v += w`.
pub fn add_to(v: &mut [Entry], w: &[Entry]) -> Result<()> {
    check_len(v.len(), w.len())?;
    for (a, &b) in v.iter_mut().zip(w) {
        *a = add(*a, b)?;
    }
    Ok(())
}

/// In place `v -= w`.
pub fn sub_from(v: &mut [Entry], w: &[Entry]) -> Result<()> {
    check_len(v.len(), w.len())?;
    for (a, &b) in v.iter_mut().zip(w) {
        *a = sub(*a, b)?;
    }
    Ok(())
}

/// Sum of the components.
pub fn sum(v: &[Entry]) -> Result<Entry> {
    v.iter().try_fold(0, |s, &a| add(s, a))
}

/// Greatest common divisor of all components (LiE's `gcd(vec)`); `0` for the
/// zero vector.
pub fn gcd_vec(v: &[Entry]) -> Result<Entry> {
    v.iter().try_fold(0, |g, &a| gcd(g, a))
}

/// `v` reversed (LiE's `!v`).
pub fn reverse_vec(v: &[Entry]) -> Vec<Entry> {
    v.iter().rev().copied().collect()
}

/// The `i`-th unit vector of length `n` (LiE's `id(n,i)`, 0-based here).
pub fn unit_vec(n: usize, i: usize) -> Vec<Entry> {
    let mut v = vec![0; n];
    if i < n {
        v[i] = 1;
    }
    v
}

/// Whether all components are non-negative (a dominant weight).
pub fn is_nonnegative(v: &[Entry]) -> bool {
    v.iter().all(|&a| a >= 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked() {
        assert_eq!(add(i64::MAX, 1), Err(LieError::Overflow));
        assert_eq!(mul(i64::MAX / 2 + 1, 2), Err(LieError::Overflow));
        assert_eq!(inner(&[1, 2, 3], &[4, 5, 6]), Ok(32));
        assert!(inner(&[1, 2], &[1]).is_err());
        assert_eq!(modulo(-7, 3), Ok(2));
        assert_eq!(div(-7, 2), Ok(-3));
        assert_eq!(div(i64::MIN, -1), Err(LieError::Overflow));
    }

    #[test]
    fn gcds() {
        assert_eq!(gcd_vec(&[12, -18, 30]), Ok(6));
        assert_eq!(gcd_vec(&[0, 0]), Ok(0));
        assert_eq!(gcd_vec(&[0, -5]), Ok(5));
    }
}
