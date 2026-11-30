//! Error type shared by the whole library.
//!
//! LiE reports errors with `error()` and a `longjmp` back to the interpreter;
//! here every fallible operation returns [`Result`].

use std::fmt;

/// Errors raised by LiE computations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LieError {
    /// A machine-integer (`Entry`) computation overflowed.
    Overflow,
    /// Division (or remainder) by zero.
    DivisionByZero,
    /// A value too large to be converted to a machine integer.
    IntegerTooBig,
    /// A group name or group parameters that do not describe a valid group.
    InvalidGroup(String),
    /// Sizes of arguments do not fit together.
    DimensionMismatch { expected: usize, found: usize },
    /// Any other invalid argument, with a LiE-style message.
    InvalidArgument(String),
}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, LieError>;

impl fmt::Display for LieError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LieError::Overflow => write!(f, "Integer overflow"),
            LieError::DivisionByZero => write!(f, "Division by zero"),
            LieError::IntegerTooBig => write!(f, "Integer too big"),
            LieError::InvalidGroup(s) => write!(f, "Invalid group: {s}"),
            LieError::DimensionMismatch { expected, found } => {
                write!(f, "Size mismatch: expected {expected}, found {found}")
            }
            LieError::InvalidArgument(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for LieError {}

/// Shorthand for building an [`LieError::InvalidArgument`] error.
pub(crate) fn invalid<T>(msg: impl Into<String>) -> Result<T> {
    Err(LieError::InvalidArgument(msg.into()))
}

/// Check that a length equals the expected one.
pub(crate) fn check_len(expected: usize, found: usize) -> Result<()> {
    if expected == found {
        Ok(())
    } else {
        Err(LieError::DimensionMismatch { expected, found })
    }
}
