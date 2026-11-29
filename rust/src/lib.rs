//! # LiE in Rust
//!
//! A port of the computer algebra package **LiE** (for computations with
//! reductive Lie groups and their representations) to Rust, usable natively
//! and from WebAssembly. See `PORTING.md` at the repository root for the
//! design.
//!
//! Conventions:
//! * Weights, roots and matrices use machine integers ([`Entry`] = `i64`)
//!   with *checked* arithmetic: overflow yields [`LieError::Overflow`].
//! * Coefficients and multiplicities are arbitrary precision [`Integer`]s.
//! * Indices are 0-based (the LiE language is 1-based).

// Index loops mirror the mathematics (and the C original) more clearly here.
#![allow(clippy::needless_range_loop)]

pub mod error;

pub use error::{LieError, Result};

/// Machine integer used for weights, roots and matrix entries (LiE's `entry`).
pub type Entry = i64;
pub mod coxeter;
pub mod entry;
pub mod group;
pub mod integer;
pub mod matrix;
pub mod ordering;
pub mod poly;
pub mod rep;
pub mod subgroups;
pub mod symmetric;
pub mod weyl;

pub use group::{Group, LieType, SimpleGroup};
pub use integer::Integer;
pub use matrix::Matrix;
pub use ordering::Order;
pub use poly::{Poly, PolyAccumulator};
