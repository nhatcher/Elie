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
//! * Indices are 0-based (the LiE language is 1-based); Weyl words keep
//!   LiE's numbering of simple reflections `1..=s`.
//!
//! ```
//! use elie::{rep, Group, Poly};
//!
//! let e8: Group = "E8".parse()?;
//! assert_eq!(rep::dim(&e8, &[1, 0, 0, 0, 0, 0, 0, 0])?, 3875);
//!
//! let a2: Group = "A2".parse()?;
//! let t = rep::tensor(&a2, &Poly::x(&[1, 0]), &Poly::x(&[0, 1]))?;
//! assert_eq!(t.to_string(), "1X[1,1] +1X[0,0]");
//! # Ok::<(), elie::LieError>(())
//! ```

// Index loops mirror the mathematics (and the C original) more clearly here.
#![allow(clippy::needless_range_loop)]

pub mod error;

pub use error::{LieError, Result};

/// Machine integer used for weights, roots and matrix entries (LiE's `entry`).
pub type Entry = i64;
pub mod chevalley;
pub mod clebsch;
pub mod coxeter;
pub mod entry;
pub mod group;
pub mod integer;
pub mod linalg;
pub mod matrix;
pub mod ordering;
pub mod poly;
pub mod rational;
pub mod rep;
pub mod representation;
pub mod sparse;
pub mod subgroups;
pub mod superalgebra;
pub mod symmetric;
pub mod weyl;

pub use group::{Group, LieType, SimpleGroup};
pub use integer::Integer;
pub use matrix::Matrix;
pub use ordering::Order;
pub use poly::{Poly, PolyAccumulator};
pub use rational::Rational;
pub use sparse::SparseMatrix;
pub use superalgebra::{CartanAlgebra, QueerAlgebra, SuperAlgebra};
