//! # elie-builtins
//!
//! The language-neutral layer between the `elie` library and the front ends
//! that expose it to users (the Rhai engine `elie-rhai`, a future LiE-syntax
//! interpreter):
//!
//! * [`Value`] and [`Type`]: the values LiE manipulates;
//! * [`Registry`]: every LiE built-in, with its overloads, argument checks
//!   and LiE-style error messages, and overload resolution including the
//!   default group ([`Session`]);
//! * [`print`]: values printed exactly as LiE prints them.
//!
//! ```
//! use elie_builtins::{Registry, Session, Value};
//!
//! let reg = Registry::standard();
//! let mut session = Session::default();
//! let e8 = Value::Grp("E8".parse().unwrap());
//! let d = reg.call(&mut session, "dim", &[Value::Vec(vec![1, 0, 0, 0, 0, 0, 0, 0]), e8]).unwrap();
//! assert_eq!(d.to_string(), "3875");
//! ```

pub mod literal;
pub mod print;
mod registry;
mod super_table;
mod table;
mod value;

pub use registry::{Builtin, BuiltinFn, Registry, Session};
pub use super_table::{named_super_generator, MAX_SUPER_REP_DIM};
pub use table::{named_generator, MAX_DENSE_DIM, MAX_REP_DIM};
pub use value::{Type, Value};
