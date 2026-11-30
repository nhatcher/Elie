//! The values manipulated by LiE built-ins, and their types.

use elie::{Entry, Group, Integer, LieError, Matrix, Poly, Result};
use std::fmt;

/// The type of a [`Value`], named as in LiE (`int`, `vec`, `mat`, `pol`,
/// `grp`, `tex`, `void`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Type {
    /// An arbitrary precision integer.
    Int,
    /// A vector of machine integers.
    Vec,
    /// A matrix of machine integers.
    Mat,
    /// A Laurent polynomial with integer coefficients.
    Pol,
    /// A reductive group.
    Grp,
    /// A text string.
    Tex,
    /// No value.
    Void,
}

impl Type {
    /// LiE's name for the type.
    pub fn name(self) -> &'static str {
        match self {
            Type::Int => "int",
            Type::Vec => "vec",
            Type::Mat => "mat",
            Type::Pol => "pol",
            Type::Grp => "grp",
            Type::Tex => "tex",
            Type::Void => "void",
        }
    }
}

impl fmt::Display for Type {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A LiE value.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Int(Integer),
    Vec(Vec<Entry>),
    Mat(Matrix),
    Pol(Poly),
    Grp(Group),
    Tex(String),
    Void,
}

impl Value {
    /// The type of the value.
    pub fn ty(&self) -> Type {
        match self {
            Value::Int(_) => Type::Int,
            Value::Vec(_) => Type::Vec,
            Value::Mat(_) => Type::Mat,
            Value::Pol(_) => Type::Pol,
            Value::Grp(_) => Type::Grp,
            Value::Tex(_) => Type::Tex,
            Value::Void => Type::Void,
        }
    }

    /// An integer value from a machine integer.
    pub fn int(i: Entry) -> Value {
        Value::Int(Integer::from(i))
    }

    /// A boolean as LiE represents it (0 or 1).
    pub fn bool(b: bool) -> Value {
        Value::int(b as Entry)
    }

    // Accessors used by the built-in table; the registry has already
    // checked the types, so a mismatch is a programming error.

    /// The integer.
    pub fn as_int(&self) -> &Integer {
        match self {
            Value::Int(i) => i,
            v => panic!("expected int, got {}", v.ty()),
        }
    }

    /// The integer as a machine integer.
    pub fn as_entry(&self) -> Result<Entry> {
        self.as_int().to_entry()
    }

    /// The integer as a non-negative index or count.
    pub fn as_usize(&self) -> Result<usize> {
        let e = self.as_entry()?;
        usize::try_from(e).map_err(|_| LieError::InvalidArgument(format!("Expected a non-negative number, got {e}.")))
    }

    /// The vector.
    pub fn as_vec(&self) -> &[Entry] {
        match self {
            Value::Vec(v) => v,
            v => panic!("expected vec, got {}", v.ty()),
        }
    }

    /// The matrix.
    pub fn as_mat(&self) -> &Matrix {
        match self {
            Value::Mat(m) => m,
            v => panic!("expected mat, got {}", v.ty()),
        }
    }

    /// The polynomial.
    pub fn as_pol(&self) -> &Poly {
        match self {
            Value::Pol(p) => p,
            v => panic!("expected pol, got {}", v.ty()),
        }
    }

    /// The group.
    pub fn as_grp(&self) -> &Group {
        match self {
            Value::Grp(g) => g,
            v => panic!("expected grp, got {}", v.ty()),
        }
    }

    /// The text.
    pub fn as_tex(&self) -> &str {
        match self {
            Value::Tex(t) => t,
            v => panic!("expected tex, got {}", v.ty()),
        }
    }
}

impl From<Integer> for Value {
    fn from(i: Integer) -> Self {
        Value::Int(i)
    }
}

impl From<Vec<Entry>> for Value {
    fn from(v: Vec<Entry>) -> Self {
        Value::Vec(v)
    }
}

impl From<Matrix> for Value {
    fn from(m: Matrix) -> Self {
        Value::Mat(m)
    }
}

impl From<Poly> for Value {
    fn from(p: Poly) -> Self {
        Value::Pol(p)
    }
}

impl From<Group> for Value {
    fn from(g: Group) -> Self {
        Value::Grp(g)
    }
}

impl From<String> for Value {
    fn from(s: String) -> Self {
        Value::Tex(s)
    }
}

/// Values print as LiE prints them (see [`crate::print`]).
impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&crate::print::format(self))
    }
}
