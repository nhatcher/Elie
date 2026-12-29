//! The values manipulated by LiE built-ins, and their types.

use elie::representation::Representation;
use elie::superalgebra::SuperModule;
use elie::{CartanAlgebra, Entry, Group, Integer, LieError, Matrix, Poly, QueerAlgebra, Result, SuperAlgebra};
use std::fmt;
use std::sync::Arc;

/// The type of a [`Value`], named as in LiE (`int`, `vec`, `mat`, `pol`,
/// `grp`, `tex`, `void`), plus `rep` for explicit representations, `sup`
/// `queer` and `cartan` for superalgebras and `srep` for their representations (not in LiE).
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
    /// An irreducible representation given by matrices (not in LiE).
    Rep,
    /// A Lie superalgebra (not in LiE).
    Sup,
    /// The superalgebra `q(n)` (not in LiE).
    Queer,
    /// A superalgebra of Cartan type: `W(n)`, `S(n)`, `H(n)` (not in LiE).
    Cartan,
    /// An irreducible representation of a superalgebra, given by matrices.
    SRep,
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
            Type::Rep => "rep",
            Type::Sup => "sup",
            Type::Queer => "queer",
            Type::Cartan => "cartan",
            Type::SRep => "srep",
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
    Rep(Arc<Representation>),
    Sup(SuperAlgebra),
    Queer(QueerAlgebra),
    Cartan(CartanAlgebra),
    SRep(Arc<SuperModule>),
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
            Value::Rep(_) => Type::Rep,
            Value::Sup(_) => Type::Sup,
            Value::Queer(_) => Type::Queer,
            Value::Cartan(_) => Type::Cartan,
            Value::SRep(_) => Type::SRep,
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

    /// The representation.
    pub fn as_rep(&self) -> &Representation {
        match self {
            Value::Rep(r) => r,
            v => panic!("expected rep, got {}", v.ty()),
        }
    }

    /// The superalgebra.
    pub fn as_sup(&self) -> &SuperAlgebra {
        match self {
            Value::Sup(s) => s,
            v => panic!("expected sup, got {}", v.ty()),
        }
    }

    /// The superalgebra `q(n)`.
    pub fn as_queer(&self) -> &QueerAlgebra {
        match self {
            Value::Queer(q) => q,
            v => panic!("expected queer, got {}", v.ty()),
        }
    }

    /// The superalgebra of Cartan type.
    pub fn as_cartan(&self) -> &CartanAlgebra {
        match self {
            Value::Cartan(c) => c,
            v => panic!("expected cartan, got {}", v.ty()),
        }
    }

    /// The representation of a superalgebra.
    pub fn as_srep(&self) -> &SuperModule {
        match self {
            Value::SRep(m) => m,
            v => panic!("expected srep, got {}", v.ty()),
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

impl From<Representation> for Value {
    fn from(r: Representation) -> Self {
        Value::Rep(Arc::new(r))
    }
}

impl From<QueerAlgebra> for Value {
    fn from(q: QueerAlgebra) -> Self {
        Value::Queer(q)
    }
}

impl From<CartanAlgebra> for Value {
    fn from(c: CartanAlgebra) -> Self {
        Value::Cartan(c)
    }
}

impl From<SuperAlgebra> for Value {
    fn from(s: SuperAlgebra) -> Self {
        Value::Sup(s)
    }
}

impl From<SuperModule> for Value {
    fn from(m: SuperModule) -> Self {
        Value::SRep(Arc::new(m))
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
