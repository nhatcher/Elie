//! The table of built-in functions and overload resolution.

use crate::value::{Type, Value};
use elie::{Group, LieError, Matrix, Result};
use std::collections::HashMap;
use std::sync::OnceLock;

/// State shared by the built-ins of one session (one REPL, one script run).
#[derive(Clone, Debug, Default)]
pub struct Session {
    /// The group used when a built-in's group argument is omitted
    /// (LiE's `setdefault`).
    pub default_group: Option<Group>,
}

/// Implementation of a built-in: receives arguments of exactly the declared
/// types.
pub type BuiltinFn = fn(&mut Session, &[Value]) -> Result<Value>;

/// One overload of a built-in function.
#[derive(Clone)]
pub struct Builtin {
    /// Name as in LiE; operators use their symbol (`+`, `^`, `|`, ...).
    pub name: &'static str,
    /// Parameter types.
    pub params: &'static [Type],
    /// Result type.
    pub result: Type,
    /// Whether the last parameter is a group that may be omitted, in which
    /// case the session's default group is used.
    pub default_group: bool,
    /// One-line description.
    pub doc: &'static str,
    /// Category, for documentation (set by the registry when adding).
    pub category: &'static str,
    /// Implementation.
    pub f: BuiltinFn,
}

impl Builtin {
    /// Signature such as `dim(vec,grp)`.
    pub fn signature(&self) -> String {
        let p: Vec<&str> = self.params.iter().map(|t| t.name()).collect();
        format!("{}({})", self.name, p.join(","))
    }
}

/// The set of built-ins, indexed by name.
pub struct Registry {
    builtins: Vec<Builtin>,
    by_name: HashMap<&'static str, Vec<usize>>,
    category: &'static str,
}

/// Whether a value can be passed for a parameter of type `t`, possibly
/// after conversion (an empty vector `[]` also denotes an empty matrix).
fn coerce(v: &Value, t: Type) -> Option<Value> {
    if v.ty() == t {
        return Some(v.clone());
    }
    match (v, t) {
        (Value::Vec(x), Type::Mat) if x.is_empty() => Some(Value::Mat(Matrix::zero(0, 0))),
        _ => None,
    }
}

fn coerce_all(args: &[Value], params: &[Type]) -> Option<Vec<Value>> {
    if args.len() != params.len() {
        return None;
    }
    args.iter().zip(params).map(|(a, &t)| coerce(a, t)).collect()
}

impl Registry {
    fn new() -> Registry {
        Registry { builtins: Vec::new(), by_name: HashMap::new(), category: "" }
    }

    /// Set the category of the built-ins added next.
    pub fn set_category(&mut self, category: &'static str) {
        self.category = category;
    }

    /// Add an overload; its category is the current one.
    pub fn add(&mut self, mut b: Builtin) {
        b.category = self.category;
        self.by_name.entry(b.name).or_default().push(self.builtins.len());
        self.builtins.push(b);
    }

    /// The standard registry with all of LiE's mathematical built-ins.
    pub fn standard() -> &'static Registry {
        static REG: OnceLock<Registry> = OnceLock::new();
        REG.get_or_init(|| {
            let mut r = Registry::new();
            crate::table::register_all(&mut r);
            r
        })
    }

    /// All overloads, in registration order.
    pub fn builtins(&self) -> &[Builtin] {
        &self.builtins
    }

    /// Distinct names.
    pub fn names(&self) -> Vec<&'static str> {
        let mut v: Vec<&'static str> = self.by_name.keys().copied().collect();
        v.sort_unstable();
        v
    }

    /// The overloads of `name`.
    pub fn overloads(&self, name: &str) -> impl Iterator<Item = &Builtin> {
        self.by_name.get(name).into_iter().flatten().map(move |&i| &self.builtins[i])
    }

    /// Whether some overload of `name` takes `n` arguments (counting an
    /// omissible default group as optional).
    pub fn accepts_arity(&self, name: &str, n: usize) -> bool {
        self.overloads(name).any(|b| b.params.len() == n || (b.default_group && b.params.len() == n + 1))
    }

    /// Resolve the overload for the given arguments and call it.
    pub fn call(&self, session: &mut Session, name: &str, args: &[Value]) -> Result<Value> {
        let overloads: Vec<&Builtin> = self.overloads(name).collect();
        if overloads.is_empty() {
            return Err(LieError::InvalidArgument(format!("Unknown function {name}.")));
        }
        // Exact match first, then with conversions.
        for b in &overloads {
            if b.params.len() == args.len() && args.iter().zip(b.params).all(|(a, &t)| a.ty() == t) {
                return (b.f)(session, args);
            }
        }
        for b in &overloads {
            if let Some(conv) = coerce_all(args, b.params) {
                return (b.f)(session, &conv);
            }
        }
        // Omitted group argument: use the default group.
        let mut needs_default = false;
        for b in &overloads {
            if !b.default_group || b.params.len() != args.len() + 1 {
                continue;
            }
            if let Some(mut conv) = coerce_all(args, &b.params[..args.len()]) {
                match &session.default_group {
                    Some(g) => {
                        conv.push(Value::Grp(g.clone()));
                        return (b.f)(session, &conv);
                    }
                    None => needs_default = true,
                }
            }
        }
        if needs_default {
            return Err(LieError::InvalidArgument("Defaultgroup expected.".into()));
        }
        let given: Vec<&str> = args.iter().map(|a| a.ty().name()).collect();
        let valid: Vec<String> = overloads.iter().map(|b| b.signature()).collect();
        Err(LieError::InvalidArgument(format!(
            "Argument types do not match in call. Types are: {name}({}).\nValid argument types are: {}.",
            given.join(","),
            valid.join(", ")
        )))
    }
}
