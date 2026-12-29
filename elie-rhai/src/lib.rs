//! # elie-rhai
//!
//! LiE for the [Rhai](https://rhai.rs) scripting language. [`LieEngine`] is
//! a Rhai engine with every LiE built-in of [`elie_builtins::Registry`]
//! registered, plus:
//!
//! * custom types `Integer` (big integers), `Poly` and `Group`;
//! * vectors and matrices as ordinary Rhai arrays (`[1,0]`,
//!   `[[1,0],[0,1]]`) with LiE's arithmetic (`+` adds vectors, `*`
//!   multiplies matrices, ...);
//! * group literals: an undefined variable named like a group (`E8`,
//!   `A2B3T1`, `T1`) is that group;
//! * polynomials built with `X`: `3*X([1,0]) + X([0,1])`;
//! * `**` for powers (`^` concatenates vectors and matrices, as in LiE);
//! * `setdefault(G)` so that the group argument can be omitted.
//!
//! Variables and functions persist between calls of [`LieEngine::eval`],
//! like in a REPL session.
//!
//! ```
//! use elie_rhai::LieEngine;
//!
//! let mut lie = LieEngine::new();
//! let r = lie.eval("dim([1,0,0,0,0,0,0,0], E8)");
//! assert_eq!(r.display().unwrap(), "3875");
//! let r = lie.eval("let t = tensor([1,0], [0,1], A2); t");
//! assert_eq!(r.display().unwrap(), "1X[0,0] +1X[1,1]");
//! ```

pub mod plot;

pub use plot::Plot;

use elie::{CartanAlgebra, Group, Integer, Matrix, Poly, QueerAlgebra, SuperAlgebra};
use elie_builtins::{print, Registry, Session, Type, Value};
pub use rhai;
use rhai::{Array, Dynamic, Engine, EvalAltResult, NativeCallContext, Position, Scope, AST, INT};
use std::any::TypeId;
use std::cell::RefCell;
use std::rc::Rc;

/// Rhai names for registry functions whose LiE names cannot be used: `null`
/// and `default` are reserved words in Rhai, and `sort`/`reverse` would
/// shadow Rhai's in-place array methods.
pub const RENAMED: &[(&str, &str)] = &[("null", "zero"), ("default", "default_group"), ("sort", "sorted"), ("reverse", "reversed")];

/// The Rhai name of a registry function.
pub fn rhai_name(lie_name: &str) -> &str {
    RENAMED.iter().find(|(l, _)| *l == lie_name).map_or(lie_name, |(_, r)| r)
}

/// The registry name of a Rhai function.
pub fn lie_name(rhai_name: &str) -> &str {
    RENAMED.iter().find(|(_, r)| *r == rhai_name).map_or(rhai_name, |(l, _)| l)
}

#[derive(Default)]
struct State {
    session: Session,
    output: Vec<String>,
}

type Shared = Rc<RefCell<State>>;

fn runtime_error(msg: impl Into<String>, pos: Position) -> Box<EvalAltResult> {
    Box::new(EvalAltResult::ErrorRuntime(Dynamic::from(msg.into()), pos))
}

/// Convert a Rhai value to a LiE value. Arrays of integers are vectors,
/// arrays of such arrays (of equal length) are matrices.
pub fn to_value(d: &Dynamic) -> Result<Value, String> {
    if let Ok(i) = d.as_int() {
        return Ok(Value::int(i));
    }
    if let Ok(b) = d.as_bool() {
        return Ok(Value::bool(b));
    }
    if d.is_unit() {
        return Ok(Value::Void);
    }
    if d.is_string() {
        return Ok(Value::Tex(d.clone().into_string().unwrap()));
    }
    if let Some(i) = d.read_lock::<Integer>() {
        return Ok(Value::Int(i.clone()));
    }
    if let Some(p) = d.read_lock::<Poly>() {
        return Ok(Value::Pol(p.clone()));
    }
    if let Some(g) = d.read_lock::<Group>() {
        return Ok(Value::Grp(g.clone()));
    }
    if let Some(r) = d.read_lock::<Rep>() {
        return Ok(Value::Rep(r.0.clone()));
    }
    if let Some(c) = d.read_lock::<CartanAlgebra>() {
        return Ok(Value::Cartan(c.clone()));
    }
    if let Some(q) = d.read_lock::<QueerAlgebra>() {
        return Ok(Value::Queer(q.clone()));
    }
    if let Some(s) = d.read_lock::<SuperAlgebra>() {
        return Ok(Value::Sup(s.clone()));
    }
    if let Some(r) = d.read_lock::<SuperRep>() {
        return Ok(Value::SRep(r.0.clone()));
    }
    if let Some(arr) = d.read_lock::<Array>() {
        return array_to_value(&arr);
    }
    Err(format!("A value of type {} cannot be passed to LiE functions.", d.type_name()))
}

fn entry_of(d: &Dynamic) -> Option<elie::Entry> {
    if let Ok(i) = d.as_int() {
        return Some(i);
    }
    d.read_lock::<Integer>().and_then(|i| i.to_i64())
}

fn int_row(arr: &Array) -> Option<Vec<elie::Entry>> {
    arr.iter().map(entry_of).collect()
}

fn array_to_value(arr: &Array) -> Result<Value, String> {
    if let Some(v) = int_row(arr) {
        return Ok(Value::Vec(v));
    }
    let rows: Option<Vec<Vec<elie::Entry>>> = arr.iter().map(|r| r.read_lock::<Array>().and_then(|a| int_row(&a))).collect();
    match rows {
        Some(rows) => Matrix::from_rows(&rows).map(Value::Mat).map_err(|_| "Matrix rows must have equal lengths.".to_string()),
        None => Err("Expected a vector (array of integers) or a matrix (array of such arrays).".into()),
    }
}

/// Convert a LiE value to a Rhai value; integers that fit become `INT`.
pub fn to_dynamic(v: Value) -> Dynamic {
    match v {
        Value::Int(i) => match i.to_i64() {
            Some(x) => Dynamic::from_int(x),
            None => Dynamic::from(i),
        },
        Value::Vec(v) => Dynamic::from_array(v.into_iter().map(Dynamic::from_int).collect()),
        Value::Mat(m) => Dynamic::from_array(
            m.iter_rows().map(|r| Dynamic::from_array(r.iter().map(|&x| Dynamic::from_int(x)).collect())).collect(),
        ),
        Value::Pol(p) => Dynamic::from(p),
        Value::Grp(g) => Dynamic::from(g),
        Value::Tex(t) => Dynamic::from(t),
        Value::Rep(r) => Dynamic::from(Rep(r)),
        Value::Sup(s) => Dynamic::from(s),
        Value::Queer(q) => Dynamic::from(q),
        Value::Cartan(c) => Dynamic::from(c),
        Value::SRep(r) => Dynamic::from(SuperRep(r)),
        Value::Void => Dynamic::UNIT,
    }
}

/// Format a Rhai value: LiE values print as in LiE, others as Rhai does.
pub fn display(d: &Dynamic) -> String {
    if d.is_bool() {
        return d.to_string();
    }
    if let Some(p) = d.read_lock::<Plot>() {
        return p.summary();
    }
    match to_value(d) {
        Ok(v) => print::format(&v),
        Err(_) => d.to_string(),
    }
}

/// Call the registry function `name` on Rhai values.
fn call_registry(state: &Shared, name: &str, args: &[&Dynamic], pos: Position) -> Result<Value, Box<EvalAltResult>> {
    let vals = args.iter().map(|d| to_value(d)).collect::<Result<Vec<_>, _>>().map_err(|e| runtime_error(e, pos))?;
    let mut st = state.borrow_mut();
    Registry::standard().call(&mut st.session, name, &vals).map_err(|e| runtime_error(e.to_string(), pos))
}

/// An array as text: LiE notation for vectors and matrices of integers,
/// Rhai-like `[a, b]` otherwise.
fn array_string(a: &Array) -> String {
    match array_to_value(a) {
        Ok(v) => print::format(&v),
        Err(_) => {
            let items: Vec<String> =
                a.iter().map(|d| if d.is_string() { format!("{:?}", d.clone().into_string().unwrap()) } else { display(d) }).collect();
            format!("[{}]", items.join(", "))
        }
    }
}

/// A closure forwarding a Rhai call to the registry function `name`.
fn forward(state: &Shared, name: &'static str, to_bool: bool) -> impl Fn(NativeCallContext, &mut [&mut Dynamic]) -> Result<Dynamic, Box<EvalAltResult>> + 'static {
    let state = state.clone();
    move |ctx, args| {
        let refs: Vec<&Dynamic> = args.iter().map(|d| &**d).collect();
        let r = call_registry(&state, name, &refs, ctx.call_position())?;
        Ok(if to_bool { Dynamic::from_bool(!matches!(&r, Value::Int(i) if i.is_zero())) } else { to_dynamic(r) })
    }
}

/// Type ids of the Rhai types that carry LiE values.
fn tid_int() -> TypeId {
    TypeId::of::<INT>()
}
fn tid_big() -> TypeId {
    TypeId::of::<Integer>()
}
fn tid_arr() -> TypeId {
    TypeId::of::<Array>()
}
fn tid_pol() -> TypeId {
    TypeId::of::<Poly>()
}
fn tid_grp() -> TypeId {
    TypeId::of::<Group>()
}
fn tid_rep() -> TypeId {
    TypeId::of::<Rep>()
}

/// A representation (`rep_matrices`) as a Rhai value; shared, since it can
/// be large.
#[derive(Clone)]
pub struct Rep(pub std::sync::Arc<elie::representation::Representation>);

/// A representation of a superalgebra as a Rhai value.
#[derive(Clone)]
pub struct SuperRep(pub std::sync::Arc<elie::superalgebra::SuperModule>);

fn register_types(engine: &mut Engine) {
    engine.register_type_with_name::<SuperAlgebra>("Superalgebra");
    engine.register_fn("to_string", |x: &mut SuperAlgebra| x.to_string());
    engine.register_fn("to_debug", |x: &mut SuperAlgebra| x.to_string());
    engine.register_type_with_name::<QueerAlgebra>("QueerSuperalgebra");
    engine.register_fn("to_string", |x: &mut QueerAlgebra| x.to_string());
    engine.register_fn("to_debug", |x: &mut QueerAlgebra| x.to_string());
    engine.register_type_with_name::<CartanAlgebra>("CartanSuperalgebra");
    engine.register_fn("to_string", |x: &mut CartanAlgebra| x.to_string());
    engine.register_fn("to_debug", |x: &mut CartanAlgebra| x.to_string());
    engine.register_type_with_name::<SuperRep>("SuperRep");
    engine.register_fn("to_string", |x: &mut SuperRep| print::format_srep(&x.0));
    engine.register_fn("to_debug", |x: &mut SuperRep| print::format_srep(&x.0));
    engine.register_type_with_name::<Integer>("Integer");
    engine.register_type_with_name::<Poly>("Poly");
    engine.register_type_with_name::<Group>("Group");
    engine.register_fn("to_string", |x: &mut Integer| x.to_string());
    engine.register_fn("to_debug", |x: &mut Integer| x.to_string());
    engine.register_fn("to_string", |x: &mut Poly| print::format_pol(x));
    engine.register_fn("to_debug", |x: &mut Poly| print::format_pol(x));
    engine.register_fn("to_string", |x: &mut Group| x.to_string());
    engine.register_fn("to_debug", |x: &mut Group| x.to_string());
    engine.register_type_with_name::<Rep>("Rep");
    engine.register_fn("to_string", |x: &mut Rep| print::format_rep(&x.0));
    engine.register_fn("to_debug", |x: &mut Rep| print::format_rep(&x.0));
    // Big integers.
    engine.register_fn("big", |x: INT| Integer::from(x));
    engine.register_fn("big", |x: Integer| x);
    engine.register_fn("big", |s: &str| -> Result<Integer, Box<EvalAltResult>> {
        s.parse::<Integer>().map_err(|e| runtime_error(e.to_string(), Position::NONE))
    });
    engine.register_fn("to_int", |x: Integer| -> Result<INT, Box<EvalAltResult>> {
        x.to_i64().ok_or_else(|| runtime_error("Integer too big", Position::NONE))
    });
    engine.register_fn("to_int", |x: INT| x);
    engine.register_fn("is_big", |_x: Integer| true);
    // LiE formatting of any value; arrays of integers print as LiE vectors
    // and matrices also with `print` and in string interpolation.
    engine.register_fn("lie", |x: Dynamic| display(&x));
    engine.register_fn("to_string", |a: &mut Array| array_string(a));
    engine.register_fn("print", |a: &mut Array| array_string(a));
}

/// `INT` arithmetic that never overflows: results that do not fit in an
/// `INT` become an `Integer` (as LiE promotes to big integers). `%` is
/// LiE's modulo (result in `0..n`), consistent with `Integer`.
fn register_int_arithmetic(engine: &mut Engine) {
    fn big(r: Integer) -> Dynamic {
        to_dynamic(Value::Int(r))
    }
    engine.register_fn("+", |a: INT, b: INT| a.checked_add(b).map_or_else(|| big(Integer::from(a) + Integer::from(b)), Dynamic::from_int));
    engine.register_fn("-", |a: INT, b: INT| a.checked_sub(b).map_or_else(|| big(Integer::from(a) - Integer::from(b)), Dynamic::from_int));
    engine.register_fn("*", |a: INT, b: INT| a.checked_mul(b).map_or_else(|| big(Integer::from(a) * Integer::from(b)), Dynamic::from_int));
    engine.register_fn("-", |a: INT| a.checked_neg().map_or_else(|| big(-Integer::from(a)), Dynamic::from_int));
    engine.register_fn("**", |a: INT, b: INT| -> Result<Dynamic, Box<EvalAltResult>> {
        Integer::from(a).pow(&Integer::from(b)).map(big).map_err(|e| runtime_error(e.to_string(), Position::NONE))
    });
    engine.register_fn("%", |a: INT, b: INT| -> Result<INT, Box<EvalAltResult>> {
        elie::entry::modulo(a, b).map_err(|e| runtime_error(e.to_string(), Position::NONE))
    });
}

fn register_operators(engine: &mut Engine, state: &Shared) {
    register_int_arithmetic(engine);
    let all = [tid_int(), tid_big(), tid_arr(), tid_pol(), tid_grp()];
    // Binary arithmetic: every combination except INT op INT (built in).
    for op in ["+", "-", "*", "/", "%"] {
        for &a in &all {
            for &b in &all {
                if a == tid_int() && b == tid_int() {
                    continue;
                }
                engine.register_raw_fn(op, [a, b], forward(state, op, false));
            }
        }
        // Compound assignment on arrays (`v += w` adds vectors), overriding
        // Rhai's array append. Other types fall back to `x = x op y`.
        let st = state.clone();
        engine.register_fn(format!("{op}="), move |ctx: NativeCallContext, a: &mut Array, b: Array| -> Result<(), Box<EvalAltResult>> {
            let (x, y) = (Dynamic::from_array(a.clone()), Dynamic::from_array(b));
            let r = to_dynamic(call_registry(&st, op, &[&x, &y], ctx.call_position())?);
            match r.try_cast::<Array>() {
                Some(arr) => {
                    *a = arr;
                    Ok(())
                }
                None => Err(runtime_error(format!("The result of {op} is not an array; write x = x {op} y."), ctx.call_position())),
            }
        });
    }
    // Powers: `**` (LiE's `^` on numbers, matrices and polynomials).
    for a in [tid_big(), tid_arr(), tid_pol()] {
        for b in [tid_int(), tid_big()] {
            engine.register_raw_fn("**", [a, b], forward(state, "^", false));
        }
    }
    engine.register_raw_fn("**", [tid_int(), tid_big()], forward(state, "^", false));
    // `^`: concatenation of vectors / matrices, disjoint product of polynomials.
    engine.register_raw_fn("^", [tid_arr(), tid_arr()], forward(state, "^", false));
    engine.register_raw_fn("^", [tid_pol(), tid_pol()], forward(state, "^", false));
    // `|`: coefficient of a monomial, or index of a row.
    engine.register_raw_fn("|", [tid_pol(), tid_arr()], forward(state, "|", false));
    engine.register_raw_fn("|", [tid_arr(), tid_arr()], forward(state, "|", false));
    // Unary minus.
    for a in [tid_big(), tid_arr(), tid_pol()] {
        engine.register_raw_fn("-", [a], forward(state, "-", false));
    }
    // Comparisons.
    let nums = [tid_int(), tid_big()];
    for op in ["==", "!=", "<", ">", "<=", ">="] {
        for &a in &nums {
            for &b in &nums {
                if a == tid_int() && b == tid_int() {
                    continue;
                }
                engine.register_raw_fn(op, [a, b], forward(state, op, true));
            }
        }
    }
    for op in ["==", "!="] {
        engine.register_raw_fn(op, [tid_pol(), tid_pol()], forward(state, op, true));
        engine.register_raw_fn(op, [tid_grp(), tid_grp()], forward(state, op, true));
        engine.register_raw_fn(op, [tid_rep(), tid_rep()], forward(state, op, true));
        for t in [TypeId::of::<SuperAlgebra>(), TypeId::of::<QueerAlgebra>(), TypeId::of::<CartanAlgebra>(), TypeId::of::<SuperRep>()] {
            engine.register_raw_fn(op, [t, t], forward(state, op, true));
        }
    }
}

fn register_builtins(engine: &mut Engine, state: &Shared) {
    let reg = Registry::standard();
    for name in reg.names() {
        if !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
            continue; // operators are registered separately
        }
        let mut arities: Vec<usize> = Vec::new();
        for b in reg.overloads(name) {
            arities.push(b.params.len());
            if b.default_group {
                arities.push(b.params.len() - 1);
            }
        }
        arities.sort_unstable();
        arities.dedup();
        for n in arities {
            engine.register_raw_fn(rhai_name(name), vec![TypeId::of::<Dynamic>(); n], forward(state, name, false));
        }
    }
}

/// Is `name` written like a group (`E8`, `A2B3T1`, `T2`)?
fn looks_like_group(name: &str) -> bool {
    let b = name.as_bytes();
    if b.is_empty() || !b[0].is_ascii_uppercase() {
        return false;
    }
    let mut i = 0;
    while i < b.len() {
        if !matches!(b[i], b'A'..=b'G' | b'T') {
            return false;
        }
        i += 1;
        let start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == start {
            return false;
        }
    }
    true
}

/// Documentation of a function as Rhai users see it.
#[derive(Clone, Debug)]
pub struct FunctionDoc {
    /// Rhai name.
    pub name: String,
    /// Category.
    pub category: &'static str,
    /// Signatures with Rhai type names; an optional group is shown as
    /// `[Group]`.
    pub signature: String,
    /// Description.
    pub doc: &'static str,
}

fn rhai_type(t: Type) -> &'static str {
    match t {
        Type::Int => "int",
        Type::Vec => "vector",
        Type::Mat => "matrix",
        Type::Pol => "Poly",
        Type::Grp => "Group",
        Type::Tex => "string",
        Type::Rep => "Rep",
        Type::Sup => "Superalgebra",
        Type::Queer => "QueerSuperalgebra",
        Type::Cartan => "CartanSuperalgebra",
        Type::SRep => "SuperRep",
        Type::Void => "()",
    }
}

/// Documentation of every named LiE function (operators excluded).
pub fn function_docs() -> Vec<FunctionDoc> {
    let reg = Registry::standard();
    let mut docs = Vec::new();
    for b in reg.builtins() {
        if !b.name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
            continue;
        }
        let n = b.params.len();
        let params: Vec<String> = b
            .params
            .iter()
            .enumerate()
            .map(|(i, &t)| if b.default_group && i == n - 1 { "[Group]".to_string() } else { rhai_type(t).to_string() })
            .collect();
        let result = if b.result == Type::Void { String::new() } else { format!(" -> {}", rhai_type(b.result)) };
        docs.push(FunctionDoc {
            name: rhai_name(b.name).to_string(),
            category: b.category,
            signature: format!("{}({}){result}", rhai_name(b.name), params.join(", ")),
            doc: b.doc,
        });
    }
    for &(name, signature, doc) in plot::DOCS {
        docs.push(FunctionDoc { name: name.to_string(), category: "Plots", signature: signature.to_string(), doc });
    }
    docs
}

/// Help text for a function name, or a summary of all names.
pub fn help(name: &str) -> String {
    let docs = function_docs();
    if name.is_empty() {
        let mut names: Vec<String> = docs.iter().map(|d| d.name.clone()).collect();
        names.sort_unstable_by_key(|n| n.to_lowercase());
        names.dedup();
        return format!("LiE functions (use help(\"name\") for details):\n{}", names.join(", "));
    }
    let lines: Vec<String> = docs.iter().filter(|d| d.name == name).map(|d| format!("{}\n    {}", d.signature, d.doc)).collect();
    if lines.is_empty() { format!("No LiE function named {name}.") } else { lines.join("\n") }
}

/// The result of evaluating some source.
#[derive(Clone, Debug)]
pub struct Evaluation {
    /// Lines written with `print` and `debug`.
    pub output: Vec<String>,
    /// The value of the last expression, or the error.
    pub result: Result<Dynamic, String>,
}

impl Evaluation {
    /// The result formatted for display (`None` for `()` or an error).
    pub fn display(&self) -> Option<String> {
        match &self.result {
            Ok(d) if d.is_unit() => None,
            Ok(d) => Some(display(d)),
            Err(_) => None,
        }
    }

    /// The result as a LiE value, if it is one (booleans are not).
    pub fn value(&self) -> Option<Value> {
        self.result.as_ref().ok().filter(|d| !d.is_bool()).and_then(|d| to_value(d).ok())
    }
}

/// A Rhai engine with LiE, and a persistent session (variables, functions,
/// default group).
pub struct LieEngine {
    engine: Engine,
    scope: Scope<'static>,
    functions: AST,
    state: Shared,
}

impl Default for LieEngine {
    fn default() -> Self {
        Self::new()
    }
}

impl LieEngine {
    /// A fresh session.
    #[allow(deprecated)] // `on_var` is marked volatile, not deprecated
    pub fn new() -> LieEngine {
        let state: Shared = Rc::new(RefCell::new(State::default()));
        let mut engine = Engine::new();
        engine.set_max_expr_depths(256, 256);
        // Fast operators (on by default) evaluate built-in operators such as
        // array `+` (concatenation) before looking at registered overloads;
        // LiE needs its own meaning for them.
        engine.set_fast_operators(false);
        // The optimizer folds constant expressions with Rhai's built-in
        // semantics (e.g. array formatting); keep evaluation uniform.
        engine.set_optimization_level(rhai::OptimizationLevel::None);
        register_types(&mut engine);
        register_operators(&mut engine, &state);
        register_builtins(&mut engine, &state);
        plot::register(&mut engine);
        engine.register_fn("help", || help(""));
        engine.register_fn("help", |name: &str| help(name));
        engine.on_var(|name, _index, ctx| {
            if !looks_like_group(name) || ctx.scope().contains(name) {
                return Ok(None);
            }
            match name.parse::<Group>() {
                Ok(g) => Ok(Some(Dynamic::from(g))),
                Err(e) => Err(runtime_error(format!("{e} (non-existent Lie group)"), Position::NONE)),
            }
        });
        let out = state.clone();
        engine.on_print(move |s| out.borrow_mut().output.push(s.to_string()));
        let out = state.clone();
        engine.on_debug(move |s, _src, _pos| out.borrow_mut().output.push(s.to_string()));
        LieEngine { engine, scope: Scope::new(), functions: AST::empty(), state }
    }

    /// The underlying Rhai engine (to register more functions).
    pub fn engine_mut(&mut self) -> &mut Engine {
        &mut self.engine
    }

    /// The default group, if set.
    pub fn default_group(&self) -> Option<Group> {
        self.state.borrow().session.default_group.clone()
    }

    /// Set or clear the default group.
    pub fn set_default_group(&mut self, g: Option<Group>) {
        self.state.borrow_mut().session.default_group = g;
    }

    /// Names of the variables defined in the session.
    pub fn variables(&self) -> Vec<String> {
        self.scope.iter().map(|(n, _, _)| n.to_string()).collect()
    }

    /// Evaluate source code in the session: variables declared with `let`
    /// and functions defined with `fn` remain available afterwards.
    pub fn eval(&mut self, src: &str) -> Evaluation {
        self.state.borrow_mut().output.clear();
        let result = self.run(src);
        let output = std::mem::take(&mut self.state.borrow_mut().output);
        Evaluation { output, result }
    }

    fn run(&mut self, src: &str) -> Result<Dynamic, String> {
        let ast = self.engine.compile_with_scope(&self.scope, src).map_err(|e| e.to_string())?;
        let full = self.functions.merge(&ast);
        let r = self.engine.eval_ast_with_scope::<Dynamic>(&mut self.scope, &full).map_err(|e| clean_error(&e));
        self.functions = full.clone_functions_only();
        r
    }
}

/// Rhai error messages, without the noise of nested function-call frames.
fn clean_error(e: &EvalAltResult) -> String {
    match e {
        EvalAltResult::ErrorInFunctionCall(_, _, inner, _) => clean_error(inner),
        EvalAltResult::ErrorRuntime(msg, pos) => {
            let m = msg.clone().into_string().unwrap_or_else(|_| msg.to_string());
            if pos.is_none() { m } else { format!("{m} ({pos})") }
        }
        other => other.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(lie: &mut LieEngine, src: &str) -> String {
        let r = lie.eval(src);
        match &r.result {
            Ok(_) => r.display().unwrap_or_default(),
            Err(e) => format!("ERROR: {e}"),
        }
    }

    #[test]
    fn representation_matrices() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "let V = rep_matrices([1,1], A2); V"), "Representation [1,1] of A2, dimension 8");
        assert_eq!(ev(&mut l, "dim(V)"), "8");
        assert_eq!(ev(&mut l, "V.dim()"), "8");
        assert_eq!(ev(&mut l, "V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1)"), "true");
        assert_eq!(ev(&mut l, "e(V,1) * e(V,2) - e(V,2) * e(V,1) == root_matrix(V, [1,1]) || e(V,1) * e(V,2) - e(V,2) * e(V,1) == -root_matrix(V, [1,1])"), "true");
        assert_eq!(ev(&mut l, "n_rows(weights(V))"), "8");
        assert_eq!(ev(&mut l, "weights(V)[0]"), "[1,1]");
        assert_eq!(ev(&mut l, "highest_weight(V)"), "[1,1]");
        assert!(ev(&mut l, "basis(V)").starts_with("v0  [1,1]  highest weight vector\nv1"));
        assert!(!ev(&mut l, "checks(V)").contains("FAIL"));
        assert_eq!(ev(&mut l, "n_cols(entries(V, \"e1\"))"), "3");
        assert_eq!(ev(&mut l, "n_rows(entries(V, \"h1\")) == n_rows(entries(V, [0,-1]))"), "false");
        assert!(ev(&mut l, "show_matrices(rep_matrices([1], A1))").starts_with("e1 =\n[[0,1]\n,[0,0]\n]"));
        assert!(ev(&mut l, "e(V, 3)").contains("out of range"));
        assert!(ev(&mut l, "entries(V, \"x1\")").contains("Unknown generator"));
        assert!(ev(&mut l, "rep_matrices([1,1,1,1], F4)").contains("the limit is"));
        assert!(ev(&mut l, "rep_matrices([-1,0], A2)").contains("not dominant"));
        assert_eq!(ev(&mut l, "rep_matrices([1,1], A2) == V"), "true");
        assert_eq!(ev(&mut l, "setdefault(G2); dim(rep_matrices([1,0]))"), "7");
    }

    #[test]
    fn superalgebras() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "let s = sl(2,1); s"), "sl(2|1)");
        assert_eq!(ev(&mut l, "`${s} ${even_part(s)} ${dim(s)} ${sdim(s)}`"), "sl(2|1) A1T1 8 0");
        assert_eq!(ev(&mut l, "s == superalgebra(\"A(1,0)\")"), "true");
        assert_eq!(ev(&mut l, "osp(3,2) != s"), "true");
        assert_eq!(ev(&mut l, "Cartan(superalgebra(\"D(2,1;2/3)\"))"), "[[0,-1,-1]\n,[3, 2, 0]\n,[2, 0, 2]\n]");
        assert_eq!(ev(&mut l, "simple_systems(s)"), "O α1, X α2\nX α1+α2, X -α2");
        assert_eq!(ev(&mut l, "kac_labels([1,1], osp(3,2))"), "[3/2,1]");
        assert_eq!(ev(&mut l, "from_kac_labels(\"[3/2, 1]\", osp(3,2))"), "[1,1]");
        assert_eq!(ev(&mut l, "let v = from_kac_labels([1,0], s); v"), "[1,1]");
        assert_eq!(ev(&mut l, "`${dim(v,s)} ${sdim(v,s)} ${is_typical(v,s)} ${atypicality(v,s)} ${atypical_roots(v,s)}`"), "3 1 0 1 [[0,1]\n]");
        assert_eq!(ev(&mut l, "branch(adjoint(superalgebra(\"F(4)\")).expon(0), superalgebra(\"F(4)\"), 1)"), "1X[1,0,0,1]");
        assert_eq!(ev(&mut l, "let t = tensor([1], [2], osp(1,2)); t"), "1X[1] +1X[2] +1X[3]");
        assert_eq!(ev(&mut l, "splits(t, osp(1,2))"), "1");
        assert_eq!(ev(&mut l, "dim(tensor(adjoint(s), adjoint(s), s), s)"), "64");
        assert_eq!(ev(&mut l, "sym_tensor(2, [0,1], osp(3,2)) == adjoint(osp(3,2))"), "true");
        assert_eq!(ev(&mut l, "let p = sym_tensor(2, v, s) + alt_tensor(2, v, s); p == tensor(v, v, s)"), "true");
        assert_eq!(ev(&mut l, "plethysm([1,1], v, s) == alt_tensor(2, v, s) && dim(plethysm([2,1], v, s), s) == 8"), "true");
        assert_eq!(ev(&mut l, "dim(sym_tensor(3, adjoint(s), s), s)"), "88");
        assert!(ev(&mut l, "sym_tensor(-1, v, s)").contains("negative"));
        assert_eq!(ev(&mut l, "branch([1,0,1], sl(2,1), sl(2,2))"), "1X[0,0] +1X[1,1]");
        assert_eq!(ev(&mut l, "branch([0,0,1], osp(3,2), osp(5,2)) == branch([0,0,1], osp(3,2), res_mat(osp(3,2), osp(5,2)), osp(5,2))"), "true");
        assert_eq!(ev(&mut l, "branch_roots([0,1], osp(1,2), [[1,1]], osp(3,2)) == branch([0,1], osp(1,2), osp(3,2))"), "true");
        assert_eq!(ev(&mut l, "embeddings(superalgebra(\"D(2,1;3)\"), superalgebra(\"G(3)\"))"), "[[1,1,0],[0,2,1],[0,0,1]]  adjoint -> 1X[1,2,0] +1X[2,0,0]");
        assert!(ev(&mut l, "branch([1,1], osp(3,2), s)").contains("no standard embedding"));
        assert_eq!(ev(&mut l, "let V = rep_matrices(v, s); V"), "Representation [1,1] of sl(2|1), dimension 2|1");
        assert_eq!(ev(&mut l, "V.e(2) * V.f(2) + V.f(2) * V.e(2) == V.h(2)"), "true");
        assert_eq!(ev(&mut l, "V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1)"), "true");
        assert_eq!(ev(&mut l, "parities(V)"), "[0,0,1]");
        assert_eq!(ev(&mut l, "`${dim(V)} ${sdim(V)} ${highest_weight(V)}`"), "3 1 [1,1]");
        assert_eq!(ev(&mut l, "weights(V)[2]"), "[0,2]");
        assert_eq!(ev(&mut l, "let R = root_matrix(V, [1,1]); let B = e(V,1) * e(V,2) - e(V,2) * e(V,1); R == B || R == -B"), "true");
        assert_eq!(ev(&mut l, "n_rows(entries(V, [1,1]))"), "1");
        assert!(ev(&mut l, "basis(V)").starts_with("v0  even  [1,1]  highest weight vector\nv1  even"));
        assert!(!ev(&mut l, "checks(V)").contains("FAIL") && ev(&mut l, "checks(V)").contains("Casimir"));
        assert!(ev(&mut l, "show_matrices(V)").starts_with("e1 =\n[["));
        assert!(ev(&mut l, "rep_matrices(v, s) == V").contains("true"));
        // Even vectors and the sign on odd ones: e_2 acts on V⊗V.
        assert_eq!(ev(&mut l, "let C = clebsch_gordan(V, V, [2,2]); let U = rep_matrices([2,2], s); `${n_rows(C)} ${n_cols(C)}`"), "9 5");
        assert_eq!(ev(&mut l, "let one = id(3); let sg = [[1,0,0],[0,1,0],[0,0,-1]]; (kron(V.e(2), one) + kron(sg, V.e(2))) * C == C * U.e(2)"), "true");
        assert_eq!(ev(&mut l, "highest_weight_vectors(V, V, [0,2])"), "[[0,-1,0,1,0,0,0,0,0]\n]");
        assert!(ev(&mut l, "clebsch_gordan(V, V, [1,1])").contains("not a subrepresentation"));
        assert!(ev(&mut l, "V.e(3)").contains("out of range"));
        assert!(ev(&mut l, "dim([1,0,0,0], superalgebra(\"F(4)\"))").contains("not the highest weight"));
        assert!(ev(&mut l, "superalgebra(\"sl(2,1)\")").contains("Unknown superalgebra"));
        assert!(ev(&mut l, "from_kac_labels(\"[x]\", s)").contains("Cannot read"));
        assert!(ev(&mut l, "osp(3,3)").contains("must be even"));
        let r = ev(&mut l, "let s3 = superalgebra(\"sl(2|1)\", 3); kac_labels(from_kac_labels(\"[1,1/3]\", s3), s3)");
        assert_eq!(r, "[1,1/3]");
    }

    #[test]
    fn cartan_type_superalgebra() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "let s = W(3); `${s} ${degree_zero(s)} ${dim(s)} ${sdim(s)}`"), "W(3) A2T1 24 0");
        assert_eq!(ev(&mut l, "`${S(4)} ${S_tilde(4)} ${H(6)} ${dim(S(4))} ${sdim(H(6))} ${degree_zero(H(6))}`"), "S(4) S~(4) H(6) 49 -2 D3");
        assert_eq!(ev(&mut l, "s == W(3) && s != W(2) && S(4) != S_tilde(4)"), "true");
        assert_eq!(ev(&mut l, "let v = from_part([1,1,1], s); v"), "[0,0,3]");
        // Functions modulo constants, dual to the volume forms with integral 0.
        assert_eq!(ev(&mut l, "`${dim(v,s)} ${sdim(v,s)} ${is_typical(v,s)} ${to_part(contragr(v,s),s)}`"), "7 1 0 [0,0,-1]");
        assert_eq!(ev(&mut l, "to_part(kac_factors(v, s), s)"), "1X[0,0,0] +1X[1,1,1]");
        assert_eq!(ev(&mut l, "to_part(branch(v, s, 2), s)"), "1X[1,0,0]");
        assert_eq!(ev(&mut l, "to_part(adjoint(s), s)"), "1X[1,1,0]");
        assert_eq!(ev(&mut l, "dim(tensor(v, v, s), s)"), "49");
        assert_eq!(ev(&mut l, "sym_tensor(2, v, s) + alt_tensor(2, v, s) == tensor(v, v, s) && plethysm([2], v, s) == sym_tensor(2, v, s)"), "true");
        assert_eq!(ev(&mut l, "`${dim([0,0,1], S(4))} ${dim([0,0,1], S_tilde(4))} ${dim([1,0], H(5))}`"), "14 15 30");
        assert!(ev(&mut l, "H(4)").contains("sl(2|2)"));
        assert!(ev(&mut l, "S_tilde(5)").contains("even n"));
        assert!(ev(&mut l, "dim([0,0,1], s)").contains("integral weight"));
        assert!(ev(&mut l, "from_part([1], S(4))").contains("W(n) only"));
        assert_eq!(ev(&mut l, "let S = 5; S + 1"), "6");
    }

    #[test]
    fn queer_superalgebra() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "let s = q(3); `${s} ${even_part(s)} ${dim(s)} ${sdim(s)} ${Lie_rank(s)}`"), "q(3) A2T1 18 0 3");
        assert_eq!(ev(&mut l, "s == q(3) && s != q(2)"), "true");
        assert_eq!(ev(&mut l, "to_part(branch(from_part([2], s), q(2), s), q(2))"), "2X[0,0] +2X[1,0] +1X[2,0]");
        assert_eq!(ev(&mut l, "to_part(branch([1,0,0,0,1], s, sl(3,3)), s)"), "1X[1,0,0]");
        assert_eq!(ev(&mut l, "to_part(sym_tensor(4, from_part([1], s), s), s)"), "1X[4,0,0]");
        assert_eq!(ev(&mut l, "to_part(plethysm([2,1], from_part([1], s), s), s)"), "2X[2,1,0] +1X[3,0,0]");
        assert_eq!(ev(&mut l, "let v = from_part([2,1], s); v"), "[1,1,3]");
        assert_eq!(ev(&mut l, "to_part(v, s)"), "[2,1,0]");
        assert_eq!(ev(&mut l, "`${dim(v,s)} ${sdim(v,s)} ${is_typical(v,s)} ${is_type_q(v,s)} ${is_finite_dim(v,s)}`"), "16 0 1 0 1");
        assert_eq!(ev(&mut l, "branch(v, s)"), "2X[1,1,3]");
        assert_eq!(ev(&mut l, "to_part(tensor(from_part([1],s), from_part([2],s), s), s)"), "2X[2,1,0] +2X[3,0,0]");
        assert_eq!(ev(&mut l, "from_part(to_part(adjoint(s), s), s) == adjoint(s)"), "true");
        assert_eq!(ev(&mut l, "dim(adjoint(s), s)"), "18");
        assert_eq!(ev(&mut l, "dim(from_part([2,0,-2], s), s)"), "110");
        assert_eq!(ev(&mut l, "let w = from_part([0,0,-2], s); dim(tensor(from_part([2], s), w, s), s)"), "324");
        assert!(ev(&mut l, "dim(from_part([1,1], s), s)").contains("only 0 may be repeated"));
        assert!(ev(&mut l, "q(0)").contains("1 <= n"));
        // LiE's own versions are untouched, and q can still be a variable.
        assert_eq!(ev(&mut l, "from_part([2,1,0])"), "[1,1]");
        assert_eq!(ev(&mut l, "let q = 5; q + 1"), "6");
    }

    #[test]
    fn clebsch_gordan() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "kron([[1,2],[0,-1]], [[0,3,1]])"), "[[0,3,1,0, 6, 2]\n,[0,0,0,0,-3,-1]\n]");
        assert_eq!(ev(&mut l, "kernel([[1,2,-1],[2,4,-2]])"), "[[-2,1,0]\n,[ 1,0,1]\n]");
        assert_eq!(ev(&mut l, "n_rows(kernel([[1,0],[0,1]]))"), "0");
        // 3 ⊗ 3̄ = 8 + 1 for SU(3): the embedding of the octet commutes with the generators.
        let script = "let V = rep_matrices([1,0], A2); let W = rep_matrices([0,1], A2); let N = rep_matrices([1,1], A2);
            let P = clebsch_gordan(V, W, [1,1]);
            let ok = true;
            for i in 1..=2 {
                let E = kron(e(V,i), id(3)) + kron(id(3), e(W,i));
                let F = kron(f(V,i), id(3)) + kron(id(3), f(W,i));
                ok = ok && E * P == P * e(N,i) && F * P == P * f(N,i);
            }
            ok";
        assert_eq!(ev(&mut l, script), "true");
        assert_eq!(ev(&mut l, "n_rows(highest_weight_vectors(V, W, [0,0]))"), "1");
        // 8 ⊗ 8 contains the octet twice.
        assert!(ev(&mut l, "clebsch_gordan(N, N, [1,1])").contains("occurs 2 times"));
        assert_eq!(ev(&mut l, "n_cols(clebsch_gordan(N, N, [1,1], 2))"), "8");
        assert!(ev(&mut l, "clebsch_gordan(V, W, [2,2])").contains("does not occur"));
        // SU(2) in the physics normalisation.
        assert_eq!(ev(&mut l, "cg_su2(1,1, 1,-1, 0,0)"), "√(1/2)");
        assert_eq!(ev(&mut l, "cg_su2(1,-1, 1,1, 0,0)"), "-√(1/2)");
        assert_eq!(ev(&mut l, "cg_su2_value(1,-1, 2,0, 1,-1)"), "[-1,1,3]");
        assert!(ev(&mut l, "cg_su2_table(1, 2)").contains("|3/2, 1/2⟩ = √(2/3) |1/2, 1/2⟩|1, 0⟩ + √(1/3) |1/2, -1/2⟩|1, 1⟩"));
    }

    #[test]
    fn basics() {
        let mut l = LieEngine::new();
        assert_eq!(ev(&mut l, "dim([1,0,0,0,0,0,0,0], E8)"), "3875");
        assert_eq!(ev(&mut l, "[1,2] + [3,4]"), "[4,6]");
        assert_eq!(ev(&mut l, "[[1,2],[3,4]] * [[0,1],[1,0]]"), "[[2,1]\n,[4,3]\n]");
        assert_eq!(ev(&mut l, "[1,2] ^ [3]"), "[1,2,3]");
        assert_eq!(ev(&mut l, "let v = [1,0]; v += [0,1]; v"), "[1,1]");
        assert_eq!(ev(&mut l, "3 * X([1,0]) - X([0,1])"), "-1X[0,1] + 3X[1,0]");
        assert_eq!(ev(&mut l, "W_order(E8) * W_order(E8)"), "485432135516160000");
        assert_eq!(ev(&mut l, "W_order(E8) ** 3"), "338214937605319950336000000");
        assert_eq!(ev(&mut l, "big(2) ** 100"), "1267650600228229401496703205376");
        assert_eq!(ev(&mut l, "2 ** 100"), "1267650600228229401496703205376");
        assert_eq!(ev(&mut l, "9223372036854775807 + 1 - 1"), "9223372036854775807");
        assert_eq!(ev(&mut l, "-7 % 3"), "2");
        assert_eq!(ev(&mut l, "let s = 0; for i in 1..=10 { s += i } s"), "55");
        assert_eq!(ev(&mut l, "A2 * B3 * T1"), "A2B3T1");
        assert_eq!(ev(&mut l, "W_order(E8) > 1000"), "true");
        assert_eq!(ev(&mut l, "X([1,0]) | [1,0]"), "1");
        assert_eq!(ev(&mut l, "zero(2,2)"), "[[0,0]\n,[0,0]\n]");
        assert_eq!(ev(&mut l, "sorted([3,1,2])"), "[3,2,1]");
        assert_eq!(ev(&mut l, "let a = [3,1,2]; a.sort(); a"), "[1,2,3]");
    }

    #[test]
    fn session_state() {
        let mut l = LieEngine::new();
        assert!(ev(&mut l, "dim([1,0])").contains("Defaultgroup"));
        ev(&mut l, "setdefault(A2)");
        assert_eq!(ev(&mut l, "dim([1,1])"), "8");
        ev(&mut l, "let x = 5; fn sq(n) { n * n }");
        assert_eq!(ev(&mut l, "sq(x)"), "25");
        assert_eq!(ev(&mut l, "let E8 = 3; E8 + 1"), "4");
        assert!(ev(&mut l, "D2").starts_with("ERROR"));
        assert!(ev(&mut l, "dim(\"x\", A2)").contains("Valid argument types"));
        let r = l.eval("print(\"hello\"); print(X([1]))");
        assert_eq!(r.output, vec!["hello", "1X[1]"]);
        let r = l.eval("print([1,2]); print(`v=${[3,4]}`); print([\"a\", 1])");
        assert_eq!(r.output, vec!["[1,2]", "v=[3,4]", "[\"a\", 1]"]);
    }
}
