//! # elie-wasm
//!
//! WebAssembly bindings for running LiE (through Rhai) in a browser.
//! Results are returned as JSON strings, so the page can render LiE values
//! (matrices, polynomials, groups) richly; see `web/` for the front end.

mod examples;
mod json;

use json::Json;
use elie_builtins::{print, Value};
use elie_rhai::{display, to_value, LieEngine};
use wasm_bindgen::prelude::*;

pub use examples::EXAMPLES;

/// A LiE session: variables, functions and the default group persist
/// between evaluations.
#[wasm_bindgen]
pub struct Session {
    engine: LieEngine,
}

impl Default for Session {
    fn default() -> Self {
        Self::new()
    }
}

/// JSON description of a value for rich display.
fn value_json(v: &Value) -> Json {
    match v {
        Value::Int(i) => Json::obj([("kind", Json::str("int")), ("value", Json::str(i.to_string()))]),
        Value::Vec(v) => Json::obj([("kind", Json::str("vec")), ("value", Json::ints(v))]),
        Value::Mat(m) => Json::obj([
            ("kind", Json::str("mat")),
            ("rows", Json::Arr(m.iter_rows().map(Json::ints).collect())),
            ("cols", Json::Num(m.cols() as i64)),
        ]),
        Value::Pol(p) => {
            let terms: Vec<Json> = if p.is_zero() {
                Vec::new()
            } else {
                p.terms_in_order(&elie::Order::LexIncr)
                    .into_iter()
                    .map(|(e, c)| Json::obj([("c", Json::str(c.to_string())), ("e", Json::ints(e))]))
                    .collect()
            };
            Json::obj([("kind", Json::str("pol")), ("nvars", Json::Num(p.nvars() as i64)), ("terms", Json::Arr(terms))])
        }
        Value::Grp(g) => Json::obj([
            ("kind", Json::str("grp")),
            ("value", Json::str(g.to_string())),
            ("rank", Json::Num(g.rank() as i64)),
            ("dim", g.dimension().map_or(Json::Null, Json::Num)),
            ("components", components_json(g)),
            ("torus", Json::Num(g.toral_dim() as i64)),
        ]),
        Value::Tex(t) => match diagram_group(t) {
            Some(g) => Json::obj([
                ("kind", Json::str("diagram")),
                ("value", Json::str(t)),
                ("group", Json::str(g.to_string())),
                ("components", components_json(&g)),
                ("torus", Json::Num(g.toral_dim() as i64)),
            ]),
            None => Json::obj([("kind", Json::str("tex")), ("value", Json::str(t))]),
        },
        Value::Rep(r) => Json::obj([("kind", Json::str("tex")), ("value", Json::str(print::format_rep(r)))]),
        Value::Void => Json::Null,
    }
}

/// The simple components of a group as `[{"type":"E","rank":8}, ..]`, for
/// drawing Dynkin diagrams.
fn components_json(g: &elie::Group) -> Json {
    Json::Arr(
        g.components()
            .iter()
            .map(|c| {
                let name = c.to_string();
                Json::obj([("type", Json::str(&name[..1])), ("rank", Json::Num(c.rank() as i64))])
            })
            .collect(),
    )
}

/// If `text` is exactly what `diagram(g)` prints for some group `g`, that
/// group. The page then draws the diagram instead of showing the text.
fn diagram_group(text: &str) -> Option<elie::Group> {
    if !text.starts_with('\n') || text.len() > 4096 {
        return None;
    }
    let mut name = String::new();
    for line in text.lines() {
        let line = line.trim();
        let simple = line.len() >= 2 && matches!(line.as_bytes()[0], b'A'..=b'G') && line[1..].bytes().all(|b| b.is_ascii_digit());
        if simple {
            name.push_str(line);
        } else if let Some(n) = line
            .strip_prefix("With ")
            .or_else(|| line.strip_prefix("A "))
            .and_then(|rest| rest.split('-').next())
            .filter(|n| n.bytes().all(|b| b.is_ascii_digit()))
        {
            name.push('T');
            name.push_str(n);
        }
    }
    if name.is_empty() {
        name.push_str("T0");
    }
    let g = name.parse::<elie::Group>().ok()?;
    (g.diagram() == text).then_some(g)
}

#[wasm_bindgen]
impl Session {
    /// A new session.
    #[wasm_bindgen(constructor)]
    pub fn new() -> Session {
        Session { engine: LieEngine::new() }
    }

    /// Evaluate source code. Returns JSON:
    /// `{"ok":true,"output":[..],"value":{..}|null,"text":".."}` or
    /// `{"ok":false,"output":[..],"error":".."}`.
    pub fn eval(&mut self, source: &str) -> String {
        let r = self.engine.eval(source);
        let output = Json::Arr(r.output.iter().map(Json::str).collect());
        let mut fields = vec![("output", output), ("default_group", self.default_group().map_or(Json::Null, Json::str))];
        match &r.result {
            Ok(d) => {
                fields.push(("ok", Json::Bool(true)));
                let value = if d.is_unit() {
                    Json::Null
                } else if d.is_bool() {
                    Json::obj([("kind", Json::str("bool")), ("value", Json::Bool(d.as_bool().unwrap()))])
                } else {
                    match to_value(d) {
                        Ok(v) => value_json(&v),
                        Err(_) => Json::obj([("kind", Json::str("other")), ("value", Json::str(d.to_string())), ("type", Json::str(d.type_name()))]),
                    }
                };
                fields.push(("value", value));
                fields.push(("text", if d.is_unit() { Json::Null } else { Json::str(display(d)) }));
            }
            Err(e) => {
                fields.push(("ok", Json::Bool(false)));
                fields.push(("error", Json::str(e)));
            }
        }
        Json::obj(fields).to_string()
    }

    /// The default group, if set.
    pub fn default_group(&self) -> Option<String> {
        self.engine.default_group().map(|g| g.to_string())
    }

    /// Set the default group from its name; an empty name clears it.
    pub fn set_default_group(&mut self, name: &str) -> Result<(), JsError> {
        let name = name.trim();
        if name.is_empty() {
            self.engine.set_default_group(None);
            return Ok(());
        }
        let g = name.parse::<elie::Group>().map_err(|e| JsError::new(&e.to_string()))?;
        self.engine.set_default_group(Some(g));
        Ok(())
    }

    /// Names of the variables defined in the session (JSON array).
    pub fn variables(&self) -> String {
        Json::Arr(self.engine.variables().iter().map(Json::str).collect()).to_string()
    }
}

/// Documentation of all LiE functions, as a JSON array of
/// `{name, category, signature, doc}`.
#[wasm_bindgen]
pub fn functions() -> String {
    Json::Arr(
        elie_rhai::function_docs()
            .into_iter()
            .map(|d| {
                Json::obj([
                    ("name", Json::str(d.name)),
                    ("category", Json::str(d.category)),
                    ("signature", Json::str(d.signature)),
                    ("doc", Json::str(d.doc)),
                ])
            })
            .collect(),
    )
    .to_string()
}

/// Example programs, as a JSON array of `{title, description, code}`.
#[wasm_bindgen]
pub fn examples() -> String {
    Json::Arr(
        EXAMPLES
            .iter()
            .map(|e| Json::obj([("title", Json::str(e.title)), ("description", Json::str(e.description)), ("code", Json::str(e.code))]))
            .collect(),
    )
    .to_string()
}

/// LiE's printed form of a value given as JSON is not needed by the page;
/// this formats an expression's result as plain LiE text.
#[wasm_bindgen]
pub fn format_lie(source: &str) -> String {
    let mut s = LieEngine::new();
    let r = s.eval(source);
    match r.value() {
        Some(v) => print::format(&v),
        None => r.display().unwrap_or_default(),
    }
}

/// Version of the library.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn examples_run() {
        for e in EXAMPLES {
            let mut s = Session::new();
            let out = s.eval(e.code);
            assert!(out.contains("\"ok\":true"), "example {:?} failed: {out}", e.title);
        }
    }

    #[test]
    fn json_results() {
        let mut s = Session::new();
        let out = s.eval("tensor([1,0],[0,1],A2)");
        assert!(out.contains("\"kind\":\"pol\""), "{out}");
        assert!(out.contains("\"text\":\"1X[0,0] +1X[1,1]\""), "{out}");
        let out = s.eval("print(\"a\\\"b\"); 1/0");
        assert!(out.contains("\"ok\":false") && out.contains("a\\\"b"), "{out}");
        s.set_default_group("E8").unwrap();
        assert!(s.eval("dim([1,0,0,0,0,0,0,0])").contains("\"3875\""));
        assert!(functions().contains("\"name\":\"tensor\""));
    }

    #[test]
    fn diagrams_are_recognised() {
        let mut s = Session::new();
        for g in ["E8", "D5B2T1", "A1", "G2F4", "T3", "B15", "D14", "C12A3"] {
            let out = s.eval(&format!("diagram({g})"));
            assert!(out.contains("\"kind\":\"diagram\""), "{g}: {out}");
        }
        let out = s.eval("diagram(A2)");
        assert!(out.contains("\"components\":[{\"type\":\"A\",\"rank\":2}]"), "{out}");
        // Text that only looks like a diagram stays text.
        assert!(s.eval("\"\\nE8\\n\"").contains("\"kind\":\"tex\""));
        assert!(s.eval("E8").contains("\"components\":[{\"type\":\"E\",\"rank\":8}]"));
    }
}
