//! # elie-wasm
//!
//! WebAssembly bindings for running LiE (through Rhai) in a browser.
//! Results are returned as JSON strings, so the page can render LiE values
//! (matrices, polynomials, groups) richly; see `web/` for the front end.

mod examples;
mod json;

use elie::representation::Representation;
use elie_builtins::{named_generator, print, Value};
use json::Json;
use std::sync::Arc;
use elie_rhai::plot::{Color, Item, Style};
use elie_rhai::{display, to_value, LieEngine, Plot};
use wasm_bindgen::prelude::*;

pub use examples::EXAMPLES;

/// A LiE session: variables, functions and the default group persist
/// between evaluations.
#[wasm_bindgen]
pub struct Session {
    engine: LieEngine,
    /// Recently displayed representations, so that the page can ask for
    /// their matrices one at a time (`rep_generator`).
    reps: Vec<(u32, Arc<Representation>)>,
    next_rep: u32,
}

/// How many displayed representations the session keeps.
const KEPT_REPS: usize = 12;

impl Default for Session {
    fn default() -> Self {
        Self::new()
    }
}

/// JSON description of a representation: everything but the matrices,
/// which are fetched with [`Session::rep_generator`].
fn rep_json(id: u32, r: &Representation) -> Json {
    let g = r.group();
    let spaces = r
        .weight_spaces()
        .iter()
        .map(|s| {
            Json::obj([
                ("w", Json::ints(&s.weight)),
                ("offset", Json::Num(s.offset as i64)),
                ("dim", Json::Num(s.dim as i64)),
                ("depth", Json::Num(s.depth as i64)),
            ])
        })
        .collect();
    // [generator (1-based), power, from] or null.
    let provenance = (0..r.dim())
        .map(|v| match r.provenance(v) {
            Some(p) => Json::Arr(vec![Json::Num(p.generator as i64 + 1), Json::Num(p.power as i64), Json::Num(p.from as i64)]),
            None => Json::Null,
        })
        .collect();
    let checks = r.checks().iter().map(|c| Json::obj([("name", Json::str(&c.name)), ("passed", Json::Bool(c.passed))])).collect();
    Json::obj([
        ("kind", Json::str("rep")),
        ("id", Json::Num(id as i64)),
        ("group", Json::str(g.to_string())),
        ("components", components_json(g)),
        ("torus", Json::Num(g.toral_dim() as i64)),
        ("ss_rank", Json::Num(g.ss_rank() as i64)),
        ("rank", Json::Num(g.rank() as i64)),
        ("highest_weight", Json::ints(r.highest_weight())),
        ("dim", Json::Num(r.dim() as i64)),
        ("spaces", Json::Arr(spaces)),
        ("provenance", Json::Arr(provenance)),
        ("checks", Json::Arr(checks)),
    ])
}

fn style_json(s: &Style) -> Vec<(&'static str, Json)> {
    let mut f = vec![(
        "color",
        match &s.color {
            Color::Default => Json::Null,
            Color::Slot(k) => Json::Num(*k as i64),
            Color::Css(c) => Json::str(c),
        },
    )];
    let opt = |x: Option<f64>| x.map_or(Json::Null, Json::Float);
    f.push(("size", opt(s.size)));
    f.push(("width", opt(s.width)));
    f.push(("opacity", opt(s.opacity)));
    f.push(("dashed", Json::Bool(s.dashed)));
    f.push(("fill", Json::Bool(s.fill)));
    f.push(("name", s.name.as_ref().map_or(Json::Null, Json::str)));
    f
}

/// JSON description of a plot: items with flat coordinate arrays.
fn plot_json(p: &Plot) -> Json {
    let strings = |v: &[Option<String>]| -> Json {
        if v.iter().all(Option::is_none) { Json::Null } else { Json::Arr(v.iter().map(|x| x.as_ref().map_or(Json::Null, Json::str)).collect()) }
    };
    let items = p
        .items
        .iter()
        .map(|item| {
            let mut f: Vec<(&'static str, Json)> = Vec::new();
            match item {
                Item::Points { xy, labels, hovers, style } => {
                    f.push(("type", Json::str("points")));
                    f.push(("xy", Json::Arr(xy.iter().flat_map(|&(x, y)| [Json::Float(x), Json::Float(y)]).collect())));
                    f.push(("labels", strings(labels)));
                    f.push(("hovers", strings(hovers)));
                    f.extend(style_json(style));
                }
                Item::Segments { s, arrows, style } => {
                    f.push(("type", Json::str("segments")));
                    f.push(("s", Json::Arr(s.iter().flat_map(|q| q.map(Json::Float)).collect())));
                    f.push(("arrows", Json::Bool(*arrows)));
                    f.extend(style_json(style));
                }
                Item::Circle { x, y, r, style } => {
                    f.push(("type", Json::str("circle")));
                    f.extend([("x", Json::Float(*x)), ("y", Json::Float(*y)), ("r", Json::Float(*r))]);
                    f.extend(style_json(style));
                }
                Item::Text { x, y, text, style } => {
                    f.push(("type", Json::str("text")));
                    f.extend([("x", Json::Float(*x)), ("y", Json::Float(*y)), ("text", Json::str(text))]);
                    f.extend(style_json(style));
                }
            }
            Json::obj(f)
        })
        .collect();
    Json::obj([
        ("kind", Json::str("plot")),
        ("title", p.title.as_ref().map_or(Json::Null, Json::str)),
        ("axes", Json::Bool(p.axes)),
        ("items", Json::Arr(items)),
    ])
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
        // Handled by `Session::value_json`, which registers it.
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
        Session { engine: LieEngine::new(), reps: Vec::new(), next_rep: 1 }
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
                } else if let Some(p) = d.read_lock::<Plot>() {
                    plot_json(&p)
                } else if d.is_bool() {
                    Json::obj([("kind", Json::str("bool")), ("value", Json::Bool(d.as_bool().unwrap()))])
                } else {
                    match to_value(d) {
                        Ok(Value::Rep(rep)) => {
                            let id = self.next_rep;
                            self.next_rep += 1;
                            let json = rep_json(id, &rep);
                            self.reps.push((id, rep));
                            if self.reps.len() > KEPT_REPS {
                                self.reps.remove(0);
                            }
                            json
                        }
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

    /// One matrix of a displayed representation, by name (`"e1"`, `"f2"`,
    /// `"h1"`, 1-based), as JSON `{"name","n","r":[..],"c":[..],"v":[..]}`
    /// listing the non-zero entries (0-based rows and columns).
    pub fn rep_generator(&self, id: u32, name: &str) -> Result<String, JsError> {
        let rep = &self.reps.iter().find(|(i, _)| *i == id).ok_or_else(|| JsError::new("This representation is no longer available; evaluate it again."))?.1;
        let m = named_generator(rep, name).map_err(|e| JsError::new(&e.to_string()))?;
        let (mut r, mut c, mut v) = (Vec::new(), Vec::new(), Vec::new());
        for (i, j, x) in m.triples() {
            r.push(Json::Num(i as i64));
            c.push(Json::Num(j as i64));
            v.push(Json::Num(x));
        }
        Ok(Json::obj([("name", Json::str(name)), ("n", Json::Num(rep.dim() as i64)), ("r", Json::Arr(r)), ("c", Json::Arr(c)), ("v", Json::Arr(v))]).to_string())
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

/// Example programs, as a JSON array of `{title, category, description, code}`.
#[wasm_bindgen]
pub fn examples() -> String {
    Json::Arr(
        EXAMPLES
            .iter()
            .map(|e| Json::obj([("title", Json::str(e.title)), ("category", Json::str(e.category)), ("description", Json::str(e.description)), ("code", Json::str(e.code))]))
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
    fn representations() {
        let mut s = Session::new();
        let out = s.eval("rep_matrices([1,1], A2)");
        assert!(out.contains("\"kind\":\"rep\"") && out.contains("\"id\":1") && out.contains("\"dim\":8"), "{out}");
        assert!(out.contains("\"provenance\":[null,[2,1,0]") || out.contains("\"provenance\":[null,[1,1,0]"), "{out}");
        assert!(out.contains("\"passed\":true") && !out.contains("\"passed\":false"), "{out}");
        let e1 = s.rep_generator(1, "e1").unwrap();
        assert!(e1.starts_with("{\"name\":\"e1\",\"n\":8,\"r\":["), "{e1}");
        assert!(s.rep_generator(1, "h2").is_ok());
        // Older results are dropped after a while.
        for _ in 0..KEPT_REPS {
            s.eval("rep_matrices([1], A1)");
        }
        assert!(s.reps.iter().all(|(i, _)| *i != 1));
    }

    #[test]
    fn plots() {
        let mut s = Session::new();
        let out = s.eval("let p = plot(\"t\"); p.points([[0,0],[1,0.5]], #{color: 2, labels: [\"a\", \"b\"]}); p.segment(0,0,1/3.0,1); p");
        assert!(out.contains("\"kind\":\"plot\"") && out.contains("\"title\":\"t\""), "{out}");
        assert!(out.contains("\"xy\":[0,0,1,0.5]") && out.contains("\"labels\":[\"a\",\"b\"]"), "{out}");
        assert!(out.contains("\"s\":[0,0,0.333333,1]"), "{out}");
        assert!(out.contains("\"text\":\"Plot \\\"t\\\": 2 points, 1 segment\""), "{out}");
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
