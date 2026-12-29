//! Golden tests through Rhai: every case of `tests/*.golden` is
//! rendered as Rhai source (operators as Rhai operators, values as Rhai
//! literals, groups as group literals) and evaluated by [`LieEngine`]. The
//! result must equal what the C LiE printed (or be an error if LiE failed).

use elie::Integer;
use elie_builtins::literal::{parse_call, parse_value};
use elie_builtins::Value;
use elie_rhai::{rhai_name, to_value, LieEngine};
use std::path::Path;

fn golden_cases() -> Vec<(String, String, String)> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests");
    let mut files: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "golden"))
        .collect();
    assert!(!files.is_empty(), "no golden files in {}", dir.display());
    files.sort();
    let mut cases = Vec::new();
    for f in files {
        let text = std::fs::read_to_string(&f).unwrap();
        let file = f.file_name().unwrap().to_string_lossy().to_string();
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix(">>> ") {
                cases.push((file.clone(), rest.split(";;").next().unwrap().trim().to_string(), String::new()));
            } else if let Some(c) = cases.last_mut() {
                c.2.push_str(line);
                c.2.push('\n');
            }
        }
    }
    cases
}

/// A value as Rhai source.
fn src(v: &Value) -> String {
    match v {
        Value::Int(i) => match i.to_i64() {
            Some(x) => format!("({x})"),
            None => format!("big(\"{i}\")"),
        },
        Value::Vec(v) => format!("{v:?}").replace(' ', ""),
        Value::Mat(m) => {
            let rows: Vec<String> = m.iter_rows().map(|r| format!("{r:?}").replace(' ', "")).collect();
            format!("[{}]", rows.join(","))
        }
        Value::Pol(p) if p.is_zero() => format!("poly_null({})", p.nvars()),
        Value::Pol(p) => {
            let terms: Vec<String> = p.terms().map(|(e, c)| format!("X({}, {})", src(&Value::Int(c.clone())), src(&Value::Vec(e.to_vec())))).collect();
            format!("({})", terms.join(" + "))
        }
        Value::Grp(g) => g.to_string(),
        Value::Tex(t) => format!("{t:?}"),
        Value::Rep(r) => format!("rep_matrices({}, {})", src(&Value::Vec(r.highest_weight().to_vec())), r.group()),
        Value::Queer(q) => q.to_string(),
        Value::Cartan(c) => c.to_string().replace("S~", "S_tilde"),
        Value::Sup(s) => format!("superalgebra(\"{s}\")"),
        Value::SRep(m) => format!("rep_matrices({}, superalgebra(\"{}\"))", src(&Value::Vec(m.highest_weight().to_vec())), m.algebra()),
        Value::Void => "()".into(),
    }
}

/// The case as a Rhai expression.
fn rhai_source(name: &str, mut args: Vec<Value>) -> String {
    let binop = |op: &str, a: &[Value]| format!("{} {op} {}", src(&a[0]), src(&a[1]));
    match name {
        "add" | "vadd" | "madd" | "padd" => binop("+", &args),
        "sub" | "vsub" | "msub" | "psub" => binop("-", &args),
        "mul" | "mmul" | "mvmul" | "vmmul" | "pmul" | "inner" | "vscale" | "pscale" | "pexpmul" | "pmatmul" => binop("*", &args),
        "div" | "vdiv" | "mdiv" | "pdiv" | "pdivv" => binop("/", &args),
        "mod" | "vmod" | "mmod" | "pmod" | "pmodv" => binop("%", &args),
        "pow" | "mpow" | "ppow" => binop("**", &args),
        "mappend" | "pdisj" => binop("^", &args),
        "coef_of" => binop("|", &args),
        _ => {
            if name == "res_mat" && args.len() == 3
                && let Value::Int(k) = &args[1] {
                    args[1] = Value::Int(k - Integer::ONE);
                }
            let a: Vec<String> = args.iter().map(src).collect();
            format!("{}({})", rhai_name(name), a.join(", "))
        }
    }
}

fn same(expected: &Value, got: &Value) -> bool {
    match (expected, got) {
        (Value::Vec(e), Value::Mat(g)) => e.is_empty() && g.is_empty(),
        (Value::Mat(e), Value::Vec(g)) => e.is_empty() && g.is_empty(),
        (Value::Mat(e), Value::Mat(g)) => e == g || (e.is_empty() && g.is_empty()),
        _ => expected == got,
    }
}

#[test]
fn golden_through_rhai() {
    let mut failures = Vec::new();
    let cases = golden_cases();
    for (file, call, output) in &cases {
        let (name, args) = parse_call(call).unwrap();
        let code = rhai_source(&name, args);
        let mut engine = LieEngine::new();
        let r = engine.eval(&code);
        let got = r.result.as_ref().map_err(|e| e.clone()).and_then(to_value);
        match (parse_value(output.trim_end()), got) {
            (Ok(exp), Ok(g)) if same(&exp, &g) => {}
            (Ok(exp), Ok(g)) => failures.push(format!("{file}: {code}\n   LiE:  {exp:?}\n   Rhai: {g:?}")),
            (Ok(exp), Err(e)) => failures.push(format!("{file}: {code}\n   LiE:  {exp:?}\n   Rhai error: {e}")),
            (Err(_), Err(_)) => {}
            (Err(_), Ok(g)) => failures.push(format!("{file}: {code}\n   LiE error: {}\n   Rhai: {g:?}", output.trim())),
        }
    }
    assert!(failures.is_empty(), "{} of {} cases failed:\n{}", failures.len(), cases.len(), failures.join("\n"));
    eprintln!("{} golden cases passed through Rhai", cases.len());
}
