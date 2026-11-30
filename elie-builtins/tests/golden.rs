//! Golden tests: every case of `tests/*.golden` (calls and what the C
//! LiE printed for them) is evaluated through the built-in registry. The
//! value must equal LiE's, and must print exactly as LiE printed it. When
//! LiE printed an error, the registry must return an error.

use elie_builtins::literal::{parse_call, parse_value};
use elie_builtins::{print, Registry, Session, Value};
use std::path::{Path, PathBuf};

/// One golden case: the call, and what LiE printed.
pub struct Case {
    pub call: String,
    pub output: String,
}

/// Read a `.golden` file produced by `tools/gen_golden.sh`.
pub fn read_golden(path: &Path) -> Vec<Case> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut cases: Vec<Case> = Vec::new();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix(">>> ") {
            let call = rest.split(";;").next().unwrap().trim().to_string();
            cases.push(Case { call, output: String::new() });
        } else if let Some(c) = cases.last_mut() {
            c.output.push_str(line);
            c.output.push('\n');
        }
    }
    cases
}

pub fn golden_files() -> Vec<PathBuf> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests");
    let mut files: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "golden"))
        .collect();
    assert!(!files.is_empty(), "no golden files in {}", dir.display());
    files.sort();
    files
}

/// The case files name LiE operators by aliases (the call syntax needs a
/// function name); translate to the registry's operator names. Also adapt
/// LiE's 1-based occurrence number in `res_mat(h,k,g)`.
fn translate(name: &str, mut args: Vec<Value>) -> (String, Vec<Value>) {
    let op = match name {
        "add" | "vadd" | "madd" | "padd" => "+",
        "sub" | "vsub" | "msub" | "psub" => "-",
        "mul" | "mmul" | "mvmul" | "vmmul" | "pmul" | "inner" | "vscale" | "pscale" | "pexpmul" | "pmatmul" => "*",
        "div" | "vdiv" | "mdiv" | "pdiv" | "pdivv" => "/",
        "mod" | "vmod" | "mmod" | "pmod" | "pmodv" => "%",
        "pow" | "mpow" | "ppow" | "mappend" | "pdisj" => "^",
        "coef_of" => "|",
        other => other,
    };
    if name == "res_mat" && args.len() == 3
        && let Value::Int(k) = &args[1] {
            args[1] = Value::Int(k - elie::Integer::ONE);
        }
    (op.to_string(), args)
}

/// Values printed by LiE that are equal to ours although they differ
/// syntactically (the zero polynomial, an empty matrix printed as `[]`).
fn same(expected: &Value, got: &Value) -> bool {
    match (expected, got) {
        (Value::Vec(e), Value::Mat(g)) => e.is_empty() && g.is_empty(),
        (Value::Mat(e), Value::Vec(g)) => e.is_empty() && g.is_empty(),
        (Value::Mat(e), Value::Mat(g)) => e == g || (e.is_empty() && g.is_empty() && e.cols() == g.cols()),
        _ => expected == got,
    }
}

#[test]
fn golden() {
    let reg = Registry::standard();
    let mut failures = Vec::new();
    let mut count = 0;
    let mut printed = 0;
    for f in golden_files() {
        for case in read_golden(&f) {
            count += 1;
            let label = format!("{}: {}", f.file_name().unwrap().to_string_lossy(), case.call);
            let (name, args) = match parse_call(&case.call) {
                Ok(c) => translate(&c.0, c.1),
                Err(e) => {
                    failures.push(format!("{label}: cannot parse call: {e}"));
                    continue;
                }
            };
            let got = reg.call(&mut Session::default(), &name, &args);
            let out = case.output.trim_end();
            match (parse_value(out), got) {
                (Ok(exp), Ok(g)) if same(&exp, &g) => {
                    // Printing must match LiE exactly (except for the
                    // equivalent forms accepted by `same`).
                    // LiE's p/n keeps terms whose coefficient became 0; our
                    // polynomials are always normalised (documented deviation).
                    let lie_zero_terms = matches!(&g, Value::Pol(p) if !p.is_zero()) && out.contains(" 0X[");
                    if exp.ty() == g.ty() && !lie_zero_terms {
                        printed += 1;
                        let ours = print::format(&g);
                        if ours != out {
                            failures.push(format!("{label}: printed differently\n--- LiE:\n{out}\n--- ours:\n{ours}"));
                        }
                    }
                }
                (Ok(exp), Ok(g)) => failures.push(format!("{label}:\n   LiE:  {exp:?}\n   Rust: {g:?}")),
                (Ok(exp), Err(e)) => failures.push(format!("{label}:\n   LiE:  {exp:?}\n   Rust error: {e}")),
                (Err(_), Err(_)) => {}
                (Err(_), Ok(g)) => failures.push(format!("{label}:\n   LiE error: {out}\n   Rust: {g:?}")),
            }
        }
    }
    assert!(failures.is_empty(), "{} of {count} golden cases failed:\n{}", failures.len(), failures.join("\n"));
    eprintln!("{count} golden cases passed ({printed} also compared as printed text)");
}

#[test]
fn default_group() {
    let reg = Registry::standard();
    let mut s = Session::default();
    let v = Value::Vec(vec![1, 0]);
    assert!(reg.call(&mut s, "dim", std::slice::from_ref(&v)).unwrap_err().to_string().contains("Defaultgroup"));
    reg.call(&mut s, "setdefault", &[Value::Grp("A2".parse().unwrap())]).unwrap();
    assert_eq!(reg.call(&mut s, "dim", &[v]).unwrap(), Value::int(3));
    let err = reg.call(&mut s, "dim", &[Value::Tex("x".into())]).unwrap_err().to_string();
    assert!(err.contains("Valid argument types"), "{err}");
}
