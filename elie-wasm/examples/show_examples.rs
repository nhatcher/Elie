//! Print the result of every web example (for review).
fn main() {
    for e in elie_wasm::EXAMPLES {
        let mut s = elie_wasm::Session::new();
        println!("=== {}\n{}\n", e.title, s.eval(e.code));
    }
}
