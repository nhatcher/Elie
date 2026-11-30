//! Print the result of every web example (for review).
fn main() {
    for e in lie_wasm::EXAMPLES {
        let mut s = lie_wasm::Session::new();
        println!("=== {}\n{}\n", e.title, s.eval(e.code));
    }
}
