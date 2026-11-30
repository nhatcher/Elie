# elie — the mathematical library of Elie

A Rust port of the mathematical library of [LiE](http://wwwmathlabo.univ-poitiers.fr/~maavl/LiE/),
the computer algebra package for Lie groups and their representations.
It compiles to WebAssembly (`wasm32-unknown-unknown`) unchanged.
See [`../PORTING.md`](../PORTING.md) for the design, the mapping of LiE
built-ins to Rust functions, and the status of the port.

```rust
use elie::{rep, Group, Poly};

let e8: Group = "E8".parse()?;
assert_eq!(rep::dim(&e8, &[1, 0, 0, 0, 0, 0, 0, 0])?, 3875);

let a2: Group = "A2".parse()?;
let t = rep::tensor(&a2, &Poly::x(&[1, 0]), &Poly::x(&[0, 1]))?;
assert_eq!(t.to_string(), "1X[1,1] +1X[0,0]");
# Ok::<(), elie::LieError>(())
```

Development:

```sh
tools/check.sh                 # unit + golden tests, clippy, wasm build
tools/gen_golden.sh            # regenerate golden data (needs ../Lie.exe)
python3 tools/gen_maxsub.py .. > elie/src/subgroups/maxsub_data.rs
cargo run --release --example bench
```
