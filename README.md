# LiE in Rust

A Rust port of [LiE](http://wwwmathlabo.univ-poitiers.fr/~maavl/LiE/), the
computer algebra package for Lie groups and their representations, with
[Rhai](https://rhai.rs) as its scripting language and a browser version,
**LiE Workbench**.

| Crate / directory | What it is |
|---|---|
| `lie/` | the mathematical library |
| `lie-builtins/` | LiE's built-ins as a language-neutral layer (overloads, default group, LiE-exact printing) |
| `lie-rhai/` | LiE for the Rhai scripting language (`LieEngine`) |
| `lie-wasm/`, `web/` | LiE Workbench, the browser version |

- [`LANGUAGE.md`](LANGUAGE.md): how to use LiE from Rhai (for LiE users)
- [`PORTING.md`](PORTING.md): design, mapping of LiE built-ins,
  differences from the C LiE

## Run LiE Workbench locally

Needs Rust with the `wasm32-unknown-unknown` target, `wasm-pack` and Python 3.

```sh
tools/build_web.sh
tools/serve_web.sh          # then open http://localhost:8000/
```

## Develop

```sh
tools/check.sh              # all tests, clippy, WebAssembly build
LIE_DIR=../lie-c tools/gen_golden.sh   # regenerate golden data (needs the C build)
```
