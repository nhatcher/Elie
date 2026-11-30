#!/bin/sh
# Full check: tests (unit + golden), clippy, and the WebAssembly build.
set -eu
cd "$(dirname "$0")/.."
cargo test -q
cargo clippy -q --all-targets -- -D warnings
cargo build -q --target wasm32-unknown-unknown
echo "all checks passed"
