#!/bin/sh
# Regenerate golden files from the C implementation of LiE (the oracle).
#
# For every rust/tests/golden/NAME.cases this writes NAME.golden containing,
# for each non-empty, non-comment line of the cases file, the block
#
#   >>> <case>
#   <what LiE printed, with the 5-column left margin removed>
#
# A case is a Rust-side call "name(args)". When the LiE expression differs
# (operators, other names) write "rust_call ;; lie_expression".
#
# Every case runs in a fresh Lie.exe process: some LiE built-ins corrupt
# memory on bad input, which would otherwise affect later cases.
#
# Usage: tools/gen_golden.sh [NAME.cases ...]   (default: all case files)
# Environment: LIE_DIR = directory containing Lie.exe (default: ../ of rust/)
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
LIE_DIR=${LIE_DIR:-$(cd "$here/.." && pwd)}
[ -x "$LIE_DIR/Lie.exe" ] || { echo "Lie.exe not found in $LIE_DIR (build the C sources first)" >&2; exit 1; }
if [ $# -eq 0 ]; then set -- "$here"/tests/golden/*.cases; fi
for cases in "$@"; do
  out=${cases%.cases}.golden
  tmp=$(mktemp)
  grep -v '^\s*#' "$cases" | grep -v '^\s*$' | while IFS= read -r line; do
    expr=${line#*;;}
    printf '>>> %s\n' "$line"
    result=$(cd "$LIE_DIR" && printf '%s\n' "$expr" | timeout 600 ./Lie.exe initfile "$LIE_DIR" 2>&1) || {
      echo "ERROR: Lie.exe failed on: $expr" >&2
      result="LIE CRASHED"
    }
    printf '%s\n' "$result" | sed -e 's/^     //' -e '/^$/d'
  done > "$tmp"
  mv "$tmp" "$out"
  echo "wrote $out"
done
