#!/bin/sh
# Regenerate golden files from the C implementation of LiE (the oracle).
#
# For every golden/NAME.cases this writes NAME.golden containing,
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
# Environment: LIE_DIR = directory of a C LiE build, containing Lie.exe.
# The C sources are at the git tag c-original; to build them:
#   git worktree add ../lie-c c-original && (cd ../lie-c && make noreadline)
#   LIE_DIR=../lie-c tools/gen_golden.sh
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
LIE_DIR=${LIE_DIR:-$here/../lie-c}
[ -x "$LIE_DIR/Lie.exe" ] || { echo "Lie.exe not found in $LIE_DIR. Build the C LiE (git tag c-original) and set LIE_DIR." >&2; exit 1; }
LIE_DIR=$(cd "$LIE_DIR" && pwd)
if [ $# -eq 0 ]; then set -- "$here"/golden/*.cases; fi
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
