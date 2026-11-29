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
# Usage: tools/gen_golden.sh [NAME.cases ...]   (default: all case files)
# Environment: LIE_DIR = directory containing Lie.exe (default: ../ of rust/)
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
LIE_DIR=${LIE_DIR:-$(cd "$here/.." && pwd)}
[ -x "$LIE_DIR/Lie.exe" ] || { echo "Lie.exe not found in $LIE_DIR (build the C sources first)" >&2; exit 1; }
marker='@@END@@'
if [ $# -eq 0 ]; then set -- "$here"/tests/golden/*.cases; fi
for cases in "$@"; do
  out=${cases%.cases}.golden
  input=$(mktemp)
  grep -v '^\s*#' "$cases" | grep -v '^\s*$' | while IFS= read -r line; do
    expr=${line#*;;}
    printf '%s\nprint("%s")\n' "$expr" "$marker"
  done > "$input"
  raw=$(mktemp)
  (cd "$LIE_DIR" && ./Lie.exe initfile "$LIE_DIR" < "$input" > "$raw" 2>&1) || true
  grep -v '^\s*#' "$cases" | grep -v '^\s*$' > "$input.cases"
  awk -v marker="$marker" -v casefile="$input.cases" '
    BEGIN { n = 0; while ((getline l < casefile) > 0) c[n++] = l; i = 0; buf = "" }
    {
      line = $0; sub(/^     /, "", line)
      if (line == marker) {
        printf ">>> %s\n%s", c[i++], buf; buf = ""
      } else if (line != "") buf = buf line "\n"
    }' "$raw" > "$out"
  n=$(wc -l < "$input.cases"); m=$(grep -c '^>>>' "$out" || true)
  rm -f "$input" "$input.cases" "$raw"
  if [ "$n" -ne "$m" ]; then
    echo "ERROR: $out has $m of $n cases (did Lie.exe crash? the next case is the culprit)" >&2
    exit 1
  fi
  echo "wrote $out"
done
