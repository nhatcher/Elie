#!/bin/sh
# Build the browser version of LiE into web/dist:
#   web/dist/index.html   (web/page.html wrapped in a full HTML document)
#   web/dist/worker.js    (runs the engine in a Web Worker)
#   web/dist/pkg/         (the WebAssembly module and its JS glue)
# Requires wasm-pack (cargo install wasm-pack).
set -eu
cd "$(dirname "$0")/.."
wasm-pack build elie-wasm --target web --release --out-dir ../web/pkg --no-typescript
rm -rf web/dist
mkdir -p web/dist/pkg
cp web/pkg/elie_wasm.js web/pkg/elie_wasm_bg.wasm web/dist/pkg/
cp web/worker.js web/dist/
{
  printf '%s\n' '<!doctype html>' '<html lang="en">' '<head>' \
    '<meta charset="utf-8">' \
    '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">' \
    '<style>:root{padding-top:env(safe-area-inset-top,0px);padding-bottom:env(safe-area-inset-bottom,0px)}body{margin:0}img{max-width:100%}[hidden]{display:none!important}</style>' \
    '<title>LiE Notebooks</title>'
  grep 'rel="icon"' web/page.html
  printf '%s\n' '</head>' '<body>'
  cat web/page.html
  printf '%s\n' '</body>' '</html>'
} > web/dist/index.html
echo "built web/dist ($(du -sh web/dist | cut -f1)); serve it with tools/serve_web.sh"
