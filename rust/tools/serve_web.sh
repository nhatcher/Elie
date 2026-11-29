#!/bin/sh
# Serve web/dist locally (Web Workers and WebAssembly need http, not file://).
# Usage: tools/serve_web.sh [port]     then open http://localhost:PORT/
set -eu
cd "$(dirname "$0")/../web/dist"
port=${1:-8000}
echo "LiE Workbench at http://localhost:$port/"
exec python3 -m http.server "$port" --bind 127.0.0.1
