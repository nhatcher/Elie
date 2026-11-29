#!/bin/sh
# Serve web/dist (Web Workers and WebAssembly need http, not file://).
# Listens on all interfaces, so other devices on the local network can open
# the page too; the addresses to use are printed at start-up.
#
# Usage: tools/serve_web.sh [port] [bind-address]
#   tools/serve_web.sh                 # port 8000, all interfaces
#   tools/serve_web.sh 8080 127.0.0.1  # this machine only
set -eu
cd "$(dirname "$0")/../web/dist"
port=${1:-8000}
bind=${2:-0.0.0.0}

echo "LiE Workbench"
echo "  on this machine:   http://localhost:$port/"
if [ "$bind" = "0.0.0.0" ]; then
  # IPv4 addresses of this machine, excluding loopback.
  ips=$(hostname -I 2>/dev/null || true)
  if [ -z "$ips" ] && command -v ip >/dev/null 2>&1; then
    ips=$(ip -4 -o addr show scope global | awk '{split($4, a, "/"); print a[1]}')
  fi
  if [ -z "$ips" ]; then
    ips=$(python3 -c 'import socket; s=socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.connect(("192.0.2.1", 9)); print(s.getsockname()[0])' 2>/dev/null || true)
  fi
  for ip in $ips; do
    case "$ip" in
      *:*|127.*) ;;  # skip IPv6 and loopback
      *) echo "  on the network:    http://$ip:$port/" ;;
    esac
  done
  echo "  (if other devices cannot connect, allow TCP port $port in the firewall,"
  echo "   e.g. sudo firewall-cmd --add-port=$port/tcp)"
fi
echo "Press Ctrl+C to stop."
exec python3 -m http.server "$port" --bind "$bind"
