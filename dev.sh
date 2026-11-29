#!/usr/bin/env bash
# Run the site locally with live reload.
# Usage: ./dev.sh [port]      (default 8027, reachable from this computer only)
set -eu

PORT="${1:-8027}"
cd "$(dirname "$0")"

case "$PORT" in
  ''|*[!0-9]*) echo "usage: ./dev.sh [port]" >&2; exit 1 ;;
esac

new_enough() {
  command -v node >/dev/null 2>&1 &&
    node -e 'process.exit(Number(process.versions.node.split(".")[0]) >= 22 ? 0 : 1)'
}

# Node installed with nvm is often not on the PATH of a script. Use the newest one.
if ! new_enough; then
  newest="$(ls -d "$HOME"/.nvm/versions/node/v*/bin 2>/dev/null | sort -t v -k 2 -n | tail -1)"
  [ -n "$newest" ] && PATH="$newest:$PATH"
fi
new_enough || { echo "Node.js 22 or newer is required (for example: nvm install 24)" >&2; exit 1; }

# Install packages the first time, and again when they change.
if [ ! -f node_modules/.package-lock.json ] || [ package-lock.json -nt node_modules/.package-lock.json ]; then
  npm install --no-audit --no-fund
fi

exec npx vite --host 127.0.0.1 --port "$PORT" --strictPort
