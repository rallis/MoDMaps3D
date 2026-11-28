#!/usr/bin/env bash
# Run the site locally with live reload.
# Usage: ./dev.sh [port]      (default 8027, reachable from this computer only)
set -eu

PORT="${1:-8027}"
cd "$(dirname "$0")"

case "$PORT" in
  ''|*[!0-9]*) echo "usage: ./dev.sh [port]" >&2; exit 1 ;;
esac

# Node is often installed with nvm, which scripts do not load by themselves.
if ! command -v node >/dev/null 2>&1 && [ -s "$HOME/.nvm/nvm.sh" ]; then
  set +eu; . "$HOME/.nvm/nvm.sh"; set -eu
fi
command -v node >/dev/null 2>&1 || { echo "Node.js 22 or newer is required" >&2; exit 1; }
node -e 'process.exit(Number(process.versions.node.split(".")[0]) >= 22 ? 0 : 1)' \
  || { echo "Node.js 22 or newer is required, found $(node --version). Try: nvm use 24" >&2; exit 1; }

# Install packages the first time, and again when they change.
if [ ! -f node_modules/.package-lock.json ] || [ package-lock.json -nt node_modules/.package-lock.json ]; then
  npm install --no-audit --no-fund
fi

exec npx vite --host 127.0.0.1 --port "$PORT" --strictPort
