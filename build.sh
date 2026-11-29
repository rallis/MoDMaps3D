#!/usr/bin/env bash
# Build the pages that GitHub Pages serves: index.html, load.html,
# extra/input.html and assets/. Commit and push the result to publish it.
# Usage: ./build.sh
set -eu

cd "$(dirname "$0")"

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

npm run --silent build

echo
changed="$(git status --porcelain -- index.html load.html extra/input.html assets)"
if [ -z "$changed" ]; then
  echo "The built pages have not changed: nothing to publish."
else
  echo "Changed built files (commit them to publish):"
  echo "$changed"
fi
