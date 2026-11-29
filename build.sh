#!/usr/bin/env bash
# Build the site, commit and push it: this publishes the live site.
# Usage: ./build.sh ["commit message"]
# Everything not ignored by git is committed; you see the list and confirm first.
set -eu

cd "$(dirname "$0")"
message="${1:-Build the site}"

branch="$(git branch --show-current)"
[ "$branch" = "gh-pages" ] || { echo "Publishing works from gh-pages only (this is '$branch')." >&2; exit 1; }
git fetch -q origin gh-pages
git merge-base --is-ancestor origin/gh-pages HEAD ||
  { echo "GitHub has newer commits: run 'git pull' first." >&2; exit 1; }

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

changes="$(git status --short)"
unpushed="$(git log --oneline origin/gh-pages..HEAD)"
if [ -z "$changes" ] && [ -z "$unpushed" ]; then
  echo
  echo "Nothing has changed: the live site is up to date."
  exit 0
fi

echo
if [ -n "$changes" ]; then
  echo "To commit as \"$message\":"
  echo "$changes" | head -30
  count="$(echo "$changes" | wc -l | tr -d ' ')"
  [ "$count" -le 30 ] || echo "... and $((count - 30)) more"
fi
if [ -n "$unpushed" ]; then
  echo "Already committed, not yet pushed:"
  echo "$unpushed"
fi
echo
answer=""
read -r -p "Publish to the live site? [y/N] " answer || true
case "$answer" in
  y|Y|yes) ;;
  *) echo "Nothing was committed or pushed."; exit 1 ;;
esac

if [ -n "$changes" ]; then
  git add -A
  git commit -q -m "$message"
fi
git push origin gh-pages
echo "Pushed. GitHub publishes it in a few minutes: https://rallis.github.io/MoDMaps3D"
