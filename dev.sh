#!/usr/bin/env bash
# Serve this checkout locally, with browser caching off.
# Usage: ./dev.sh [port]      (default 8027, reachable from this computer only)
set -eu

PORT="${1:-8027}"
ROOT="$(cd "$(dirname "$0")" && pwd)"

case "$PORT" in
  ''|*[!0-9]*) echo "usage: ./dev.sh [port]" >&2; exit 1 ;;
esac
command -v python3 >/dev/null || { echo "python3 is required" >&2; exit 1; }

exec python3 - "$PORT" "$ROOT" <<'PY'
import functools
import http.server
import sys

port, root = int(sys.argv[1]), sys.argv[2]


class Handler(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store")
        super().end_headers()


try:
    server = http.server.ThreadingHTTPServer(("127.0.0.1", port), functools.partial(Handler, directory=root))
except (OSError, OverflowError) as err:
    sys.exit("Cannot use port %d (%s). Try: ./dev.sh %d" % (port, err, 8028 if port != 8028 else 8029))

print("Serving %s\nOpen http://localhost:%d  (Ctrl+C to stop)" % (root, port), flush=True)
try:
    server.serve_forever()
except KeyboardInterrupt:
    print("\nStopped.")
PY
