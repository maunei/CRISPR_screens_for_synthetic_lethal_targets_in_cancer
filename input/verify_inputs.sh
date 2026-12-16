#!/bin/bash
# Gate before any analysis. The checking itself is in verify_inputs.py: the shell version
# could not express an expected inventory and exited 0 on a truncated manifest.
set -u
source "$(dirname "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)")/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
exec "$PY" "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/verify_inputs.py"
