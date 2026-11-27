#!/usr/bin/env bash
# Fast incremental Lean 4.33.1 checker for files that `import JanzerBase`.
# Usage: ./lean_fast.sh <dev_file.lean> [threads=2]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
WORKSPACE="$(cd "$SCRIPT_DIR/../../.." && pwd)"
FC="${OMA_FC:-$WORKSPACE/open-math-agents/.oma/formal-conjectures}"
export ELAN_HOME="${ELAN_HOME:-$WORKSPACE/.research/elan}"
export PATH="$ELAN_HOME/bin:$PATH"

FILE="${1:?Usage: $0 <dev_file.lean> [threads]}"
THREADS="${2:-2}"
ABS_FILE="$(cd "$(dirname "$FILE")" && pwd)/$(basename "$FILE")"

if [ ! -f "$SCRIPT_DIR/.build/JanzerBase.olean" ]; then
  echo "JanzerBase.olean not found; building it once first..."
  "$SCRIPT_DIR/build_olean.sh" "$THREADS"
fi

BASE_LEAN_PATH="$(cd "$FC" && lake env printenv LEAN_PATH)"
export LEAN_PATH="$SCRIPT_DIR/.build:$BASE_LEAN_PATH"

START_TS="$(python3 -c 'import time; print(time.time())')"
(cd "$FC" && lake env lean -j "$THREADS" "$ABS_FILE")
ELAPSED="$(python3 -c 'import time,sys; print(f"{time.time()-float(sys.argv[1]):.2f}s")' "$START_TS")"
echo "OK ($ELAPSED): $ABS_FILE"
