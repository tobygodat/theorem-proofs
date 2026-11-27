#!/usr/bin/env bash
# Precompile JanzerBase.lean into research/erdos147/lean-infra/.build/JanzerBase.olean
# for fast (~20s) incremental checking of odd r >= 5 development files via `import JanzerBase`.
# Never modifies open-math-agents/.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
WORKSPACE="$(cd "$SCRIPT_DIR/../../.." && pwd)"
FC="${OMA_FC:-$WORKSPACE/open-math-agents/.oma/formal-conjectures}"
export ELAN_HOME="${ELAN_HOME:-$WORKSPACE/.research/elan}"
export PATH="$ELAN_HOME/bin:$PATH"

THREADS="${1:-2}"
mkdir -p "$SCRIPT_DIR/.build"

echo "Building $SCRIPT_DIR/.build/JanzerBase.olean with Lean 4.33.1 (-j $THREADS)..."
START_TS="$(python3 -c 'import time; print(time.time())')"
(cd "$FC" && lake env lean -j "$THREADS" -R "$SCRIPT_DIR" -o "$SCRIPT_DIR/.build/JanzerBase.olean" "$SCRIPT_DIR/JanzerBase.lean")
ELAPSED="$(python3 -c 'import time,sys; print(f"{time.time()-float(sys.argv[1]):.2f}s")' "$START_TS")"
ls -lh "$SCRIPT_DIR/.build/JanzerBase.olean"
echo "Built JanzerBase.olean in $ELAPSED."
