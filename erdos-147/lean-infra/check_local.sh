#!/usr/bin/env bash
# Local Lean 4.33.1 + LeftToSolve lint/kernel/axiom verifier for Erdős 147.
# Never modifies open-math-agents/proofs/ or open-math-agents/reductions/.
#
# Usage:
#   ./check_local.sh <file.lean> [--mode direct|base|reduction] [--rid <reduction_id>] [--axioms <thm1,thm2,...>] [--threads 2]
#
# Examples:
#   ./check_local.sh JanzerBase.lean --mode base --axioms JanzerBase.case_even,JanzerBase.case_three,JanzerBase.main_from_odd_ge_five
#   ./check_local.sh MyFullProof.lean --mode direct
#   ./check_local.sh MyReduction.lean --mode reduction --rid Erdos147.erdos_147.variants.janzer_conjecture.R2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
WORKSPACE="$(cd "$SCRIPT_DIR/../../.." && pwd)"
OMA_ROOT="$WORKSPACE/open-math-agents"
FC="${OMA_FC:-$OMA_ROOT/.oma/formal-conjectures}"
export ELAN_HOME="${ELAN_HOME:-$WORKSPACE/.research/elan}"
export PATH="$ELAN_HOME/bin:$PATH"

FILE=""
MODE="direct"
RID="Erdos147.erdos_147.variants.janzer_conjecture.R2"
AXIOMS=""
THREADS=2

while [ $# -gt 0 ]; do
  case "$1" in
    --mode) MODE="$2"; shift 2 ;;
    --rid) RID="$2"; shift 2 ;;
    --axioms) AXIOMS="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,12p' "$0"
      exit 0
      ;;
    *)
      if [ -z "$FILE" ]; then FILE="$1"; shift
      else echo "Unknown argument: $1" >&2; exit 2
      fi
      ;;
  esac
done

[ -n "$FILE" ] || { echo "Usage: $0 <file.lean> [--mode direct|base|reduction]" >&2; exit 2; }
ABS_FILE="$(cd "$(dirname "$FILE")" && pwd)/$(basename "$FILE")"
[ -f "$ABS_FILE" ] || { echo "File not found: $ABS_FILE" >&2; exit 2; }

BYTES="$(wc -c < "$ABS_FILE" | tr -d ' ')"
LINES="$(wc -l < "$ABS_FILE" | tr -d ' ')"
echo "=== Checking $ABS_FILE ==="
echo "Mode: $MODE | Lines: $LINES | Bytes: $BYTES / 524288 ($(( BYTES * 100 / 524288 ))%)"

# 1. Upstream commit check
WANT="$(python3 -I -c 'import json;print(json.load(open("'"$OMA_ROOT"'/data/catalog.json"))["meta"]["upstreamCommit"])')"
HAVE="$(git -C "$FC" rev-parse HEAD 2>/dev/null || echo none)"
if [ "$HAVE" != "$WANT" ]; then
  echo "FAULT: formal-conjectures at $HAVE, expected $WANT" >&2
  exit 2
fi

# 2. Static lint via unmodified open-math-agents/tools/lint.py in an isolated staging dir
STAGE="$SCRIPT_DIR/.lint-stage-$$"
cleanup() { rm -rf "$STAGE"; }
trap cleanup EXIT
mkdir -p "$STAGE/proofs" "$STAGE/reductions" "$STAGE/statements"

if [ "$MODE" = "direct" ]; then
  REL="proofs/Erdos147.erdos_147.variants.janzer_conjecture.lean"
  cp "$ABS_FILE" "$STAGE/$REL"
  [ -n "$AXIOMS" ] || AXIOMS="OMA.solution"
elif [ "$MODE" = "base" ]; then
  REL="proofs/Erdos147.erdos_147.variants.janzer_conjecture.lean"
  cp "$ABS_FILE" "$STAGE/$REL"
  # Append a syntax-only harness so unmodified tools/lint.py exercises every shared rule
  # (imports, double-quotes, banned tokens, attributes, set_option, file size, upstream decl check).
  printf '\ntheorem OMA.solution : type_of%% @Erdos147.erdos_147.variants.janzer_conjecture := by trivial\n' >> "$STAGE/$REL"
  [ -n "$AXIOMS" ] || AXIOMS="JanzerBase.case_even,JanzerBase.case_three,JanzerBase.main_from_odd_ge_five"
elif [ "$MODE" = "reduction" ]; then
  REL="reductions/${RID}.lean"
  cp "$ABS_FILE" "$STAGE/$REL"
  SAN="R_$(printf '%s' "$RID" | sed 's/[^A-Za-z0-9]/_/g')"
  [ -n "$AXIOMS" ] || AXIOMS="OMA.${SAN}.main"
else
  echo "Unknown mode: $MODE" >&2
  exit 2
fi

echo "--- Running tools/lint.py ---"
LINT_OUT="$(cd "$STAGE" && python3 -I "$OMA_ROOT/tools/lint.py" "$REL" "$OMA_ROOT/data/catalog.json" 2>&1)" && LINT_RC=0 || LINT_RC=$?
echo "$LINT_OUT"
if [ $LINT_RC -ne 0 ]; then
  echo "LINT FAILED (exit $LINT_RC)" >&2
  exit 1
fi

# 3. Ensure FormalConjectures.ErdosProblems.«147» is built
if [ ! -f "$FC/.lake/build/lib/lean/FormalConjectures/ErdosProblems/147.olean" ]; then
  echo "--- Building FormalConjectures.ErdosProblems.«147» ---"
  (cd "$FC" && lake build "FormalConjectures.ErdosProblems.«147»")
fi

# 4. Compile with pinned Lean 4.33.1 and print axioms
CHECK_LEAN="$STAGE/check_driver.lean"
cp "$ABS_FILE" "$CHECK_LEAN"
IFS=',' read -r -a THM_ARR <<< "$AXIOMS"
printf '\n' >> "$CHECK_LEAN"
for T in "${THM_ARR[@]}"; do
  printf '#print axioms %s\n' "$T" >> "$CHECK_LEAN"
done

echo "--- Compiling with Lean 4.33.1 (-j $THREADS) ---"
START_TS="$(python3 -c 'import time; print(time.time())')"
set +e
LOG="$(cd "$FC" && timeout 1800 lake env lean -j "$THREADS" "$CHECK_LEAN" 2>&1)"
LEAN_RC=$?
set -e
ELAPSED="$(python3 -c 'import time,sys; print(f"{time.time()-float(sys.argv[1]):.2f}s")' "$START_TS")"
echo "Elapsed: $ELAPSED | Exit: $LEAN_RC"
echo "--- Compiler output ---"
printf '%s\n' "$LOG"

if [ $LEAN_RC -eq 124 ]; then
  echo "REJECTED: timeout (>30 minutes)" >&2
  exit 1
fi
if [ $LEAN_RC -ne 0 ]; then
  echo "REJECTED: Lean compilation failed" >&2
  exit 1
fi

# 5. Check for warnings/errors and audit axioms for every requested theorem
python3 -I - "$LOG" "$AXIOMS" <<'PY'
import re, sys
log, axioms_csv = sys.argv[1], sys.argv[2]
thms = [t.strip() for t in axioms_csv.split(",") if t.strip()]

errs = re.findall(r"(?:^|\n).*?:\d+:\d+: error:.*", log)
warns = re.findall(r"(?:^|\n).*?:\d+:\d+: warning:.*", log)
if errs:
    print(f"REJECTED: {len(errs)} compiler error(s)")
    sys.exit(1)
if warns:
    print(f"WARNING: {len(warns)} compiler warning(s) detected:")
    for w in warns:
        print(" ", w.strip())

bad_any = False
for thm in thms:
    if re.search(r"'%s' does not depend on any axioms" % re.escape(thm), log):
        print(f"AXIOMS OK: {thm} -> []")
        continue
    m = re.search(r"'%s' depends on axioms: \[(.*?)\]" % re.escape(thm), log, re.S)
    if not m:
        print(f"AXIOMS FAIL: no axiom report for {thm}")
        bad_any = True
        continue
    ax = {a.strip() for a in m.group(1).replace("\n", " ").split(",") if a.strip()}
    bad = ax - {"propext", "Classical.choice", "Quot.sound"}
    if bad:
        print(f"AXIOMS FAIL: {thm} uses forbidden axioms: {', '.join(sorted(bad))}")
        bad_any = True
    else:
        print(f"AXIOMS OK: {thm} -> {sorted(ax)}")

if bad_any:
    sys.exit(1)
if warns:
    print("FAIL: warnings must be zero")
    sys.exit(1)
print("ALL CHECKS PASSED (lint + kernel + axioms + zero warnings)")
PY
