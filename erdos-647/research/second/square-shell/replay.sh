#!/usr/bin/env bash
set -eu

here="$(cd "$(dirname "$0")" && pwd)"
workspace="$(cd "$here/../../.." && pwd)"
export ELAN_HOME="$workspace/.research/elan"
export PATH="$ELAN_HOME/bin:$PATH"
cd "$workspace/open-math-agents/.oma/formal-conjectures"
lake env lean --version
mkdir -p "$here/build"
lake env lean -DwarningAsError=true --root="$here" -o "$here/build/SquareShell.olean" "$here/SquareShell.lean"
lake env bash -c 'export LEAN_PATH="$1/build:$LEAN_PATH"; exec leanchecker -v SquareShell' _ "$here"
lake env bash -c 'export LEAN_PATH="$1/build:$LEAN_PATH"; exec lean -DwarningAsError=true --root="$1" "$1/Audit.lean"' _ "$here"
lake env bash -c 'export LEAN_PATH="$1/build:$LEAN_PATH"; exec lean -DwarningAsError=true --root="$1" "$1/CorrectionChecks.lean"' _ "$here"
