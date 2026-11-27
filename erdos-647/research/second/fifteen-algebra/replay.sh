#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
export ELAN_HOME="$root/.research/elan"
export PATH="$ELAN_HOME/bin:$PATH"
mkdir -p "$here/build"
cd "$root/open-math-agents/.oma/formal-conjectures"
lake env lean --version
lake env bash -c 'export LEAN_PATH="$2/.research/frontier-replay:$1/build:$LEAN_PATH"; exec lean -DwarningAsError=true --root="$1" -o "$1/build/Paired.olean" "$1/Paired.lean"' _ "$here" "$root"
lake env bash -c 'export LEAN_PATH="$2/.research/frontier-replay:$1/build:$LEAN_PATH"; exec leanchecker -v Paired' _ "$here" "$root"
