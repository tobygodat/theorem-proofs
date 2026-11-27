#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
workspace="$(cd "$here/../../.." && pwd)"
export ELAN_HOME="$workspace/.research/elan"
export PATH="$ELAN_HOME/bin:$PATH"
mkdir -p "$here/build"
python3 - "$workspace/.research/frontier-replay/Mod.lean" "$here/build/Structural.lean" <<'PY'
from hashlib import sha256
from pathlib import Path
import sys
source = Path(sys.argv[1]).read_bytes()
assert sha256(source).hexdigest() == '6435094f83e51f15162f18d9e2471e79bdc5af40bbf1ca281feb7ad9cfd5e684'
prefix, marker, rest = source.decode().partition('/-! ## Rung 2b:')
assert marker and 'theorem mod360360_of_cand' in prefix
Path(sys.argv[2]).write_text(prefix + '\nend Erdos647Mod\n')
PY
cd "$workspace/open-math-agents/.oma/formal-conjectures"
lake env lean --version
lake env lean --root="$here/build" -o "$here/build/Structural.olean" "$here/build/Structural.lean"
lake env bash -c 'export LEAN_PATH="$1/build:$LEAN_PATH"; exec lean -DwarningAsError=true --root="$1" -o "$1/build/PrimePower.olean" "$1/PrimePower.lean"' _ "$here"
lake env bash -c 'export LEAN_PATH="$1/build:$LEAN_PATH"; exec leanchecker -v PrimePower Structural' _ "$here"
