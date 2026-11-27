#!/usr/bin/env bash
set -eu

here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
proof="$here/Frontier.lean"
if [ "$#" -eq 1 ]; then
  proof="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
elif [ "$#" -gt 1 ]; then
  echo "usage: $0 [path-to-proof.lean]" >&2
  exit 2
fi
formal_checkout="${OMA_FC:-$root/open-math-agents/.oma/formal-conjectures}"
if [ -x "$root/.research/elan/bin/lake" ]; then
  export ELAN_HOME="$root/.research/elan"
  export PATH="$ELAN_HOME/bin:$PATH"
fi
replay_dir="$root/.research/frontier-replay"
mkdir -p "$replay_dir"

upstream="https://raw.githubusercontent.com/fjordmindlabs/math/cafed67b9b71e29a39f3dc231531ff23d6225084/erdos647-sparse/Erdos647Sparse/Mod.lean"
if [ ! -f "$replay_dir/Mod.lean" ]; then
  curl -fsSL "$upstream" -o "$replay_dir/Mod.lean"
fi
python3 - "$replay_dir" <<'PY'
from pathlib import Path
import hashlib
import sys
folder = Path(sys.argv[1])
raw = (folder / "Mod.lean").read_bytes()
if hashlib.sha256(raw).hexdigest() != "6435094f83e51f15162f18d9e2471e79bdc5af40bbf1ca281feb7ad9cfd5e684":
    raise SystemExit("Structural source differs from the pinned file")
# Later sections of this file prove additional residue filters.
prefix, boundary, rest = raw.decode().partition("/-! ## Rung 2b:")
assert boundary and "theorem mod360360_of_cand" in prefix
(folder / "Structural.lean").write_text(
    prefix + "\nend Erdos647Mod\n\n#print axioms Erdos647Mod.mod360360_of_cand\n"
)
PY

cd "$formal_checkout"
lake env lean --root="$replay_dir" -o "$replay_dir/Structural.olean" "$replay_dir/Structural.lean"
lake env bash -c 'export LEAN_PATH="$1:$LEAN_PATH"; exec lean -DwarningAsError=true --root="$2" "$3"' _ "$replay_dir" "$(dirname "$proof")" "$proof"
