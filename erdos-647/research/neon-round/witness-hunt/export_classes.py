#!/usr/bin/env python3
"""Export all 1,728 exact zero-extra CRT classes (mod M = 149602080797769600)
and all minimal-almost-prime classes from research/second/construct/ into TSVs
inside research/neon-round/witness-hunt/ for 12-core C++ scans.
"""
import json
from pathlib import Path
import numpy as np

CONSTRUCT = Path("research/second/construct")
OUT = Path("research/neon-round/witness-hunt")
M = 149602080797769600

def main():
    # 1. All 1,728 zero-extra classes across branches 16, 56, 120
    zero_rows = []
    for br in (16, 56, 120):
        res_set = set()
        for idx in (62, 64):
            p = CONSTRUCT / "variants" / f"{br}-{idx}.npz"
            if p.exists():
                with np.load(p) as d:
                    assert int(d["modulus"][0]) == M
                    for r in d["residues"]:
                        res_set.add(int(r))
        # Sort so classes with more zero residues mod {29,31,37} come first (lowest bulk mean!)
        def zero_score(r):
            z = sum(1 for p in (29, 31, 37) if r % p == 0)
            z += (r % 27 == 0) + (r % 25 == 0) + (r % 49 == 0)
            return (-z, r)
        for r in sorted(res_set, key=zero_score):
            zero_rows.append((br, r))
    assert len(zero_rows) == 1728, f"Expected 1728, got {len(zero_rows)}"
    with open(OUT / "zero_extra_1728.tsv", "w") as f:
        for br, r in zero_rows:
            f.write(f"{br}\t{r}\n")

    # 2. All minimal almost-prime classes (10 on br56 with 23, 10 on br120 with 23, 196 on br16 with 24)
    almost_rows = []
    for br in (56, 120, 16):
        d = json.loads((CONSTRUCT / f"almost-minima-{br}.json").read_text())
        min_len = min(len(v) for v in d.values())
        mins = [int(k) for k, v in d.items() if len(v) == min_len]
        # Put the two headline n=9 mod 27, h=36 rays FIRST
        def key_fn(r):
            is_headline = r in (34283810182822200, 109084850581707000)
            z = sum(1 for p in (29, 31, 37) if r % p == 0)
            return (0 if is_headline else 1, -z, r)
        for r in sorted(mins, key=key_fn):
            almost_rows.append((br, r, min_len))
    with open(OUT / "almost_minima_216.tsv", "w") as f:
        for br, r, cnt in almost_rows:
            f.write(f"{br}\t{r}\t{cnt}\n")

    print(f"Exported {len(zero_rows)} zero-extra classes and {len(almost_rows)} minimal almost-prime classes.")
    # Quick breakdown of zero-extra classes by number of zero coordinates in {29,31,37}
    for br in (16, 56, 120):
        rs = [r for b, r in zero_rows if b == br]
        c3 = sum(1 for r in rs if r % (29*31*37) == 0)
        c2 = sum(1 for r in rs if sum(r % p == 0 for p in (29,31,37)) == 2)
        print(f"  branch {br:3d}: total={len(rs):4d}, all3_zero={c3:3d}, two_zero={c2:3d}")

if __name__ == "__main__":
    main()
