#!/usr/bin/env python3
"""Assemble JanzerBase.lean + an odd r >= 5 Lean proof into one LeftToSolve submission file.

Usage:
  python3 assemble_submission.py <odd_proof.lean> <output_submission.lean> [--base JanzerBase.lean]

The <odd_proof.lean> file may start with:
  import JanzerBase
  (and optional `import Mathlib.*` lines)
and end with `theorem OMA.solution : type_of% @Erdos147.erdos_147.variants.janzer_conjecture := ...`
(using `JanzerBase.main_from_odd_ge_five*`).

This script:
  1. Keeps `import FormalConjectures.ErdosProblems.«147»` as the very first line.
  2. Hoists any unique `import Mathlib.*` lines from <odd_proof.lean> immediately below it.
  3. Drops `import JanzerBase` and duplicate `import FormalConjectures.ErdosProblems.«147»`.
  4. Concatenates `JanzerBase.lean` + body of <odd_proof.lean> into <output_submission.lean>.
  5. Reports total lines, bytes, and percentage of LeftToSolve's 512 KiB limit.
"""
import argparse
import re
import sys
from pathlib import Path


def split_imports(text: str):
    imports = []
    body = []
    in_header = True
    for line in text.splitlines():
        s = line.strip()
        if in_header and (s == "" or re.match(r"^import\b", s)):
            if s.startswith("import"):
                imports.append(s)
            elif imports:
                # preserve blank lines only after we exit header
                pass
        else:
            in_header = False
            body.append(line)
    return imports, "\n".join(body).lstrip("\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("odd_proof", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--base", type=Path, default=Path(__file__).parent / "JanzerBase.lean")
    args = ap.parse_args()

    base_text = args.base.read_text(encoding="utf-8")
    odd_text = args.odd_proof.read_text(encoding="utf-8")

    base_imports, base_body = split_imports(base_text)
    odd_imports, odd_body = split_imports(odd_text)

    first_import = "import FormalConjectures.ErdosProblems.«147»"
    extra_imports = []
    seen = {first_import}
    for imp in base_imports + odd_imports:
        if imp in (first_import, "import JanzerBase"):
            continue
        if not re.fullmatch(r"import Mathlib(\.[A-Za-z0-9_]+)*", imp):
            print(f"ERROR: non-Mathlib import cannot be hoisted: {imp!r}", file=sys.stderr)
            sys.exit(1)
        if imp not in seen:
            seen.add(imp)
            extra_imports.append(imp)

    # Convert any secondary module docstrings `/-!` in odd_body to `/-` so
    # linter.style.moduleDocstring stays warning-free in the merged single file.
    odd_body_clean = odd_body.replace("/-!", "/-")

    header = "\n".join([first_import] + extra_imports)
    assembled = (
        header
        + "\n\n"
        + base_body.rstrip()
        + "\n\n/- ## 10. Odd degrees `r ≥ 5` and final `OMA.solution` -/\n\n"
        + odd_body_clean.rstrip()
        + "\n"
    )
    args.output.write_text(assembled, encoding="utf-8")
    raw = assembled.encode("utf-8")
    pct = 100.0 * len(raw) / (512 * 1024)
    print(f"Wrote {args.output}: {len(assembled.splitlines())} lines, {len(raw)} / 524288 bytes ({pct:.1f}%)")
    if len(raw) > 512 * 1024:
        print("WARNING: exceeds LeftToSolve 512 KiB limit!", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
