"""Write all complete, per-candidate certificates to a single gzip JSONL archive.

    python3 whole_batch.py DIR/raw/*.txt --out whole.jsonl.gz --jobs 4
    python3 whole_batch.py --check whole.jsonl.gz --jobs 4 > whole_summary.jsonl
"""
import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
import sys

import whole


def encoded(n):
    doc = whole.make(n)
    return json.dumps(doc, separators=(",", ":")).encode() + b"\n"


def verified(line):
    return json.dumps(whole.replay(json.loads(line)), separators=(",", ":"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--check")
    ap.add_argument("--out")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O")
    with ProcessPoolExecutor(args.jobs) as workers:
        if args.check:
            with gzip.open(args.check, "rb") as f:
                for s in workers.map(verified, f):
                    print(s, flush=True)
        else:
            ns = set()
            for path in args.paths:
                with open(path) as f:
                    ns.update(int(line.split()[0]) for line in f if line.strip())
            with open(args.out, "wb") as raw:
                with gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as compressed:
                    for i, data in enumerate(workers.map(encoded, sorted(ns)), 1):
                        compressed.write(data)
                        if i % 10 == 0 or i == len(ns):
                            print(f"{i}/{len(ns)} generated", file=sys.stderr, flush=True)
