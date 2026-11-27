"""Search the first nineteen shifts using the existing prime-form sieve."""
import argparse
from itertools import product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "construction"))
from certify import prime_powers, tau


def rows(shard, parts, low, high):
    base = 64 * 27 * 25 * 49 * 11 * 13 * 17
    residue = (base // 64) * (56 * pow(base // 64, -1, 64) % 64)
    primes = (19, 23, 29, 31, 37, 41)
    modulus = base * prod(primes)
    # Zero only collides with a shift that already has this prime as a divisor.
    choices = [[0, *range(20, p)] for p in primes]
    weights = [modulus // p * pow(modulus // p, -1, p) for p in primes]
    fixed = residue * (modulus // base) * pow(modulus // base, -1, base)
    for i, residues in enumerate(product(*choices)):
        if i % parts != shard:
            continue
        r = (fixed + sum(w * v for w, v in zip(weights, residues))) % modulus
        start = (low - r + modulus - 1) // modulus
        stop = (high - r) // modulus + 1
        if stop > start:
            print(r, start, stop - start)


def classify(paths):
    ns = {int(line.split()[0]) for path in paths for line in Path(path).read_text().splitlines()}
    for n in sorted(ns):
        for k in range(1, 121):
            f = prime_powers(n - k)
            count = tau(f)
            if count > k + 2:
                print(n, k, count, f)
                break
        else:
            print(n, "passes every shift through 120")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    generate = sub.add_parser("rows")
    for name in ("shard", "parts", "low", "high"):
        generate.add_argument(name, type=int)
    check = sub.add_parser("check")
    check.add_argument("paths", nargs="+")
    args = parser.parse_args()
    if args.action == "rows":
        rows(args.shard, args.parts, args.low, args.high)
    else:
        classify(args.paths)
