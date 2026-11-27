"""Generate arithmetic progressions that protect the early shifts from small factors.

Typical usage: python3 crt.py 0 4 10000000000000000000000 1000000000000000000000000 | ./search --batch 41 13 701 56 7 10
Shard indices distribute disjoint residue classes. Both endpoint bounds are inclusive.
"""
from itertools import product
from math import prod
import sys


def rows(shard, parts, lo, hi):
    base = 64 * 27 * 25 * 49 * 11 * 13 * 17
    base_residue = (base // 64) * (56 * pow(base // 64, -1, 64) % 64)
    primes = (19, 23, 29, 31, 37, 41)
    forbidden = set(range(1, 17)) | {18, 20, 24}
    allowed = [[r for r in range(p) if all((r - k) % p for k in forbidden)] for p in primes]
    modulus = base * prod(primes)
    weights = [(modulus // p) * pow(modulus // p, -1, p) for p in primes]
    base_weight = (modulus // base) * pow(modulus // base, -1, base)
    for i, residues in enumerate(product(*allowed)):
        if i % parts != shard:
            continue
        r = (base_weight * base_residue + sum(w * x for w, x in zip(weights, residues))) % modulus
        start = (lo - r + modulus - 1) // modulus
        end = (hi - r) // modulus + 1
        if start < end:
            yield r, start, end - start


if __name__ == "__main__":
    shard, parts, lo, hi = map(int, sys.argv[1:])
    for row in rows(shard, parts, lo, hi):
        print(*row)
