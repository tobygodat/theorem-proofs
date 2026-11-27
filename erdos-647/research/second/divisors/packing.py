"""Check how many divisors below the square root certify actual violations."""

import json
from itertools import combinations
from math import comb, prod

from probe import P, ROOT, divisors


def cover(m, factors, k):
    small = sorted(d for d, t in divisors(factors) if d * d < m)
    sides = [(d, sum(1 << i for i, e in enumerate(small) if d % e == 0)) for d in small]
    top = [(d, mask) for d, mask in sides if not any(e % d == 0 for e in small if e > d)]
    covered, selected = 0, []
    while 2 * covered.bit_count() <= k + 2:
        d, mask = max(top, key=lambda item: ((item[1] & ~covered).bit_count(), -item[0]))
        assert mask & ~covered
        covered |= mask
        selected.append(d)
    for size in range(1, len(selected)):
        for group in combinations(top, size):
            union = 0
            for d, mask in group:
                union |= mask
            if 2 * union.bit_count() > k + 2:
                return size, size, [d for d, mask in group]
    return len(selected), len(selected), selected


def report(n, raw):
    counts = {}
    for shift, rough in raw.items():
        k = int(shift)
        m = n - k
        tail = m
        factors = []
        for p in P:
            if tail % p:
                continue
            e = 0
            while tail % p == 0:
                tail //= p
                e += 1
            factors.append((p, e))
        assert tail == prod(p**e for p, e in rough)
        factors.extend(rough)
        if prod(e + 1 for p, e in factors) <= k + 2:
            continue
        lo, hi, selected = cover(m, factors, k)
        counts[(lo, hi)] = counts.get((lo, hi), 0) + 1
        if k in (15, 660):
            print("k", k, "number of divisors", (lo, hi), "certificate", selected)
    print(n, "counts by (lower, upper) estimates", sorted(counts.items()))


if __name__ == "__main__":
    with open(ROOT / "research/construction/results/prime_tuple_1.json") as f:
        doc = json.load(f)
    report(doc["n"], doc["factors"])
    for b in (3, 5):
        a = 2**b
        j, k = a - b, 2**a
        slack = (a + 1) * 2**j - k - 2
        minimum = comb(j, j // 2) - (slack + 2 * a + 1) // (2 * a + 2) + 1
        print("balanced model", k, "at least", minimum, "divisors")
