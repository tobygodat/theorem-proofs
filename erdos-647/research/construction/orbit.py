"""Transfer normalized prime factors under rational scaling and test the whole finite orbit.

For n'=(a/b)n and k'=(a/b)k, n'-k'=(a/b)(n-k).
"""
from collections import Counter
from math import gcd
import json
import sys
from certify import probable_prime
from structure import K, smooth_part


def scan(seeds, bound):
    seen = set()
    for n in seeds:
        m = n // 2520
        assert n == 2520 * m
        for b in range(1, bound + 1):
            if m % b:
                continue
            base = 2520 * (m // b)
            for a in range(1, bound + 1):
                if a != b and gcd(a, b) == 1:
                    x = a * base
                    if x > 10 ** 22 and x not in seeds:
                        seen.add(x)
    counts = Counter()
    for n in sorted(seen):
        for i, k in enumerate(K):
            d, t = smooth_part(k, n - k)
            c = (n - k) // d
            if 2*t > k+2 or not probable_prime(c):
                break
        else:
            i = len(K)
        counts[i] += 1
        if i >= 10:
            print(n, 0, i, flush=True)
    return {"source_points": len(seeds), "bound": bound, "distinct_scaled_n": len(seen),
            "number_of_initial_prime_conditions_passed": dict(sorted(counts.items()))}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    ns = set()
    for path in sys.argv[2:]:
        with open(path) as f:
            ns.update(int(line.split()[0]) for line in f if line.strip())
    print(json.dumps(scan(ns, int(sys.argv[1]))), file=sys.stderr)
