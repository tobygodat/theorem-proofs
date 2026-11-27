"""Recheck three selected shifts in the prior archive and reproduce the exponents."""

import gzip
import json
import math
from collections import Counter

from finite import ROOT, certify, whole


def check_local_roots():
    primes = (5, 7, 11, 13)
    shifts = (1, 20, 21, 22)
    period = math.prod(primes)
    roots = {p: {h % p for h in shifts} for p in primes}
    base = [n for n in range(period) if all(n % p not in roots[p] for p in primes)]
    assert len(base) == math.prod(p - len(roots[p]) for p in primes)
    for k in range(14, 36):
        for divisor in (1, 5, 7, 55, 143):
            actual = sum(
                n % divisor == k % divisor and
                all(n % p != k % p for p in primes if p <= 11 and divisor % p)
                for n in base
            )
            predicted = 1
            for p in primes:
                if divisor % p == 0:
                    predicted *= int(k % p not in roots[p])
                else:
                    extra = {k % p} if p <= 11 else set()
                    predicted *= p - len(roots[p] | extra)
            assert actual == predicted


def check_divisor_truncation():
    bound = 2048
    factorizations = [()] + [certify.prime_powers(n) for n in range(1, bound + 1)]
    for v in (1, 2, 3, 4):
        denominator = 2 ** (v + 2)
        mass = [0] * (bound + 1)
        for d in range(1, bound + 1):
            weight = math.prod((e + 1) ** v - e ** v for _, e in factorizations[d])
            for m in range(d, bound + 1, d):
                if d ** denominator <= m ** (denominator - 1):
                    mass[m] += weight
        for m in range(1, bound + 1):
            assert (denominator - 1) * mass[m] >= certify.tau(factorizations[m]) ** v


def selected_shift(doc, k, small_primes, proven):
    m = doc["n"] - k
    partial = 1
    for p in small_primes:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            partial *= e + 1
    rough_factors = doc["factors"].get(str(k))
    if rough_factors is None:
        maximum_omega = 0
        while (whole.B + 1) ** (maximum_omega + 1) <= m:
            maximum_omega += 1
        assert partial * 2 ** maximum_omega <= k + 2
        return False
    assert len(rough_factors) == len({p for p, _ in rough_factors})
    assert all(p in proven and p > whole.B and e > 0 for p, e in rough_factors)
    assert math.prod(p ** e for p, e in rough_factors) == m
    return partial * certify.tau(rough_factors) > k + 2


def old_sample():
    path = ROOT.parent.parent / "construction/results/whole.jsonl.gz"
    small_primes = certify.primes_to(whole.B)
    hits = Counter()
    endpoints = set()
    with gzip.open(path, "rt") as archive:
        for line in archive:
            doc = json.loads(line)
            assert doc["n"] > 10**22 and doc["n"] not in endpoints
            assert doc["small_prime_bound"] == whole.B
            endpoints.add(doc["n"])
            certify.check({"primes": doc["primes"], "cases": []})
            proven = {2} | set(map(int, doc["primes"]))
            failed = tuple(k for k in (18, 24, 120) if selected_shift(doc, k, small_primes, proven))
            hits[failed] += 1
    return endpoints, hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    a, b = 1., 3.
    for _ in range(64):
        s = (a + b) / 2
        if (s - 1) * 2**s * math.log(2) - 2**s + 1 < 0:
            a = s
        else:
            b = s
    alpha = (2**s - 1) / (s - 1)
    t = 2 / math.log(2)
    d = t * math.log(t) - t + 1
    check_local_roots()
    check_divisor_truncation()
    endpoints, hits = old_sample()
    new = json.loads((ROOT / "finite.json").read_text())["candidates"]
    assert not endpoints.intersection(row["n"] for row in new)
    print("s, alpha, b*, d(2), 2-d(2)", s, alpha, 1 / (2 * (s - 1)), d, 2 - d)
    t1 = 1 / math.log(2)
    remaining_mean = 4 / 5
    rare_rate = t1 * math.log(t1 / remaining_mean) - t1 + remaining_mean
    assert t1 * math.log(t1) - t1 + 1 < 1 / 5 < rare_rate
    print("rare-block exponent and one-shift saving", 1 / 5, rare_rate)
    print("local residue identities and truncated divisor weights verified")
    print("prior distinct endpoints", len(endpoints))
    print("candidate counts by exact failure subset of (18, 24, 120)")
    for subset, count in sorted(hits.items()):
        print(subset, count)
    assert hits[()] == 0 and all(hits[(k,)] for k in (18, 24, 120))
