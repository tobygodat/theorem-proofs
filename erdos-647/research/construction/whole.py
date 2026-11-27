"""Classify all shifts k for one n, then independently replay the certificate.

    python3 whole.py n > full.json
    python3 whole.py --check full.json
"""
import bisect
import json
from math import prod
import sys

from certify import certify_prime, check, max_tau, prime_powers, primes_to, tau

B = 65_521


def ambiguous(n):
    ceiling = max_tau(n)
    end = min(n - 1, ceiling - 3)
    # For k >= ceiling - 2, the global divisor ceiling suffices.
    cof = [n - k for k in range(end + 1)]
    smooth_tau = [1] * (end + 1)
    for p in primes_to(B):
        pos = n % p or p
        for k in range(pos, end + 1, p):
            x = cof[k]
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            assert e
            cof[k] = x
            smooth_tau[k] *= e + 1
    powers = [1]
    while powers[-1] <= n:
        powers.append(powers[-1] * (B + 1))
    uncertain = {}
    for k in range(1, end + 1):
        # All remaining prime factors exceed B. An integer with s prime
        # factors counted with multiplicity has at most 2^s divisors.
        s = bisect.bisect_right(powers, cof[k]) - 1
        if (smooth_tau[k] << s) > k + 2:
            uncertain[k] = (smooth_tau[k], cof[k])
    return ceiling, uncertain


def make(n):
    assert n > 24
    ceiling, uncertain = ambiguous(n)
    doc = {"n": n, "ceiling": ceiling, "small_prime_bound": B,
           "factors": {}, "primes": {}}
    for k, (_, c) in uncertain.items():
        f = prime_powers(c)
        for p, _ in f:
            certify_prime(p, doc["primes"])
        doc["factors"][str(k)] = f
    return doc


def replay(doc):
    assert doc["small_prime_bound"] == B and doc["n"] > 24
    check({"primes": doc["primes"], "cases": []})
    proven = {2} | set(map(int, doc["primes"]))
    n = doc["n"]
    ceiling, uncertain = ambiguous(n)
    assert ceiling == doc["ceiling"]
    assert set(uncertain) == set(map(int, doc["factors"]))
    failures = []
    for k, (t, c) in uncertain.items():
        f = doc["factors"][str(k)]
        assert len(f) == len(set(p for p, _ in f))
        assert all(p in proven and p > B and e > 0 for p, e in f)
        assert prod(p ** e for p, e in f) == c
        value = t * tau(f)
        if value > k + 2:
            failures.append([k, value])
    return {"n": n, "max_tau_through_n": ceiling, "remaining_factorizations": len(uncertain),
            "count_of_violations": len(failures), "violations_k_and_tau": failures,
            "max_tau_minus_k_among_violations": max((t - k for k, t in failures), default=None)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    if sys.argv[1] == "--check":
        with open(sys.argv[2]) as file:
            print(json.dumps(replay(json.load(file))))
    else:
        result = make(int(sys.argv[1]))
        print(json.dumps(replay(result)), file=sys.stderr)
        print(json.dumps(result, separators=(",", ":")))
