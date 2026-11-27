"""Factor the first shifts, producing exact Lucas certificates for the supplied prefixes.

Usage: python3 certify.py search_outputs.txt ... > checks.json
       python3 certify.py --check checks.json
The checker only uses integer arithmetic, gcd and modular exponentiation.
"""

import json
import math
import random
import sys
from collections import Counter
from functools import cache


def primes_to(n):
    return [p for p in range(2, n + 1)
            if all(p % j for j in range(2, math.isqrt(p) + 1))]


SMALL = primes_to(997)


def probable_prime(n):
    """Only used to suggest a certificate. No positive result is trusted."""
    if n < 2:
        return False
    for p in SMALL[:12]:
        if n % p == 0:
            return n == p
    odd = n - 1
    shifts = 0
    while odd % 2 == 0:
        odd //= 2
        shifts += 1
    for a in SMALL[:12]:
        v = pow(a, odd, n)
        if v == 1 or v == n - 1:
            continue
        for _ in range(shifts - 1):
            v = v * v % n
            if v == n - 1:
                break
        else:
            return False
    return True


def split(n):
    square = math.isqrt(n)
    if square * square == n:
        return square
    rng = random.Random(n)
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        size = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(size):
                y = (y * y + c) % n
            for k in range(0, size, 128):
                old_y = y
                product = 1
                for _ in range(min(128, size - k)):
                    y = (y * y + c) % n
                    product = product * (x - y) % n
                g = math.gcd(product, n)
                if g != 1:
                    break
            size *= 2
        if g == n:
            while True:
                old_y = (old_y * old_y + c) % n
                g = math.gcd(x - old_y, n)
                if g != 1:
                    break
        if g < n:
            return g


@cache
def factors(n):
    remaining = n
    found = []
    for p in SMALL:
        if p * p > remaining:
            break
        while remaining % p == 0:
            found.append(p)
            remaining //= p
    if remaining > 1:
        if probable_prime(remaining):
            found.append(remaining)
        else:
            f = split(remaining)
            found.extend(factors(f))
            found.extend(factors(remaining // f))
    return tuple(sorted(found))


def prime_powers(n):
    return sorted(Counter(factors(n)).items())


def tau(factorization):
    return math.prod(e + 1 for _, e in factorization)


def max_tau(x):
    """Use the smallest prime support and nonincreasing exponents."""
    def visit(i, product, divisors, max_e):
        best = divisors
        for e in range(1, max_e + 1):
            product *= SMALL[i]
            if product > x:
                break
            best = max(best, visit(i + 1, product, divisors * (e + 1), e))
        return best
    return visit(0, 1, 1, x.bit_length())


def shifts(n):
    limit = min(n - 1, max_tau(n) - 2)
    rows = []
    for k in range(1, limit + 1):
        f = prime_powers(n - k)
        rows.append(f)
        if tau(f) > k + 2:
            break
    return rows


def certify_prime(p, certs):
    if p == 2 or str(p) in certs:
        return
    f = prime_powers(p - 1)
    for q, _ in f:
        certify_prime(q, certs)
    entries = []
    for q, e in f:
        for a in range(2, min(1000, p)):
            if pow(a, p - 1, p) == 1 and math.gcd(pow(a, (p - 1) // q, p) - 1, p) == 1:
                entries.append([q, e, a])
                break
        else:
            raise ValueError(f"no Lucas witness found for {p} and factor {q}")
    certs[str(p)] = entries


def check(doc):
    certs = doc["primes"]
    proven = {2}
    for p in sorted(map(int, certs)):
        rows = certs[str(p)]
        assert p > 2 and len({q for q, _, _ in rows}) == len(rows)
        assert math.prod(q ** e for q, e, _ in rows) == p - 1
        for q, e, a in rows:
            assert q in proven and e >= 1
            assert pow(a, p - 1, p) == 1
            assert math.gcd(pow(a, (p - 1) // q, p) - 1, p) == 1
        proven.add(p)
    outcome = []
    for entry in doc["cases"]:
        n = entry["n"]
        assert n > 24
        stop = entry["first_failure"]
        rows = entry["shifts"]
        if stop is None:
            assert len(rows) >= min(n - 1, max_tau(n) - 2)
        else:
            assert stop == len(rows) and 1 <= stop < n
        for k, f in enumerate(rows, start=1):
            assert len({p for p, _ in f}) == len(f)
            assert all(p in proven and e >= 1 for p, e in f)
            assert math.prod(p ** e for p, e in f) == n - k
            assert (tau(f) > k + 2) == (k == stop)
        outcome.append((n, stop))
    return outcome


def main():
    if not __debug__:
        raise RuntimeError("run without Python's -O, the checker uses assertions")
    if sys.argv[1] == "--check":
        with open(sys.argv[2]) as file:
            outcome = check(json.load(file))
        counts = Counter(k for _, k in outcome)
        print(json.dumps({"verified": len(outcome), "first_failure_histogram": dict(counts),
                          "deepest": sorted(outcome, key=lambda r: (r[1] is None, r[1] or 0), reverse=True)[:3]}))
        return
    selected = set()
    for path in sys.argv[1:]:
        with open(path) as file:
            selected.update(int(row.split()[0]) for row in file if row.strip())
    doc = {"cases": [], "primes": {}}
    for n in sorted(selected):
        rows = shifts(n)
        stop = len(rows) if rows and tau(rows[-1]) > len(rows) + 2 else None
        for f in rows:
            for p, _ in f:
                certify_prime(p, doc["primes"])
        doc["cases"].append({"n": n, "first_failure": stop, "shifts": rows})
        print(f"{n} first_failure {stop}", file=sys.stderr, flush=True)
    check(doc)
    print(json.dumps(doc, separators=(",", ":")))


if __name__ == "__main__":
    main()
