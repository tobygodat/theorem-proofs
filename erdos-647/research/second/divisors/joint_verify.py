"""Independently verify exact cutoffs by factoring each n-k up to the cutoff."""

import json
import math
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent


def primes_through(limit):
    prime = bytearray([1]) * (limit + 1)
    prime[:2] = bytes(2)
    for p in range(2, math.isqrt(limit) + 1):
        if prime[p]:
            prime[p*p::p] = bytes((limit - p*p) // p + 1)
    return (p for p in range(2, limit + 1) if prime[p])


def exact_hits(n, cutoff):
    last = 2 * cutoff - 3
    residual = [abs(n - k) for k in range(last + 1)]
    smooth_tau = [1] * (last + 1)
    factors = [[] for _ in range(last + 1)]
    for p in primes_through(cutoff):
        for k in range(n % p or p, last + 1, p):
            v = residual[k]
            if not v:
                continue
            e = 0
            while v % p == 0:
                v //= p
                e += 1
            residual[k] = v
            smooth_tau[k] *= e + 1
            factors[k].append((p, e))
    result = []
    for k in range(1, last + 1):
        need = k // 2 + 2
        if k == n:
            if need <= cutoff:
                result.append((need, k))
            continue
        if smooth_tau[k] < need:
            continue
        small = [1]
        for p, e in factors[k]:
            power = 1
            next_divisors = []
            for _ in range(e):
                power *= p
                next_divisors.extend(d * power for d in small if d * power <= cutoff)
            small.extend(next_divisors)
        if len(small) >= need:
            small.sort()
            result.append((small[need - 1], k))
    if not result:
        return None
    first_d = min(d for d, k in result)
    return first_d, sorted(k for d, k in result if d == first_d)


def force():
    L = 1
    for p in (2, 2, 2, 3, 3, 5, 7, 11, 13):
        modulus = L * p
        divisors = [x for x in range(1, math.isqrt(modulus) + 1) if modulus % x == 0]
        divisors = sorted(set(divisors) | {modulus // x for x in divisors})
        first = []
        for r in range(1, p):
            hits = []
            for k in range(1, 2 * len(divisors) - 2):
                ds = [d for d in divisors if (L * r - k) % d == 0]
                need = k // 2 + 2
                if len(ds) >= need:
                    hits.append(ds[need - 1])
            first.append(min(hits))
        print("force", L, modulus, "cutoffs by nonzero residue", first)
        L = modulus


def main():
    force()
    controls = [json.loads(line) for line in (HERE / "joint-controls.jsonl").read_text().splitlines()]
    for row in controls:
        assert exact_hits(row["n"], row["first_D"]) == (row["first_D"], row["shifts"])
    print("independently verified controls", len(controls))
    checked = set()
    records = []
    unrestricted = ("joint-dense.log", *(f"joint-prog-{i}.log" for i in (1, 2, 3, 4)))
    for path in (*unrestricted,
                 "joint-nonzero.log", "joint-primorial-pilot.log", "joint-primorial-41.log",
                 "joint-grid.log", "joint-large-moduli.log", "joint-height.log"):
        if not (HERE / path).exists():
            continue
        is_record = path in unrestricted
        for line in (HERE / path).read_text().splitlines():
            words = line.split()
            if len(words) != 3 or not all(x.isdigit() for x in words):
                continue
            n, d, k = map(int, words)
            if (n, d) not in checked:
                hit = exact_hits(n, d)
                assert hit is not None and hit[0] == d and k in hit[1], (n, d, k, hit)
                checked.add((n, d))
            if is_record:
                records.append((n, d))
    assert all(n1 < n2 and d1 < d2 for (n1, d1), (n2, d2) in zip(records, records[1:]))
    print("independently verified distinct record and test endpoints", len(checked))
    print("unrestricted records strictly increasing", len(records))
    ratio, n, d = max((Fraction((d - 1)**2, n), n, d - 1) for n, d in records)
    print("maximum D^2/n through 10^18", ratio, "at n", n, "D", d)


if __name__ == "__main__":
    main()
