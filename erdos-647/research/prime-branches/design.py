"""Rank disjoint CRT progressions for the shift-120 branch. Standard library."""
import argparse
import itertools
import math

K = (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24)
EXTRA = 120
D = (1, 2, 3, 4, 5, 6, 16, 9, 10, 12, 18, 100, 96)
PRIMES = (17, 19, 23, 29, 31, 37, 41)
BASE_CLASSES = ((248, 256), (0, 27), (95, 125), (0, 7), (0, 11), (0, 13))


def crt(parts):
    mod = math.prod(p for _, p in parts)
    return sum(r * (mod // p) * pow(mod // p, -1, p) for r, p in parts) % mod, mod


def forced_tau(k, parts):
    """Divisor count guaranteed by the fixed prime powers at this shift."""
    v = 1
    for a, power in parts:
        p = next(p for p in (2, 3, 5, 7, 11, 13) + PRIMES if power % p == 0)
        d = math.gcd(k - a, power)
        e = 0
        while d % p == 0:
            d //= p
            e += 1
        v *= e + 1
    return v


def progressions(bound, width=256):
    # A beam keeps classes with small forced divisor contributions at tight shifts.
    # Prefer putting a small prime in an already generous budget.
    top = 240
    other = [k for k in range(1, top + 1) if k not in (*K, EXTRA)]
    weights = [(1 + k / 180) ** -1 for k in other]
    floors = [forced_tau(k, BASE_CLASSES) for k in other]
    def cost(k, divisors):
        # Rates are only for ordering. Near budgets of 2, 4, 8, ... a new
        # forced divisor typically costs the cofactor one prime factor.
        return (divisors / (k + 2)) ** 1.4
    beam = [(0, (), floors)]
    for p in PRIMES:
        if p > bound:
            break
        targets = {k % p for k in (*K, EXTRA)}
        buckets = [[i for i, k in enumerate(other) if k % p == r] for r in range(p)]
        proposals = []
        for score, rs, values in beam:
            for r in range(p):
                if r in targets:
                    continue
                bucket = buckets[r]
                if any(4 * values[i] > other[i] + 2 for i in bucket):
                    continue
                delta = sum(weights[i] * (cost(other[i], 2 * values[i]) - cost(other[i], values[i]))
                            for i in bucket)
                proposals.append((score + delta, rs + (r,), values, bucket))
        beam = []
        for score, rs, values, bucket in sorted(proposals, key=lambda x: (x[0], x[1]))[:width]:
            updated = values.copy()
            for i in bucket:
                updated[i] *= 2
            beam.append((score, rs, updated))
    primes = tuple(p for p in PRIMES if p <= bound)
    for _, rs, _ in beam:
        yield crt(BASE_CLASSES + tuple(zip(rs, primes)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("bound", type=int, choices=PRIMES)
    ap.add_argument("width", type=int)
    ap.add_argument("low", type=int)
    ap.add_argument("high", type=int)
    ap.add_argument("--skip", type=int, default=0)
    ap.add_argument("--take", type=int)
    args = ap.parse_args()
    for r, m in itertools.islice(progressions(args.bound, args.width), args.skip,
                                  None if args.take is None else args.skip + args.take):
        start = max(0, -((r - args.low) // m))
        stop = (args.high - r) // m + 1
        if start < stop:
            print(m, r, start, stop - start)
