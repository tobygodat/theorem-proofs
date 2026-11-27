"""Exact finite checks accompanying erdos647.md. Run with Python 3."""

from collections import Counter
import csv
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, lcm, prod
from pathlib import Path


def divisors_up_to(limit):
    tau = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for m in range(d, limit + 1, d):
            tau[m] += 1
    return tau


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def check_sieve(h, primes):
    assert all(is_prime(p) and p > h for p in primes)
    period = prod(primes)
    z = [sum(1 <= n % p <= h for p in primes) for n in range(period)]
    histogram = Counter(z)
    independent = [Fraction(1)]
    for p in primes:
        hit = Fraction(h, p)
        updated = [Fraction(0)] * (len(independent) + 1)
        for s, mass in enumerate(independent):
            updated[s] += (1 - hit) * mass
            updated[s + 1] += hit * mass
        independent = updated
    assert all(histogram[s] == prob * period for s, prob in enumerate(independent))

    offset, length = 2 * period + 17, period // 3 + 1
    sample = Counter(z[n % period] for n in range(offset, offset + length))
    for j in range(1, len(primes) + 1):
        moment = sum(count * comb(s, j) for s, count in sample.items())
        expected = sum(prob * comb(s, j) for s, prob in enumerate(independent))
        assert abs(moment - length * expected) <= comb(len(primes), j) * h**j

    for weight in (Fraction(1, 2), Fraction(2, 3)):
        for r in (2, 4, 6):
            for s in range(len(primes) + 4):
                partial = sum((-weight) ** j * comb(s, j) for j in range(r + 1))
                excess = partial - (1 - weight) ** s
                assert 0 <= excess <= weight ** (r + 1) * comb(s, r + 1)
    print(f"H={h}, primes={primes}, full CRT period={period}: "
          f"exact distribution, truncated polynomials, interval errors pass")


def check_arithmetic():
    x = 12_000
    tau = divisors_up_to(x)
    for n in range(11, x + 1):
        two_shifts = tau[n - 1] <= 3 and tau[n - 2] <= 4
        sophie_pair = n % 2 == 0 and is_prime(n // 2 - 1) and is_prime(n - 1)
        assert two_shifts == sophie_pair
    print(f"Two-shift characterization checked for 11 <= n <= {x}")

    bad_at = []
    for n in range(25, x + 1):
        bad_at.append(next((k for k in range(1, n) if tau[n - k] > k + 2), None))
    for k in (1, 2, 3, 4, 6, 10, 20, 50, 100):
        missed = sum(first is not None and first > k for first in bad_at)
        tail_allowance = sum(max(t - k - 3, 0) for t in tau[1:x])
        assert missed <= tail_allowance
    print(f"Positive-part tail bound checked at 9 prefix lengths through {x}")

    modulus = 1
    prime_count = 0
    for k in range(1, 501):
        modulus = lcm(modulus, k)
        prime_count += is_prime(k)
        n = ((25 + modulus - 1) // modulus) * modulus
        assert gcd(n, modulus) == modulus
        assert (k + 4) ** 6 <= 139**6 * (n - k - 1)
        if k >= 16:
            assert modulus // 2 <= n - k - 1 and 2**prime_count > 2 * k
    print("R1 at the first unchecked shift checked for 1 <= K <= 500, "
          "using the least multiple above 24 at every K")


def audit_progression(first, step, k, d):
    assert first > k and step % d == 0 and (first - k) % d == 0
    # Once n-k > d^2, pairing b with (n-k)/b for b | d proves the bound.
    tau_d = sum(2 - (j * j == d) for j in range(1, isqrt(d) + 1) if d % j == 0)
    assert 2 * tau_d > k + 2
    small = range(first, k + d * d + 1, step)
    for n in small:
        remaining, lower = n - k, 1
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
            e = 0
            while remaining % p == 0:
                remaining //= p
                e += 1
            lower *= e + 1
        lower *= 1 + (remaining > 1)
        assert lower > k + 2
    return len(small)


def check_extra_rows():
    base, period = 360360, 215441
    checked = 0
    with Path(__file__).with_name("extra_classes.csv").open() as source:
        rows = list(csv.DictReader(source))
    assert len(rows) == 57 and len({r["n_over_360360_mod_215441"] for r in rows}) == 57
    for row in rows:
        t = int(row["n_over_360360_mod_215441"])
        first = base * (t or period)
        for p in (17, 19, 23, 29):
            assert first % p == int(row[f"n_mod_{p}"])
        checked += audit_progression(first, base * period, int(row["shift"]), int(row["divisor"]))
    print(f"All 57 extra rows passed independent divisor pairing and "
          f"trial division on {checked:,} terms below the pairing thresholds")
    split = {0: (16, 272), 16: (16, 272), 8: (8, 32), 24: (152, 32 * period)}
    total = 0
    for j in range(4):
        first = base * (60268 + period * j)
        k, d = split[first % 32]
        total += audit_progression(first, 4 * base * period, k, d)
    print(f"The 58th class passed four mod-32 checks and {total} direct factorizations")


def check_profiles():
    q, period = 360360, 17 * 19
    powers = ((2, 3), (3, 2), (5, 1), (7, 1), (11, 1), (13, 1), (17, 1), (19, 1))
    tau_d = {}
    for es in product(*(range(e + 1) for _, e in powers)):
        d = prod(p**e for (p, _), e in zip(powers, es))
        tau_d[d] = prod(e + 1 for e in es)
    modulus = q * period
    pairs = []
    for t in range(period):
        if all(2 * tau_d[gcd(modulus, q * t - k)] <= k + 2
               for k in range(1, 2 * tau_d[modulus] - 2)):
            pairs.append((q * t % 17, q * t % 19))
    assert len(pairs) == 41

    cutoff = 2**15
    tau = divisors_up_to(cutoff - 1)
    val = {}
    for p in (2, 17, 19):
        vp = [0] * (cutoff + 20)
        for m in range(p, len(vp), p):
            vp[m] = 1 + vp[m // p]
        val[p] = vp
    for k in range(1, cutoff):
        rest = tau[k] // prod(1 + val[p][k] for p in val)
        base = rest * (1 + val[2][k + 8])
        for a, b in pairs:
            c17 = a - 17 if a else 0
            c19 = b - 19 if b else 0
            exact = base * (1 + val[17][k - c17]) * (1 + val[19][k - c19])
            assert 2 * exact <= k + 2
    print(f"All 41 local profiles satisfy every shift 1 <= k < {cutoff:,}; "
          "the analytic bound covers the rest")


if __name__ == "__main__":
    check_sieve(2, (3, 5, 7, 11, 13))
    check_sieve(4, (5, 7, 11, 13))
    check_sieve(7, (11, 13, 17, 19))
    check_arithmetic()
    check_extra_rows()
    check_profiles()
