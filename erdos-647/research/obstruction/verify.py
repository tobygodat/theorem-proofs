#!/usr/bin/env python3
"""Exact finite checks for the two local obstructions in obstruction.md."""
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13)
BASE = 360360
OFFSET = 229 * BASE
TAIL = 2**24


def small_divisors(n, primes=SMALL):
    count = 1
    for p in primes:
        factor = 1
        while n % p == 0:
            factor += 1
            n //= p
        count *= factor
    return count


def rough_divisors(n):
    for p in SMALL:
        while n % p == 0:
            n //= p
    return 2 * sum(n % d == 0 for d in range(1, isqrt(n) + 1)) - (isqrt(n) ** 2 == n)


def max_small_divisors(n, i=0, last_exponent=64):
    # Sorting exponents nonincreasingly on increasing primes minimizes the number.
    if i == len(SMALL):
        return 1
    best = 1
    p = SMALL[i]
    for e in range(1, last_exponent + 1):
        n //= p
        if n == 0:
            break
        best = max(best, (e + 1) * max_small_divisors(n, i + 1, e))
    return best


def verify_profile():
    assert gcd(229, BASE) == 1
    assert OFFSET <= 7 * TAIL
    # For k < TAIL the small-prime part has at most this many divisors.
    t = max_small_divisors(OFFSET + TAIL)
    assert t == 768
    # tau(R(k)) tau(R(k+4)) <= sqrt(k+2); this proves the claim when 4*s*s <= k+2.
    # For k >= 4*t*t, this already holds for every k < TAIL.
    last = min(TAIL - 1, 4 * t * t - 1)
    count = 0
    equalities = []
    for k in range(1, last + 1):
        s = small_divisors(OFFSET + k)
        if 4 * s * s <= k + 2:
            continue
        count += 1
        forced = 2 * s * rough_divisors(k) * rough_divisors(k + 4)
        assert forced <= k + 2, (k, forced)
        if forced == k + 2:
            equalities.append(k)
    print(f"profile holds below {TAIL} (directly examined {last} small parts and {count} pairs of rough parts)")
    print(f"equalities among exact rough-part checks: {equalities}")


def verify_shifts():
    # n is a multiple of BASE. Every listed k divides BASE.
    # If an exponent of k is saturated in BASE, n-k may have a larger exponent.
    for k in (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24):
        assert BASE % k == 0 and 4 * small_divisors(k) > k + 2
        movable = [p for p in SMALL if k % p == 0 and (BASE // k) % p != 0]
        q = 7 if not movable or movable == [2] else 11
        assert q % 4 == 3 and (BASE // k) % q == 0
        assert all(pow(p, (q-1)//2, q) == 1 for p in movable)
        # Every small part is k times a power of the unique movable prime.
        assert len(movable) <= 1
        allowed = []
        d = k
        while 2 * small_divisors(d) <= k + 2:
            allowed.append(d)
            if not movable:
                break
            d *= movable[0]
        print(f"k={k:2} allowed small parts {allowed}")


def verify_example():
    n = 15_485_029_560
    primes = SMALL + (17, 19)
    assert n == BASE * 42_971 and gcd(42_971, BASE) == 1
    assert all((n + 4) % p == 0 for p in (17, 19))
    k = 1
    while k**3 < 512 * n:
        assert 2 * small_divisors(n - k, primes) <= k + 2
        k += 1
    assert n - 1 == 563 * 2347 * 11719
    print(f"example n={n} passes at every shift; analytic tail begins at {k}")


if __name__ == '__main__':
    verify_profile()
    verify_shifts()
    verify_example()
