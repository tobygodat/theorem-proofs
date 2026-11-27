"""Exact finite checks for the backward divisor-excess record calculation."""

from bisect import bisect_right
from math import isqrt, prod


def primes_up_to(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes((limit - p * p) // p + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def divisor_counts(lo, hi, primes):
    remaining = list(range(lo, hi + 1))
    counts = [1] * len(remaining)
    for p in primes[:bisect_right(primes, isqrt(hi))]:
        for i in range((-lo) % p, len(remaining), p):
            exponent = 0
            while remaining[i] % p == 0:
                remaining[i] //= p
                exponent += 1
            counts[i] *= exponent + 1
    return [count * (1 + (rest > 1)) for count, rest in zip(counts, remaining)]


def lookback(n):
    # The proof in records.md gives tau(u) <= 4*u**(1/3).
    return 4 * (1 << ((n.bit_length() + 2) // 3))


def next_record(w, jump, primes):
    lo = max(1, w - lookback(w))
    hi = w + jump - 1
    counts = divisor_counts(lo, hi, primes)
    assert counts[w - lo] == jump
    previous = max((u + counts[u - lo] for u in range(lo, w)), default=0)
    endpoint = w + jump
    if previous >= endpoint:
        return None
    s = next(u for u in range(w + 1, hi + 1) if u + counts[u - lo] > endpoint)
    return s, endpoint - s


def inspect_endpoint(n, primes):
    lo = max(1, n - lookback(n))
    counts = divisor_counts(lo, n - 1, primes)
    endpoint = n + 2
    for u in range(lo, n):
        g = u + counts[u - lo]
        if g >= endpoint:
            if g == endpoint:
                return u, counts[u - lo]
            break
    return None


def parity_excess(n, primes):
    lo = max(1, n - lookback(n))
    counts = divisor_counts(lo, n - 1, primes)
    return tuple(
        max((m + counts[m - lo] - n, m) for m in range(lo + (parity - lo) % 2, n, 2))
        for parity in (0, 1)
    )


def largest_passing_multiple(d, threshold):
    # An extra prime doubles tau(d), which exceeds the threshold for these pairs.
    primes = [p for p in (2, 3, 5, 7) if d % p == 0]
    possibilities = [(1, 1)]
    for p in primes:
        minimum = 1
        while d % p ** (minimum + 1) == 0:
            minimum += 1
        possibilities = [
            (value * p**exponent, count * (exponent + 1))
            for value, count in possibilities
            for exponent in range(minimum, threshold)
            if count * (exponent + 1) <= threshold
        ]
    return max(value for value, _ in possibilities)


def divisor_pairs(lo, hi):
    counts = [0] * (hi - lo + 1)
    for d in range(1, isqrt(hi) + 1):
        first = max(d * d, lo + (-lo) % d)
        for m in range(first, hi + 1, d):
            counts[m - lo] += 1 if m == d * d else 2
    return counts


def main():
    cutoffs = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    small_primes = primes_up_to(max(cutoffs))
    largest_check = prod(small_primes) + 2 ** len(small_primes)
    primes = primes_up_to(isqrt(largest_check))

    counts = divisor_counts(1, 2000, primes)
    direct = [sum(m % d == 0 for d in range(1, m + 1)) for m in range(1, 2001)]
    assert counts == direct
    excess = dict()
    for n in range(2, 2001):
        excess[n] = max(tau - (n - m) for m, tau in enumerate(direct[:n - 1], 1))
        if n >= 3:
            assert excess[n] == max(excess[n - 1] - 1, direct[n - 2] - 1)
    assert [n for n in range(24, 2001) if excess[n] <= 2] == [24]
    counter = next(n for n in range(25, 1001) if excess[2 * n] < excess[n])
    print("Small recurrence and direct divisor sums agree for 2 <= n <= 2000.")
    print("Doubling counterexample (n, E(n), E(2n)):", counter, excess[counter], excess[2 * counter])
    print("Even-source and odd-source maxima (excess, m)")
    for n in (120, 744864120, 1489728240):
        print(n, *parity_excess(n, primes))
    u = 744864120
    lo = u - lookback(u)
    values = divisor_pairs(lo, u - 1)
    winners = [m for m in range(lo, u) if m + values[m - lo] - u == 104]
    assert winners == [744863840]
    m, = winners
    lifted = divisor_pairs(2 * m, 2 * m)[0]
    print("Unique maximizing source at u, tau(m), tau(2m), doubled excess:",
          m, values[m - lo], lifted, lifted - 2 * (u - m))

    even_shifts = (2, 4, 6, 8, 10, 12)
    pairs = [(2, 4), (4, 8), (4, 12), (2, 6), (12, 36), (6, 18)]
    pairs += [(k, 5 * k) for k in even_shifts[:4]]
    pairs += [(k, 7 * k) for k in even_shifts]
    print("Six even shifts: (k, forced divisor, largest multiple passing)")
    print([(k, d, largest_passing_multiple(d, k + 2)) for k, d in pairs])
    small = [n for n in range(14, 501, 2) if all(direct[n-k-1] <= k+2 for k in even_shifts)]
    assert small == [16, 24, 36, 48, 120]
    print("Passing even n from 14 to 500:", small)
    handoffs = [(m, direct[m-1]) for m in range(211, 224) if m+direct[m-1] > 226]
    assert handoffs == [(216, 16), (220, 12), (222, 8)]
    print("All sources handing off the 210 record before expiry:", handoffs)

    print("Primorials: y, w, tau(w), successor s, reserve w+tau(w)-s")
    for y in cutoffs:
        factors = [p for p in small_primes if p <= y]
        w, jump = prod(factors), 2 ** len(factors)
        pair = next_record(w, jump, primes)
        print(y, w, jump, *(pair or ("not-strict",)))

    print("First three strict records with w+tau(w)-2 = 360360*t in 1 <= t <= 1000")
    found = 0
    for t in range(1, 1001):
        n = 360360 * t
        anchor = inspect_endpoint(n, primes)
        if anchor is None:
            continue
        w, jump = anchor
        pair = next_record(w, jump, primes)
        assert pair is not None and pair[1] >= 3
        print(t, n, w, jump, *pair)
        found += 1
        if found == 3:
            break
    assert found == 3

    n = 177521263920
    lo = n - lookback(n)
    values = divisor_pairs(lo, n - 1)
    assert values == divisor_counts(lo, n - 1, primes)
    first = next(m for m in range(lo, n) if m + values[m - lo] >= n + 2)
    assert first + values[first - lo] == n + 2
    successor, reserve = next_record(first, values[first-lo], primes)
    early = [values[n-k-lo] for k in range(1, 7)]
    failures = [k for k in range(1, n-lo+1) if values[n-k-lo] > k+2]
    print("Endpoint with three ties (n, record, D, successor, reserve):",
          n, first, values[first-lo], successor, reserve)
    print("tau(n-k) for k=1..6, first failure, total failures:", early, failures[0], len(failures))


if __name__ == "__main__":
    main()
