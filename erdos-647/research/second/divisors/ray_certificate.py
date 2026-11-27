"""Generate and independently check a finite covering of unbounded exponent rays."""

import argparse
import hashlib
from collections import Counter
from math import gcd, isqrt, prod

from orbit import primes_to
from ray_scan import scan


PERIODS = (120, 720, 5040, 55440, 720720, 1441440, 4324320)
ODD_BASE = 45045
EXPONENT = 100
PRIMES = (2, 3, 5, 7, 11, 13, *primes_to(50000))


def factor(d):
    factors = []
    for p in PRIMES:
        if p * p > d:
            break
        power = 0
        while d % p == 0:
            power += 1
            d //= p
        if power:
            factors.append((p, power))
    if d > 1:
        factors.append((d, 1))
    return factors


def check_periodic(m, period, residue, k, d):
    fs = factor(d)
    # Every prime used by the search is in the trial-division table.
    assert all(p in PRIME_SET for p, e in fs)
    assert prod(p**e for p, e in fs) == d
    assert 0 < k < m << EXPONENT
    assert k + 2 < 2 * prod(e + 1 for p, e in fs)
    odd = d
    while odd % 2 == 0:
        odd //= 2
    two = d // odd
    assert (1 << EXPONENT) % two == 0 and k % two == 0
    assert (m * pow(2, residue, odd) - k) % odd == 0
    assert m * (pow(2, period, odd) - 1) % odd == 0
    assert d * d + k < m << EXPONENT


def point_witness(n, kmax):
    # Exact valuations make the accumulated d coprime to the remaining factor.
    for k in range(1, min(kmax + 1, n)):
        remainder = n - k
        d, tau = 1, 1
        for p in PRIMES:
            if p * p > remainder:
                break
            if remainder % p:
                continue
            e = 0
            while remainder % p == 0:
                remainder //= p
                d *= p
                e += 1
            tau *= e + 1
            if tau * (1 + (remainder > 1)) > k + 2:
                break
        if tau * (1 + (remainder > 1)) > k + 2:
            assert d * remainder == n - k and gcd(d, remainder) == 1
            assert tau == prod(e + 1 for p, e in factor(d))
            return k, d
    raise ArithmeticError((n, "no point certificate"))


PRIME_SET = frozenset(PRIMES)


def certify(limit):
    digest = hashlib.sha256()
    stages = Counter()
    periodic_count = 0
    finite_count = 0
    largest = 0
    finite_k = 0
    for u in range(1, limit + 1, 2):
        m = ODD_BASE * u
        old, alive = 1, [0]
        for period in PERIODS:
            classes = [r + j * old for r in alive for j in range(period // old)]
            cap, kmax = (10000, 256) if u != 255 else (50000, 440)
            alive, cert = scan(m, period, cap, kmax, classes)
            assert len(classes) == len(set(classes))
            assert sorted(alive + [r for r, k, d in cert]) == sorted(classes)
            for r, k, d in cert:
                check_periodic(m, period, r, k, d)
                digest.update(f"R {u} {period} {r} {k} {d}\n".encode())
                periodic_count += 1
                largest = max(largest, d)
            if not alive:
                stages[period] += 1
                break
            old = period
        else:
            raise ArithmeticError((u, len(alive), "exponent classes survive"))
        for a in range(EXPONENT):
            k, d = point_witness(m << a, 440)
            finite_k = max(finite_k, k)
            digest.update(f"F {u} {a} {k} {d}\n".encode())
            finite_count += 1
    print("odd multipliers", (limit + 1) // 2, "fully covered", dict(stages))
    print("periodic certificates", periodic_count, "max d", largest)
    print("individual certificates", finite_count, "max k", finite_k)
    print("sha256", digest.hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("max_odd_multiplier", nargs="?", default=321, type=int)
    certify(parser.parse_args().max_odd_multiplier)
