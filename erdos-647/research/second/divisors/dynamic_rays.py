"""Certify all pointwise ray exclusions, including the finite prefixes."""

from collections import Counter
from functools import cache
from hashlib import sha256
from math import gcd, prod
from sys import argv

from exponent_switch import ds, lower, order, switch
from ray_certificate import EXPONENT, PRIMES, check_periodic, factor, point_witness
from ray_scan import scan


PERIODS = (120, 720, 5040, 55440, 720720, 1441440, 4324320, 21621600,
           43243200, 86486400, 259459200, 4410806400, 83805321600)


@cache
def modulus(p):
    q = p
    while q * p <= 2**32:
        q *= p
    return q


def point(m, a):
    if a < EXPONENT:
        return point_witness(m << a, 64)
    kmax = 80
    counts = [(k & -k).bit_length() for k in range(1, kmax + 1)]
    divisors = [k & -k for k in range(1, kmax + 1)]
    for p in PRIMES[1:]:
        q = modulus(p)
        residue = m * pow(2, a, q) % q
        for k in range(residue % p or p, kmax + 1, p):
            v, x, power = 0, (residue - k) % q, q
            while power > 1 and x % p == 0:
                v += 1
                x //= p
                power //= p
            counts[k - 1] *= v + 1
            divisors[k - 1] *= p**v
            d = divisors[k - 1]
            if 2 * counts[k - 1] <= k + 2 or ((d * d + k) // m).bit_length() > a:
                continue
            assert (m * pow(2, a, d) - k) % d == 0
            assert 2 * prod(e + 1 for p, e in factor(d)) > k + 2
            return k, d
    raise ArithmeticError((m, a, "no point witness"))


@cache
def independent_lower(m, d, enhanced=False):
    # Every cyclotomic order 1<h|d other than 6 contributes a prime.
    # For an order with known primes, count their valuations by direct powers.
    mf = dict(factor(m))
    divisors = ds(d)
    orders = {h: 1 + int(enhanced and h % 8 == 4 and h >= 28)
              for h in divisors if h not in (1, 6)}
    npr = 1
    for p in PRIMES[1:]:
        if p not in mf and pow(2, d, p) != 1:
            continue
        initial = mf.pop(p, 0)
        v, q = 0, p
        while pow(2, d, q) == 1:
            v += 1
            q *= p
        npr *= initial + v + 1
        if v:
            h = order(p)
            if orders.get(h, 0):
                orders[h] -= 1
    assert not mf
    return npr << (sum(orders.values()) + len(divisors))


def check_switch(m, period, r, until, j, d, lower_bound, enhanced=False):
    assert period % d == (r - j) % d == 0
    assert until >= j + d * max(28 if enhanced else 6, d, *(order(p) for p, e in factor(m)))
    fresh = 0
    if enhanced:
        residues = [(r - j) // d + i * (period // d) for i in range(8)]
        fresh = min(sum((v * e) % 8 == 4 for e in ds(d)) for v in residues)
    assert lower_bound == independent_lower(m, d, enhanced) << fresh
    assert (j + 1) * lower_bound > (m << j) + 2


def run(first, last, enhanced=False):
    if enhanced:
        from aurifeuille import extra_fixed, extra_fresh, switched, verify_lemma
        verify_lemma()
    counts, stages, digest = Counter(), Counter(), sha256()
    open_rays = []
    for u in range(first, last + 1, 2):
        m, alive, previous = 45045 * u, [0], 1
        for period in PERIODS:
            if len(alive) * (period // previous) > 20000:
                break
            classes = [r + j * previous for r in alive for j in range(period // previous)]
            small, cert = scan(m, period, 50000, 440, classes)
            assert len(classes) == len(set(classes))
            assert sorted(small + [r for r, k, d in cert]) == sorted(classes)
            for r, k, d in cert:
                check_periodic(m, period, r, k, d)
                digest.update(f"M {u} {period} {r} {k} {d}\n".encode())
                counts["periodic"] += 1
            alive = []
            for r in small:
                witness = switched(m, r, period) if enhanced else switch(m, r, period)
                if witness is None:
                    alive.append(r)
                    continue
                until, j, d = witness
                bound = lower(m, d, period)
                if enhanced:
                    bound <<= extra_fixed(d, period) + extra_fresh(d, (r - j) // d, period // d)
                check_switch(m, period, r, until, j, d, bound, enhanced)
                digest.update(f"S {u} {period} {r} {until} {j} {d}\n".encode())
                counts["switched"] += 1
                for a in range(r, until + 1, period):
                    if a < EXPONENT:
                        continue
                    k, dv = point(m, a)
                    digest.update(f"F {u} {a} {k} {dv}\n".encode())
                    counts["switched prefix"] += 1
            if not alive:
                stages[period] += 1
                break
            previous = period
        if alive:
            open_rays.append((u, previous, len(alive), alive[:8]))
            print("survivor", open_rays[-1], flush=True)
        else:
            for a in range(EXPONENT):
                k, d = point(m, a)
                digest.update(f"F {u} {a} {k} {d}\n".encode())
                counts["small exponent"] += 1
        if u % 100 == 99:
            print("through", u, "unresolved", len(open_rays), "certificates", dict(counts), flush=True)
        # d is period-dependent only inside lower()'s lookup and independent verification.
        independent_lower.cache_clear()
        lower.cache_clear()
    print("interval", first, last, "closed stages", dict(stages), "remaining", open_rays)
    print("certificates", dict(counts), "sha256", digest.hexdigest())


if __name__ == "__main__":
    run(int(argv[1]) if len(argv) > 1 else 1, int(argv[2]) if len(argv) > 2 else 499,
        len(argv) > 3 and argv[3] == "aurif")
