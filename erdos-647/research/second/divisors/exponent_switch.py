"""Switch a divisor of an exponent into two families of primitive prime factors."""

from functools import cache
from math import gcd, prod
from sys import argv

from ray_certificate import factor, PRIMES
from ray_scan import scan


@cache
def ds(n):
    divisors = [1]
    for p, e in factor(n):
        divisors = [d * p**j for d in divisors for j in range(e + 1)]
    return tuple(sorted(divisors))


@cache
def order(p):
    r = p - 1
    for q, e in factor(r):
        while r % q == 0 and pow(2, r // q, p) == 1:
            r //= q
    return r


@cache
def valuation(n, p):
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


@cache
def orders_table(period):
    # All tested odd primes divide the full period cyclotomic product.
    table = {}
    for p in PRIMES[1:]:
        if pow(2, period, p) == 1:
            table.setdefault(order(p), []).append(p)
    return table


@cache
def lower(m, d, period):
    mf = dict(factor(m))
    assert all(p in PRIMES for p in mf)
    t = prod(e + 1 for e in mf.values())
    orders = orders_table(period)
    for h in ds(d):
        primes = orders.get(h, [])
        if not primes and h not in (1, 6):
            # A primitive prime of order h, absent from m and the table.
            t *= 2
        for p in primes:
            base = 1
            power = p
            while pow(2, h, power * p) == 1:
                base += 1
                power *= p
            e = base + valuation(d // h, p)
            v = mf.get(p, 0)
            t = t // (v + 1) * (v + e + 1)
    return t << len(ds(d))


def switch(m, r, period, max_j=200):
    # Pick a short finite prefix to check after proving the infinite tail.
    best = None
    max_order = max((order(p) for p, e in factor(m)), default=1)
    for j in range(max_j + 1):
        for d in ds(gcd(r - j, period)):
            until = j + d * max(d, max_order, 6)
            if best is not None and until >= best[0]:
                break
            bound = (j + 1) * lower(m, d, period)
            if bound > (m << j) + 2:
                best = until, j, d
    return best


def experiment(u, periods):
    m, alive, previous = 45045 * u, [0], 1
    total, tails, exceptions = 0, 0, 0
    for period in periods:
        classes = [r + j * previous for r in alive for j in range(period // previous)]
        if len(classes) > 20000:
            break
        small, cert = scan(m, period, 50000, 440, classes)
        alive = []
        for r in small:
            witness = switch(m, r, period)
            if witness is None:
                alive.append(r)
            else:
                until, j, d = witness
                tails += 1
                exceptions += sum(1 for a in range(r, until + 1, period) if a >= 100)
        total += len(cert)
        print(u, period, "after small", len(small), "after switch", len(alive),
              "tail certificates", tails, "prefix exceptions", exceptions, flush=True)
        if not alive:
            break
        previous = period
    return alive


if __name__ == "__main__":
    periods = [120, 720, 5040, 55440, 720720, 1441440, 4324320, 21621600,
               43243200, 86486400, 259459200, 4410806400, 83805321600]
    for u in map(int, argv[1:] or [323, 391, 453]):
        experiment(u, periods)
