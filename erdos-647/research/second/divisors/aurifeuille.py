"""Two primitive primes at every order 4s with s odd and s >= 7."""

from functools import cache
from math import gcd, prod
from sys import argv

from exponent_switch import ds, lower, order, orders_table
from ray_certificate import factor
from ray_scan import scan


@cache
def gaussian_norm(d):
    if d % 2:
        real = (1 if d % 8 in (1, 7) else -1) * 2 ** (d // 2)
    elif d % 4 == 2:
        real = 0
    else:
        real = (1 if d % 8 == 0 else -1) * 2 ** (d // 2)
    value = 2**d - 2 * real + 1
    earlier = prod(gaussian_norm(e) for e in ds(d) if e < d)
    assert value % earlier == 0
    return value // earlier


def verify_lemma():
    exceptions = []
    finite = []
    for s in range(1, 4097, 2):
        fs = factor(s)
        phi = prod((p - 1) * p ** (e - 1) for p, e in fs)
        biggest = max([2] + [p for p, e in fs])
        if phi - 25 > biggest.bit_length():
            continue
        x, y = gaussian_norm(s), gaussian_norm(2 * s)
        finite.append(s)
        assert gcd(x, y) == 1
        if min(x, y) <= biggest:
            exceptions.append((s, x, y))
    assert exceptions == [(1, 1, 5), (3, 13, 1), (5, 41, 5)]
    print("Gaussian norm finite check", finite, "exceptions", exceptions)


@cache
def extra_fixed(d, period):
    table = orders_table(period)
    return sum(len(table.get(h, ())) < 2 for h in ds(d) if h % 8 == 4 and h >= 28)


def extra_fresh(d, x, period):
    # x is the residue of t=(a-j)/d modulo period/d.
    two = gcd(period, 8)
    possible = [v for v in range(x % two, 8, two)]
    return min(sum(v * e % 8 == 4 for e in ds(d)) for v in possible)


def switched(m, r, period):
    best = None
    max_order = max((order(p) for p, e in factor(m)), default=1)
    for j in range(201):
        for d in ds(gcd(r - j, period)):
            until = j + d * max(d, max_order, 28)
            if best is not None and until >= best[0]:
                break
            bonus = extra_fixed(d, period) + extra_fresh(d, (r - j) // d, period // d)
            bound = ((j + 1) * lower(m, d, period)) << bonus
            if bound > (m << j) + 2:
                best = until, j, d
    return best


def explore(u):
    from dynamic_rays import PERIODS
    m = 45045 * u
    old, alive = 1, [0]
    for period in PERIODS:
        classes = [r + j * old for r in alive for j in range(period // old)]
        if len(classes) > 20000:
            break
        small, cert = scan(m, period, 50000, 440, classes)
        alive = [r for r in small if switched(m, r, period) is None]
        print(u, period, len(small), len(alive), alive[:3], flush=True)
        if not alive:
            break
        old = period


if __name__ == "__main__":
    verify_lemma()
    for u in map(int, argv[1:]):
        explore(u)
