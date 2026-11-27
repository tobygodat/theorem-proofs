"""Choose exponent periods separately for the small number of remaining classes."""

from functools import cache
from hashlib import sha256
from sys import argv

from dynamic_rays import check_switch, point
from exponent_switch import lower, switch
from ray_certificate import EXPONENT, check_periodic
from ray_scan import scan


@cache
def followers(m, T, r, multiplier):
    U = T * multiplier
    candidates = [r + i * T for i in range(multiplier)]
    small, modular = scan(m, U, 50000, 440, candidates)
    remaining, switched = [], []
    for s in small:
        witness = switch(m, s, U)
        if witness is None:
            remaining.append(s)
        else:
            switched.append((s, *witness))
    return tuple(remaining), tuple(modular), tuple(switched)


def solve(u, limit_nodes=150):
    m = 45045 * u
    nodes = [(1, 0)]
    rejected = []
    handled = 0
    digest = sha256()
    counts = [0, 0, 0]
    alternatives = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59)
    while nodes and handled < limit_nodes:
        T, r = nodes.pop()
        options = (120,) if T == 1 else ((6,) if T == 120 else alternatives)
        best = None
        for q in options:
            rem, mod, switched = followers(m, T, r, q)
            row = len(rem), -q, q, rem, mod, switched
            if best is None or row[:2] < best[:2]:
                best = row
            if not rem:
                break
        remaining_count, _, q, remaining, mod, switched = best
        U = T * q
        assert sorted(remaining + tuple(x[0] for x in mod) + tuple(x[0] for x in switched)) == [r + i*T for i in range(q)]
        for s, k, d in mod:
            check_periodic(m, U, s, k, d)
            digest.update(f"M {U} {s} {k} {d}\n".encode())
            counts[0] += 1
        for s, until, j, d in switched:
            check_switch(m, U, s, until, j, d, lower(m, d, U))
            digest.update(f"S {U} {s} {until} {j} {d}\n".encode())
            counts[1] += 1
            for a in range(s, until + 1, U):
                if a >= EXPONENT:
                    k, divisor = point(m, a)
                    digest.update(f"F {a} {k} {divisor}\n".encode())
                    counts[2] += 1
        handled += 1
        if remaining and U.bit_length() > 70:
            rejected.extend((U, s) for s in remaining)
        else:
            nodes.extend((U, s) for s in remaining)
        if handled % 20 == 0:
            print("progress", u, handled, len(nodes), len(rejected), flush=True)
    for a in range(EXPONENT):
        k, d = point(m, a)
        digest.update(f"F {a} {k} {d}\n".encode())
    print("adaptive", u, handled, counts, "uncovered", len(nodes) + len(rejected), digest.hexdigest(), flush=True)
    return nodes + rejected


if __name__ == "__main__":
    for u in map(int, argv[1:]):
        solve(u)
