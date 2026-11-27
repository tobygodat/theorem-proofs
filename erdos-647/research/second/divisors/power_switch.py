"""Exhaust small coefficient times prime powers near a certified prime tuple."""

from math import isqrt


def iroot(n, degree):
    if degree == 2:
        return isqrt(n)
    x = int(n ** (1 / degree))
    while (x + 1) ** degree <= n:
        x += 1
    while x**degree > n:
        x -= 1
    return x


def nearby(n, h):
    assert n > h * (h + 1)
    hits = []
    for degree in range(2, n.bit_length()):
        if any(degree % p == 0 for p in range(2, isqrt(degree) + 1)):
            continue
        last_base = iroot(n, degree)
        if last_base < 2:
            break
        if h < last_base:
            pairs = ((a, iroot(n // a, degree)) for a in range(1, h + 1))
        else:
            pairs = ((n // z**degree, z) for z in range(2, last_base + 1))
        for a, z in pairs:
            offset = n - a * z**degree
            if 1 <= a <= h and 0 <= offset <= h:
                hits.append((offset, a, z, degree))
    return sorted(hits)


if __name__ == "__main__":
    for n, h in ((77733076741658784646200, 829440), (890482635311625756199800, 1244160)):
        hits = nearby(n, h)
        print(n, h, hits)
