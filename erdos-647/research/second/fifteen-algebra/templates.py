"""Finite reference calculations in the two all-shift support constructions."""
from math import isqrt


BASE = {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24}


def tau(m):
    return sum(1 + (d*d != m) for d in range(1, isqrt(m) + 1) if m % d == 0)


def part19(m):
    factor = 1
    while m % 19 == 0:
        m //= 19
        factor *= 19
    return factor


def main():
    for center in (0, -2):
        shifts = set()
        for h in range(1, 2**14):
            d = h // part19(h) * part19(h - center)
            t = tau(d)
            assert 2*t <= h + 2, (center, h, d, t)
            if 4*t > h + 2:
                shifts.add(h)
        assert shifts == (BASE | ({36} if center == -2 else set()))
        print(f'19-adic center {center:2}: {sorted(shifts)}')


if __name__ == '__main__':
    main()
