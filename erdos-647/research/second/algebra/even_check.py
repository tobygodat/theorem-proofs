"""Enumerate the bounded exceptional parameters for all even exponents."""
from functools import cache
from math import gcd
from check import divisor_count


tau = cache(divisor_count)


def v2(n):
    return (n & -n).bit_length()-1


def centered_possible(twos):
    possible = {}
    for g in range(2, 100):
        if twos is not None and v2(g) > twos:
            continue
        divisors = [j for j in range(1, g+1) if g % j == 0]
        factor_bound = min(g, 2*len(divisors)-1-int(g % 2 == 0))
        if twos is not None and v2(g) == twos:
            factor_bound = len(divisors)
        if g >= 2*factor_bound+3:
            continue
        b = 2
        while b**(g-1) < 2**(2*factor_bound+2):
            for a in range(1, b):
                if gcd(a, b) != 1:
                    continue
                r = factor_bound
                if (a, b) == (1, 2):
                    r = min(r, len(divisors) + sum(j % 4 == 0 for j in divisors))
                delta = b**g-a**g
                if delta >= 2**(2*r+2):
                    continue
                amax = ((2**(r+1)*tau(delta))**2)//delta**2
                for coeff in range(1, amax+1):
                    k = coeff*delta
                    if 2**r*tau(k) > k+2:
                        possible.setdefault(coeff*a**g, []).append((g, k))
            b += 1
    return possible


def nine_off_center():
    for k in (1,2,3,4,5,6,8,9,10,12,18,20,24,120):
        numerator = 9+k
        g = gcd(numerator,9)
        valuations = []
        for value in (numerator//g,9//g):
            for p in range(2,value+1):
                exponent = 0
                while value%p == 0:
                    exponent += 1
                    value //= p
                if exponent:
                    valuations.append(exponent)
        assert gcd(*valuations) == 1
    checked = 0
    for g in range(3, 256):
        if g % 4 == 0:
            continue
        r = tau(g) if g % 2 == 0 else min(g, 2*tau(g)-1)
        j = 4
        while (2**(r+1)*(j+2))**2 > 2**j:
            j += 1
        if g >= j:
            continue
        b = 3
        while (k := 9*(b**g-1)) < 2**j:
            budget = 2**r*(v2(k+8)+1)*tau(k >> v2(k))
            assert budget <= k+2, (g,b,k,r,budget)
            checked += 1
            b += 2
    print("off-center c=9, v2(d)=1: passed all", checked, "remaining (g,b) pairs")


if __name__ == "__main__":
    nine = {1, 2, 3, 4, 6, 8, 16, 25, 32}
    extra = {5, 7, 10, 12, 14, 24}
    for twos in (1, 2, None):
        possible = centered_possible(twos)
        assert set(possible) == nine | {9} | (extra if twos is None else set())
        assert possible[9] == [(2, 16)]
        if twos is None:
            assert all(possible[c] == [(4,15*c)] for c in extra)
        print("v2(d) =",twos if twos is not None else ">=3 (upper bound)",
              "possible coefficients",sorted(possible))
    for c in extra:
        assert 16*tau(15*c) > 15*c+2
    nine_off_center()
