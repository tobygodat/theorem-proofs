"""The first possible truncated rejection after all compulsory rows pass."""

from math import gcd, lcm


M = 360360
CORE = {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24}
for D in (28, 29):
    possible = {}
    for k in range(1, 2*D-2):
        if k in CORE:
            continue
        ds = []
        for d in range(1, D+1):
            if (M % d == 0 and k % d == 0
                    or d in (16, 25, 27) and k % gcd(M, d) == 0
                    or d in (17, 19, 23, 29) and all((k-h) % d != 0 for h in CORE)):
                ds.append(d)
        if 2*len(ds) > k+2:
            possible[k] = ds
    print("D", D, possible)
    if D == 28:
        assert not possible
    else:
        assert possible == {7: [1, 7, 19, 23, 29], 15: [1, 3, 5, 15, 17, 19, 23, 25, 29]}
        for k, ds in possible.items():
            modulus = lcm(*(d for d in ds if M % d != 0))
            print("first row", k, "residue", k, "modulo", modulus)
