"""Enumerate the p-adic cases in the 13-shift equivalence."""
from collections import Counter
from math import prod
from itertools import product

K = (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24)
M = 64 * 243 * 125 * 7


def smooth_part(k, value):
    x = abs(value)
    assert x
    d, t = 1, 1
    for p in (2, 3, 5):
        if k % p:
            continue
        a = 0
        while x % p == 0:
            a += 1
            d *= p
            x //= p
        t *= a + 1
    return d, t


def pure_bound(k):
    # In n-k, any p-adic exponent below v_p(2520) is fixed at v_p(k).
    choices = []
    for p, cap in ((2, 3), (3, 2), (5, 1)):
        t, u = 0, k
        while u % p == 0:
            t += 1
            u //= p
        choices.append([t] if t < cap else range(t, k + 2))
    return max(prod(p ** e for p, e in zip((2, 3, 5), exponents))
               for exponents in product(*choices) if prod(e + 1 for e in exponents) <= k + 2)


def main():
    count = Counter()
    for r in range(0, M, 2520):
        # An exponent capped by the modulus at 2^6, 3^5, or 5^3 is already too large.
        profile = [smooth_part(k, M + r - k) for k in K]
        if all(2*t <= k+2 for (_, t), k in zip(profile, K)):
            count[tuple(d for d, _ in profile)] += 1
    assert sum(count.values()) == 2750 and len(count) == 40
    print("shift D_options pure_smooth_max")
    for i, k in enumerate(K):
        ds = sorted({prof[i] for prof in count})
        print(k, ds, pure_bound(k))
    print("maximum n for a pure smooth exception before testing divisibility by 2520:",
          max(k + pure_bound(k) for k in K))
    print("surviving residue classes:", sum(count.values()), "of", M//2520,
          "modulo", M, "distinct denominator profiles:", len(count))
    for p in (11, 13):
        assert {k % p for k in K} == set(range(1, p))


if __name__ == "__main__":
    main()
