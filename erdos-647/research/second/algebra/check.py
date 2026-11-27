"""Check the finite divisor and square tables used in the parameterizations."""
from math import gcd, isqrt


def divisor_counts(limit):
    tau = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for n in range(d, limit + 1, d):
            tau[n] += 1
    return tau


def divisor_count(n):
    assert n > 0
    p, total = 2, 1
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        total *= exponent + 1
        p = 3 if p == 2 else p + 2
    return total * (2 if n > 1 else 1)


def odd_binomials():
    tau = divisor_counts(64)
    bad = {k for k in range(1, 64) if 4*tau[k] > k+2}
    assert bad == {1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24}
    assert all(k % divisor or divisor in bad for k in bad for divisor in range(1, k+1))
    assert [g for g in range(3, 25, 2) if g < 2*tau[g]+3] == [3, 5]
    for g in (3, 5):
        differences = {b**g-a**g for b in range(2, 26) for a in range(1, b)
                       if b**g-a**g <= 24}
        sums = {a**g+b**g for b in range(2, 26) for a in range(1, b+1)
                if gcd(a,b) == 1 and a**g+b**g <= 24}
        assert differences == ({7, 19} if g == 3 else set())
        assert sums == ({9} if g == 3 else set())
    print("4*tau(k)>k+2 exactly at", sorted(bad))
    return bad


def square_families(bad):
    # A(b^2-d^2) = k <= 24, hence b <= 24 and d < b.
    roots = {}
    for k in sorted(bad):
        for b in range(2, k+1):
            for d in range(1, b):
                delta = b*b-d*d
                if k % delta or gcd(b, d) != 1:
                    continue
                c = k//delta*d*d
                roots.setdefault(c, []).append(k)
    expect = {1:[3,8,24], 2:[6,16], 3:[9,24], 4:[5,12], 6:[18], 8:[10,24],
              9:[16], 16:[9,20], 25:[24], 32:[18]}
    assert roots == expect
    print("quadratic minus families with a reducible exceptional shift", sorted(roots.items()))

    limit = 1 << 16
    tau = divisor_counts(limit)
    for multiplier in (2, 4):
        exceptions = []
        for k in range(1, limit):
            odd = k // (k & -k)
            v2factor = ((k+8) & -(k+8)).bit_length()
            if multiplier * v2factor * tau[odd] > k+2:
                exceptions.append(k)
        assert exceptions == ([] if multiplier == 2 else sorted((bad-{16})|{120}))
        assert all(isqrt(k+9)**2 != k+9 for k in exceptions)
        print(f"{multiplier}*tau(D(k))>k+2:", exceptions)

    # Directly finish the finite part for each excluded family. Beyond X,
    # the selected shift and the structural divisibility prove failure.
    failures = 0
    for c, k in ((1,3),(2,6),(3,9),(4,12),(6,18),(8,10),(16,9),(25,24),(32,18)):
        common = gcd(k, c)
        # Use the reduced square root of (c+k)/c = b^2/d^2.
        d, b = isqrt(c//common), isqrt((c+k)//common)
        assert c*b*b == (c+k)*d*d and c % (d*d) == 0
        A = c//(d*d)
        B = k//A
        assert CANDIDATE_DIVISOR % k == 0 and B == b*b-d*d and k in bad
        threshold = max((k*B+b)//d, (2*b*k*B-b)//d) + 1
        cap = max(threshold-1, isqrt(100000//c+1))
        counts = [0,0]
        for x in range(1, cap+1):
            n = c*(x*x-1)
            if n <= 24:
                continue
            if n>100000 and n % CANDIDATE_DIVISOR != 0:
                counts[0] += 1
                continue
            fail = next((j for j in range(1,min(1001,n)) if divisor_count(n-j)>j+2), None)
            assert fail is not None, (c,x,n)
            counts[1] += 1
        failures += sum(counts)
        print(f"c={c}, k={k}, d={d}, b={b}, algebra for x>={threshold} and n>100000;"
              f" finite x<={cap}, structural/direct failures={counts}")
    print("finite candidate exclusions", failures)


def shift_21_profiles():
    limit = 1 << 16
    tau = divisor_counts(limit)
    for j in range(4):
        offset = 21*(7**j-1)
        for k in range(1, limit):
            rough = k
            while rough % 7 == 0:
                rough //= 7
            v, power = k+offset, 1
            while v % 7 == 0:
                v //= 7
                power += 1
            assert 2*power*tau[rough] <= k+2, (j, k)
        print("shift-21 linear branch", j, "checked through",limit-1)


def squarefree_coefficients():
    small, twins = [], []
    for c in range(1,145):
        if any(c % (p*p) == 0 for p in range(2,isqrt(c)+1)):
            continue
        t = divisor_count(c)
        if 4*t > c+2:
            small.append(c)
        elif 6*t > c+2:
            twins.append(c)
    assert small == [1,2,3,5,6,10] and twins == [7,14,15,21,30,42]
    print("squarefree kernels excluded, or forcing twins:", small, twins)


CANDIDATE_DIVISOR = 360360
if __name__ == "__main__":
    square_families(odd_binomials())
    shift_21_profiles()
    squarefree_coefficients()
