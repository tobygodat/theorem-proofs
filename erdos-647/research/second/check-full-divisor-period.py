"""Exact finite checks for divisor pairing, circular intervals, and prime marks."""

from array import array
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt, lcm, prod


def tau(m):
    total = 0
    for d in range(1, isqrt(m) + 1):
        if m % d == 0:
            total += 1 if d * d == m else 2
    return total


def shell(d):
    lo = d*d - d + 1
    hi = (d+1)**2 - 1
    counts = [0]*(hi-lo+1)
    for div in range(1, d+1):
        for j in range((-lo) % div, len(counts), div):
            counts[j] += 1
    for j, count in enumerate(counts):
        m = lo+j
        assert 2*count - int(m == d*d) == tau(m), (m,d)
    return len(counts)


def circle(d):
    period = lcm(*range(1,d+1))
    divisors = bytearray(period)
    for div in range(1,d+1):
        for r in range(0,period,div):
            divisors[r] += 1
    differences = array("i", [0])*(period+1)
    square = d*d % period
    for m, count in enumerate(divisors):
        length = 2*count-(m == square)-3
        if length <= 0:
            continue
        left = m+1
        right = left+length
        differences[left] += 1
        differences[min(right,period)] -= 1
        if right > period:
            differences[0] += 1
            differences[right-period] -= 1
    survival = bytearray(period)
    multiplicity = 0
    for i in range(period):
        multiplicity += differences[i]
        survival[i] = multiplicity == 0
    assert survival[0]
    for n in range(1,(d+1)**2):
        exact = all(2*divisors[(n-k) % period]-((n-k) % period == square) <= k+2
                    for k in range(1,2*d-2))
        assert exact == bool(survival[n % period])
        if exact and period > (d+1)**2:
            assert all(tau(n-k) <= k+2 for k in range(1,n))
    least = next((r for r in range(1,period) if survival[r]),period)
    return period, sum(survival), least


def capped(m,p,e):
    result = 0
    while result < e and m % p == 0:
        result += 1
        m //= p
    return result


def prime_rows():
    # The extra shift 8 collides with a prefix shift modulo every prime here.
    labels = (1,2,8)
    pe = ((3,2),(5,2),(7,1))
    period = prod(p**e for p,e in pe)
    rows = []
    for p,e in pe:
        row = [tuple(capped(t-k,p,e) for k in labels) for t in range(p**e)]
        rows.append(row)

    def classify(rows):
        d = [prod(v[i]+1 for v in rows) for i in range(3)]
        return d[0] <= 2 and d[1] <= 3 and d[2] > 2

    via_crt = sum(classify(sample) for sample in product(*rows))
    direct = sum(classify([tuple(capped(n-k,p,e) for k in labels) for p,e in pe])
                 for n in range(period))
    assert direct == via_crt
    baseline = (0,)*len(labels)
    for sample in set(product(*[set(row) for row in rows])):
        active = {i for i,v in enumerate(sample) if any(v)}
        terms = []
        for rank in range(len(active)+1):
            current = 0
            for selected in combinations(active,rank):
                for r in range(rank+1):
                    for used in combinations(selected,r):
                        current += (-1)**(rank-r)*classify(
                            [v if i in used else baseline for i,v in enumerate(sample)])
            terms.append(current)
        assert sum(terms) == classify(sample)
        for b in range(len(terms)-1):
            assert abs(sum(terms[:b+1])-classify(sample)) <= 4**(b+1)*comb(len(active),b+1)
    for p,e in pe:
        # Two prefix labels compete for each row. Test the marked coupling.
        q = Fraction(1,p-2+1)
        masses = [1-q]
        masses += [q*(p-1)/p**j for j in range(1,e)]
        masses += [q/p**(e-1)]
        assert sum(masses) == 1
        normalizer = sum(a*b for i,a in enumerate(masses) for j,b in enumerate(masses)
                         if not (i and j))
        for i,a in enumerate(masses):
            for j,b in enumerate(masses):
                coupled = a*b/normalizer if not (i and j) else 0
                observed = Fraction(sum(capped(t-1,p,e) == i and capped(t-2,p,e) == j
                                        for t in range(p**e)),p**e)
                assert observed == coupled
    return direct, period


if __name__ == "__main__":
    print("Complete periods (D, period, surviving classes, least positive)")
    for d in (6,8,10,12,14,16):
        print(d,*circle(d))
    points = sum(shell(d) for d in (32,1024,1031,2048))
    print("Individually compared divisor counts around squares:",points)
    print("CRT test with colliding tail labels, numerator and denominator:",*prime_rows())
