"""Exact small instances of the CRT representative and complement obstructions."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, isqrt, perm, prod


def primes(lo, hi):
    return [p for p in range(lo, hi + 1)
            if p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))]


def probability(f):
    return f"{float(f):.10g}"


def two_label_model(pool, rank):
    # For each prime the two marked residues are distinct. Keep the exact
    # number of residue vectors, merging each coordinate count at rank.
    ways = {(0, 0): 1}
    for p in pool:
        nxt = defaultdict(int)
        for (i, j), count in ways.items():
            nxt[i, j] += (p - 2) * count
            nxt[min(i + 1, rank), j] += count
            nxt[i, min(j + 1, rank)] += count
        ways = nxt
    denom = prod(pool)
    assert sum(ways.values()) == denom
    one = Fraction(sum(count for (i, _), count in ways.items() if i == rank), denom)
    return one, Fraction(ways[rank, rank], denom)


def thin_block():
    pool = primes(19900, 20011)
    rank = 3
    x = 8 * 20011**rank
    moduli = [prod(s) for s in combinations(pool, rank)]
    model_one, model_joint = two_label_model(pool, rank)
    assert model_joint > 0

    actual = []
    for k in (1, 2):
        endpoints = set()
        for d in moduli:
            for n in range(d + k, 2 * x + 1, d):
                assert n not in endpoints
                endpoints.add(n)
        actual.append(endpoints)
    assert not actual[0].intersection(actual[1])
    actual_one = [Fraction(sum(x < n <= 2*x for n in ns), x) for ns in actual]
    smallest = None
    checked = 0
    for d in moduli:
        for e in moduli:
            if gcd(d, e) != 1:
                continue
            n = 1 + d * pow(d, -1, e)
            assert n % d == 1 and n % e == 2 and n > 2*x
            assert (n-1)*abs(d-e) >= d*(e-1)
            smallest = n if smallest is None else min(smallest, n)
            checked += 1
    print("thin odd prime block")
    print("primes", pool, "rank", rank, "moduli", len(moduli), "X", x)
    print("model marginal", probability(model_one), "actual marginals",
          *(probability(v) for v in actual_one))
    print("model joint", probability(model_joint), "actual joint", 0)
    print("compatible ordered CRT pairs", checked, "least simultaneous location", smallest)


def progression_family():
    pool = primes(101, 187)
    rank, q0, kmax = 2, 360360, 6
    moduli = sorted(prod(fs) for fs in combinations(pool, rank))
    length = 8 * 187**rank
    x = q0 * length
    owners = defaultdict(set)
    for d in moduli:
        inverse = pow(q0, -1, d)
        for k in range(1, kmax + 1):
            residue = k * inverse % d
            for m in range(residue or d, 2*length + 1, d):
                owners[m].add(d)
    neighbors = {d: set() for d in moduli}
    for ds in owners.values():
        for d in ds:
            neighbors[d].update(ds - {d})
    colors = {}
    for d in moduli:
        used = {colors[e] for e in neighbors[d] if e in colors}
        color = 0
        while color in used:
            color += 1
        colors[d] = color
    groups = defaultdict(list)
    for d, color in colors.items():
        groups[color].append(d)
    weight = lambda ds: sum(Fraction(1, d) for d in ds)
    family = max(groups.values(), key=weight)
    chosen = set(family)
    assert all(len(ds & chosen) <= 1 for ds in owners.values())
    counts = []
    for k in range(1, kmax + 1):
        hits = set()
        for d in family:
            residue = k * pow(q0, -1, d) % d
            hits.update(range(length + ((residue-length-1) % d) + 1, 2*length + 1, d))
        counts.append(len(hits))
    w = weight(family)
    mixed = sum(Fraction(1, d*e) for d in family for e in family if gcd(d,e) == 1)
    # Check the least root independently for every compatible pair at shifts 1,2.
    for d in family:
        for e in family:
            if gcd(d,e) != 1:
                continue
            m0 = pow(q0,-1,d)
            m1 = (2*pow(q0,-1,e)) % e
            m = m0 + d * (((m1-m0)*pow(d,-1,e)) % e)
            assert m > 2*length
    for hits in counts:
        assert abs(Fraction(hits, length) - w) <= Fraction(len(family), length)
    print("base-progression construction")
    print("Q", q0, "X", x, "labels", kmax, "vertices", len(moduli), "colors", len(groups),
          "chosen", len(family))
    print("model marginal factorial mass", probability(w), "actual marginal counts",
          counts, "denominator", length)
    print("model mixed factorial mass", probability(mixed), "actual mixed factorial mass", 0)


def concentrated_locations():
    z, kmax = 1000000, 20000
    x = 8*z
    pool = primes(999001, z)
    # At rank one the probability of no mark at any shift is an exact product.
    model = 1 - prod(Fraction(p-kmax, p) for p in pool)
    intervals = []
    for p in pool:
        for h in range((x-kmax)//p+1, (2*x-1)//p+1):
            intervals.append((max(x+1, h*p+1), min(2*x, h*p+kmax)))
    merged = []
    for lo, hi in sorted(intervals):
        assert lo <= hi
        if merged and lo <= merged[-1][1]+1:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    count = sum(hi-lo+1 for lo,hi in merged)
    # Check the merged lengths by marking the individual occupied integers.
    starts = bytearray(x+1)
    for p in pool:
        for n in range((x//p)*p, 2*x+1, p):
            a, b = max(1,n+1-x), min(x,n+kmax-x)
            if a <= b:
                starts[a:b+1] = b'\x01'*(b-a+1)
    assert sum(starts) == count
    assert Fraction(count,x) < model
    wide = z//4
    locations = 0
    for h in range(x//z, 2*x//z):
        lo, hi = h*z+wide, h*z+3*wide
        assert all((lo-1)//p == hi//p for p in pool)
        locations += wide
    model_no_hit = prod(Fraction(p-wide, p) for p in pool)
    print("locations for a narrow band of primes, rank one")
    print("primes", len(pool), "shifts", kmax, "X", x, "occupied intervals", len(merged))
    print("at least one hit, model", probability(model), "actual", count, "/", x,
          "=", probability(Fraction(count,x)))
    print("explicit locations avoiding every one of", wide, "shifts", locations,
          "model no-hit probability", probability(model_no_hit))


def distinct_labels():
    pool = primes(101, 199)
    labels = tuple(range(1, 7))
    rank, x = 4, 50000
    assignments = list(permutations(labels, rank))
    short = Counter()
    all_locations = Counter()
    for n in range(len(labels)+1, 2*x+1):
        hits = [(p, n % p) for p in pool if 1 <= n % p <= len(labels)]
        for marks in combinations(hits, rank):
            if len({k for _, k in marks}) != rank:
                continue
            q = prod(p for p, _ in marks)
            all_locations[q] += 1
            if n > x:
                short[q] += 1
    total = absent = absolute = second = 0
    for ps in combinations(pool, rank):
        q = prod(ps)
        idempotents = [(q//p)*pow(q//p,-1,p) for p in ps]
        roots = [sum(a*b for a, b in zip(assignment, idempotents)) % q
                 for assignment in assignments]
        assert len(set(roots)) == perm(len(labels), rank)
        assert q > 2*x and min(roots) > len(labels)
        assert short[q] == sum(x < root <= 2*x for root in roots)
        assert all_locations[q] == sum(root <= 2*x for root in roots)
        model = Fraction(len(roots), q)
        actual = Fraction(short[q], x)
        total += model
        absolute += abs(actual-model)
        second += actual**2/model
        if all_locations[q] == 0:
            absent += model
    print("four distinct small primes at four distinct shifts")
    print("primes", len(pool), "labels", len(labels), "rank", rank, "X", x)
    print("model mass", probability(total), "actual signed sum", sum(short.values()), "/", x)
    print("main-term weight with no location through 2X", probability(absent/total))
    print("relative signed first moment", probability(Fraction(sum(short.values()),x)/total),
          "relative absolute discrepancy", probability(absolute/total),
          "relative second moment", probability(second/total))


def ordered_blocks():
    x = 800000
    bins = [primes(101, 123), primes(124, 147), primes(148, 173), primes(174, 199)]
    shifts = [range(1, 4), range(4, 7), range(7, 10), range(10, 13)]
    hits = [bytearray(2*x+1) for _ in bins]
    for counts, pool, block in zip(hits, bins, shifts):
        for p in pool:
            for k in block:
                for n in range(k, 2*x+1, p):
                    counts[n] += 1
    direct_all = direct_interval = 0
    for n in range(13, 2*x+1):
        count = hits[0][n] * hits[1][n] * hits[2][n] * hits[3][n]
        direct_all += count
        if n > x:
            direct_interval += count
    total = absent = absolute = second = 0
    crt_all = crt_interval = 0
    for ps in product(*bins):
        q = prod(ps)
        assert q > 2*x
        coeffs = [(q//p)*pow(q//p, -1, p) for p in ps]
        roots = {(sum(a*b for a, b in zip(assignment, coeffs)) % q)
                 for assignment in product(*shifts)}
        assert len(roots) == prod(map(len, shifts)) and min(roots) > 12
        all_count = sum(n <= 2*x for n in roots)
        count = sum(x < n <= 2*x for n in roots)
        crt_all += all_count
        crt_interval += count
        model = Fraction(len(roots), q)
        actual = Fraction(count, x)
        total += model
        if not all_count:
            absent += model
        absolute += abs(actual-model)
        second += actual**2/model
    assert (direct_all, direct_interval) == (crt_all, crt_interval)
    expected = prod(len(js)*sum(Fraction(1,p) for p in ps)
                    for js, ps in zip(shifts, bins))
    assert expected == total
    print("ordered prime and shift blocks")
    print("block prime counts", list(map(len,bins)), "shift sizes", list(map(len,shifts)),
          "X", x, "ordered moduli", prod(map(len,bins)))
    print("model mass", probability(total), "direct and CRT counts", direct_interval, "/", x)
    print("main-term weight with no location through 2X", probability(absent/total))
    print("relative signed first moment", probability(Fraction(direct_interval,x)/total),
          "relative absolute discrepancy", probability(absolute/total),
          "relative second moment", probability(second/total))


def square_window():
    d = 10000
    lo, hi = d*d, (d+1)**2
    bins = [primes(101,123), primes(124,147), primes(148,173), primes(174,199)]
    shifts = [range(6*i+1, 6*i+7) for i in range(4)]
    direct = Counter()
    for n in range(lo, hi):
        marks = [[p for p in pool if n % p in block] for pool, block in zip(bins,shifts)]
        for ps in product(*marks):
            direct[prod(ps)] += 1
    model = 0
    for ps in product(*bins):
        q = prod(ps)
        assert q > hi
        coeffs = [(q//p)*pow(q//p,-1,p) for p in ps]
        terms = [[c*k for k in js] for c,js in zip(coeffs,shifts)]
        crt = sum(lo <= sum(values) % q < hi for values in product(*terms))
        assert crt == direct[q]
        model += Fraction(prod(map(len,shifts)),q)
    count = sum(direct.values())
    print("ordered blocks in the square interval")
    print("D", d, "locations", lo, "through", hi-1, "positive moduli", len(direct))
    print("joint count", count, "model expected count", probability((hi-lo)*model),
          "relative signed first moment", probability(Fraction(count,hi-lo)/model))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    thin_block()
    progression_family()
    concentrated_locations()
    distinct_labels()
    ordered_blocks()
    square_window()
