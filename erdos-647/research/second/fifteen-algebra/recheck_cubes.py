"""Independent segmented progression sieve and direct verification of every cube certificate."""
from math import gcd, isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
LIMIT = 10**13
BASE = 360360
PS = [p for p in range(17, 998) if all(p % d for d in range(2, isqrt(p) + 1))]
SHIFTS = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24]


def check_certificates():
    found = set()
    for line in (HERE / 'build/cube-failures.tsv').read_text().splitlines():
        h, q, k, factors, rest = line.split()
        h, q, k, rest = map(int, (h, q, k, rest))
        n = h * (q**3 + 1)
        powers = dict(tuple(map(int, term.split('^'))) for term in factors.split(','))
        assert all(p > 1 and e > 0 and all(p % d for d in range(2, isqrt(p) + 1))
                   for p, e in powers.items())
        d = prod(p**e for p, e in powers.items())
        assert n - k == d*rest and rest >= 1 and gcd(d, rest) == 1
        assert 0 < k < n and prod(e+1 for e in powers.values())*(1 + (rest > 1)) > k+2
        assert (h, q) not in found
        found.add((h, q))
    return found


def survivors(h):
    step = BASE // h
    roots = [q for q in range(step) if (q**3 + 1) % step == 0]
    forbidden = {p: [r for r in range(p) if r == 0 or h*(r**3+1) % p in {k % p for k in SHIFTS}]
                 for p in PS}
    for p in PS[:3]:
        roots = [q for r in roots for q in range(r, step*p, step) if q % p not in forbidden[p]]
        step *= p
    tails = [(p, pow(step, -1, p), forbidden[p]) for p in PS[3:]]
    hits = set()
    for r in roots:
        size = (LIMIT-r)//step + 1
        keep = bytearray(b'\x01') * size
        for p, inv, excluded in tails:
            for a in excluded:
                start = (a-r)*inv % p
                if start < size:
                    keep[start::p] = bytes(1 + (size-1-start)//p)
        i = keep.find(1)
        while i >= 0:
            q = r + i*step
            if h*(q**3 + 1) > 10**22:
                hits.add((h, q))
            i = keep.find(1, i+1)
    return hits


def main():
    assert all((997*gcd(k, BASE))**2 < 10**22-k and
               4*sum(gcd(k, BASE) % d == 0 for d in range(1, k+1)) > k+2 for k in SHIFTS)
    certificates = check_certificates()
    for h in (7, 14, 15, 30, 21, 42):
        computed = survivors(h)
        assert computed == {row for row in certificates if row[0] == h}
        print(f'h={h}, independent sieve and divisor witnesses agree on all {len(computed)} rows',
              flush=True)


if __name__ == '__main__':
    main()
