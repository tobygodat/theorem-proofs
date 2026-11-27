"""Check the six-cube sieve survivors with explicit coprime divisor-count certificates."""
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
PRIMES = [p for p in range(2, 8192) if all(p % d for d in range(2, isqrt(p) + 1))]


def certificate(m, threshold, cap):
    rest = m
    factors = []
    count = 1
    for p in PRIMES:
        if p > cap:
            break
        if rest % p:
            continue
        exponent = 0
        while rest % p == 0:
            exponent += 1
            rest //= p
        count *= exponent + 1
        factors.append((p, exponent))
        if count * (1 if rest == 1 else 2) > threshold:
            return factors, rest


def find_failure(n):
    for cap in (43, 251, 4093, 8191):
        for k in range(1, 193):
            witness = certificate(n - k, k + 2, cap)
            if witness:
                return k, *witness
    raise ValueError(f'unresolved integer {n}')


def main():
    counts = Counter()
    maximum = {}
    rows = [tuple(map(int, line.split())) for line in
            (HERE / 'build/cube-survivors.txt').read_text().splitlines()]
    assert len(rows) == len(set(rows))
    with (HERE / 'build/cube-failures.tsv').open('w') as out:
        for h, q in sorted(rows):
            n = h * (q**3 + 1)
            assert 10**22 < n and q <= 10**13 and n % 360360 == 0
            k, factors, rest = find_failure(n)
            known = prod(p**e for p, e in factors)
            assert known * rest == n - k and gcd(known, rest) == 1
            assert prod(e + 1 for _, e in factors) * (1 + (rest > 1)) > k + 2
            print(h, q, k, ','.join(f'{p}^{e}' for p, e in factors), rest,
                  file=out, sep='\t')
            counts[h] += 1
            maximum[h] = max(maximum.get(h, 0), k)
    for h in counts:
        print(f'h={h:2}  verified={counts[h]:5}  maximum exhibited shift={maximum[h]}')
    print(f'{sum(counts.values())} verified integer failures')


if __name__ == '__main__':
    main()
