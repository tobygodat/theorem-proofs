"""Test the cubic cofactor at shift 21 for parameters from 1 through the given bound."""
from argparse import ArgumentParser
from math import gcd

from verify import BASE, divisors, has_too_many_divisors, primes


def first_failure(n, trial_primes):
    for cap in (43, 251, 4093):
        for k in range(1, min(n, 193)):
            if has_too_many_divisors(n - k, k + 2, trial_primes, cap):
                return k
    return None


def verify_cubes(limit):
    def value(q):
        return 21 * (q**3 + 1)

    trial_primes = primes(4093)
    q = 1
    small = 0
    while q <= limit and value(q) <= 100000:
        if first_failure(value(q), trial_primes) is None:
            raise ValueError(f"unresolved small q={q}")
        q += 1
        small += 1

    period = BASE // 21
    roots = [r for r in range(period) if (r**3 + 1) % period == 0]
    shifts = [k for k in range(1, 4 * divisors(BASE))
              if 4 * divisors(gcd(BASE, k)) > k + 2]
    eligible_primes = [p for p in trial_primes if 13 < p <= 997]
    if not all((997 * gcd(BASE, k))**2 < value(min(roots)) - k for k in shifts):
        raise ArithmeticError("a sieve divisor exceeds the pairing threshold")

    classes = {}
    for p in eligible_primes:
        residues = {k % p for k in shifts}
        classes[p] = [r for r in range(p) if value(r) % p in residues]

    total = survivors = max_shift = 0
    for root in roots:
        length = max(0, 1 + (limit - root) // period)
        total += length
        bad_indices = {p: [(r-root) * pow(period, -1, p) % p for r in residues]
                       for p, residues in classes.items()}
        for start in range(0, length, 2_000_000):
            size = min(2_000_000, length-start)
            keep = bytearray(b'\x01') * size
            for p, bad in bad_indices.items():
                for r in bad:
                    i = (r-start) % p
                    if i < size:
                        keep[i::p] = bytes((size-1-i)//p + 1)
            i = keep.find(1)
            while i != -1:
                parameter = root + period * (start+i)
                n = value(parameter)
                k = first_failure(n, trial_primes)
                if k is None:
                    raise ValueError(f"unresolved q={parameter}, n={n}")
                max_shift = max(max_shift, k)
                survivors += 1
                i = keep.find(1, i+1)
    print(f"all q from 1 through {limit}; largest n {value(limit)}")
    print(f"explicit small checks {small}; q residues modulo {period}: {roots}")
    print(f"parameters in those classes {total}; after sieve {survivors}; "
          f"largest individual failing shift {max_shift}; unresolved 0")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("limit", type=int)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("the limit must be positive")
    verify_cubes(args.limit)
