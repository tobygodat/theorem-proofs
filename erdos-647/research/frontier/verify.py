"""Independent integer verifier for the interval search, using a three-prime wheel."""
from argparse import ArgumentParser
from math import gcd, isqrt, prod


BASE = 360360
ORIGIN = 10**22


def divisors(value):
    return sum(2 if d*d != value else 1 for d in range(1, isqrt(value)+1)
               if value % d == 0)


def primes(upper):
    return [p for p in range(2, upper+1)
            if all(p % d for d in range(2, isqrt(p)+1))]


def verify(offset, width):
    lower, upper = ORIGIN + offset, ORIGIN + offset + width
    first, last = lower // BASE + 1, upper // BASE
    # The filter follows directly from 4*tau(gcd(BASE,k)) > k+2.
    shifts = [k for k in range(1, 4*divisors(BASE))
              if 4*divisors(gcd(BASE, k)) > k+2]
    assert all((997*gcd(BASE, k))**2 < lower-k for k in shifts)
    testing_primes = primes(4093)
    sieve_primes = [p for p in testing_primes if 13 < p <= 997]
    forbidden = {p: {k * pow(BASE, -1, p) % p for k in shifts} for p in sieve_primes}
    initial = sieve_primes[:3]
    period = prod(initial)
    after_four, tested, unresolved = 0, 0, []
    for residue in range(period):
        if any(residue % p in forbidden[p] for p in initial):
            continue
        start = first + (residue-first) % period
        if start > last:
            continue
        size = (last-start) // period + 1
        keep = bytearray(b'\x01')*size
        for p in sieve_primes[3:]:
            step_inverse = pow(period, -1, p)
            for bad in forbidden[p]:
                j = ((bad-start) * step_inverse) % p
                if j < size:
                    keep[j::p] = bytes(1+(size-1-j)//p)
            if p == 29:
                after_four += keep.count(1)
        j = keep.find(1)
        while j != -1:
            n = BASE*(start+period*j)
            tested += 1
            if not any(has_too_many_divisors(n-k, k+2, testing_primes, cap)
                       for cap in (43, 251, 4093) for k in range(1,97)):
                unresolved.append(n)
            j = keep.find(1,j+1)
    print(f"interval ({lower}, {upper}]")
    print(f"base multiples {max(0,last-first+1)}")
    print(f"four-prime survivors {after_four}")
    print(f"all modular survivors {tested}")
    print(f"survivors without a verified failing shift {len(unresolved)}")
    for n in unresolved:
        print(n)
    return not unresolved


def has_too_many_divisors(m, budget, testing_primes, cap):
    rest = m
    count = 1
    for p in testing_primes:
        if p > cap:
            break
        exponent = 0
        while rest % p == 0:
            rest //= p
            exponent += 1
        count *= exponent+1
        if count*(1 if rest==1 else 2) > budget:
            return True
    return False


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("offset", type=int)
    parser.add_argument("width", type=int)
    args = parser.parse_args()
    if args.offset < 0 or args.width < 0:
        parser.error("offset and width must be nonnegative")
    raise SystemExit(0 if verify(args.offset, args.width) else 1)
