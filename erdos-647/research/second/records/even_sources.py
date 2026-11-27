"""Search multiples of 360360 for an endpoint covered only by odd sources."""

from argparse import ArgumentParser
from math import isqrt
from records import divisor_counts, lookback, primes_up_to


MODULUS = 360360
SHIFTS = (2, 4, 6, 8, 10, 12, 18, 20, 24)


def maximum_with_prime(k, p):
    # Any new prime outside k*p doubles tau(k*p), already above k+2.
    terms = [(1, 1)]
    for prime in (2, 3, 5, p):
        d = k * p
        if d % prime:
            continue
        exponent = 0
        while d % prime == 0:
            exponent += 1
            d //= prime
        terms = [(value * prime**e, count * (e+1))
                 for value, count in terms
                 for e in range(exponent, k+2)
                 if count * (e+1) <= k+2]
    return max(value for value, _ in terms)


def prime_sieve(limit):
    primes = [p for p in primes_up_to(limit) if MODULUS % p]
    largest = max(maximum_with_prime(k, primes[-1]) + k for k in SHIFTS)
    first = largest // MODULUS + 1
    rules = [(p, [(k * pow(MODULUS, -1, p)) % p for k in SHIFTS]) for p in primes]
    return first, rules


def lower_tau(n, primes):
    count = 1
    for p in primes:
        if p*p > n:
            break
        if n % p:
            continue
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        count *= exponent + 1
        if n > 1 and pow(2, n-1, n) == 1:
            return 2 * count
    return count * (1 + (n > 1))


def inspect(t, primes):
    n = MODULUS * t
    for k in (2, 4, 6, 12):
        cofactor = n // k - 1
        if pow(2, cofactor-1, cofactor) != 1:
            return None
    for k in (*SHIFTS, *range(14, 302, 2)):
        if lower_tau(n-k, primes) > k+2:
            return None
    # The first segment whose parity restriction survives gets an exact full check.
    lo = n - lookback(n)
    counts = divisor_counts(lo, n-1, primes)
    even = max((counts[m-lo] + m-n, m) for m in range(lo+lo%2, n, 2))
    if even[0] > 2:
        return None
    odd = max((counts[m-lo] + m-n, m) for m in range(lo+(1-lo)%2, n, 2))
    return n, even, odd


def search(stop, small_prime_limit=2000):
    first, rules = prime_sieve(small_prime_limit)
    primes = primes_up_to(isqrt(MODULUS * stop))
    block_size = 1_000_000
    inspected = 0
    for lo in range(1, stop+1, block_size):
        hi = min(lo+block_size-1, stop)
        remaining = bytearray(b'\x01') * (hi-lo+1)
        start = max(lo, first)
        for p, residues in rules:
            for a in residues:
                ix = start-lo + (a-start) % p
                if ix < len(remaining):
                    remaining[ix::p] = bytes((len(remaining)-1-ix)//p+1)
        i = remaining.find(b'\x01')
        while i != -1:
            inspected += 1
            result = inspect(lo+i, primes)
            if result is not None:
                print('First even-source exception (t, n, even maximum, odd maximum):', lo+i, *result)
                return
            i = remaining.find(b'\x01', i+1)
    print('Every 360360*t for 1 <= t <=', stop, 'has an even source with excess at least 3.')
    print('Multipliers inspected after the small-prime filter:', inspected)
    print('Small-prime filtering starts at t =', first)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stop', type=int)
    search(parser.parse_args().stop)
