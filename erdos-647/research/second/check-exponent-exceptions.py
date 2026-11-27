"""Check the small endpoints and the four final certificates by exact arithmetic."""

from math import isqrt


def primes_up_to(limit):
    sieve = bytearray(b"\1") * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p + 1)
    return [p for p in range(2, limit+1) if sieve[p]]


def first_proved_violation(n, primes):
    for k in range(1, 321):
        rest = n-k
        divisor_count = 1
        for p in primes:
            exponent = 0
            while rest % p == 0:
                rest //= p
                exponent += 1
            divisor_count *= exponent + 1
            if divisor_count * (2 if rest > 1 else 1) > k+2:
                return k
            if p*p > rest:
                break
    raise AssertionError(f"no violating shift found for {n}")


primes = primes_up_to(3000)
small = []
two_part = 360360
while two_part <= 10**22:
    n = two_part
    while n <= 10**22:
        small.append(first_proved_violation(n, primes))
        n *= 3
    two_part *= 2
assert len(small) == 986 and max(small) == 8
print(f"{len(small)} endpoints up to 10^22. All fail by shift {max(small)}.")

certificates = [
    (243210, 661078, 30, 10830),
    (73313, 273551, 13, 11713),
    (997805, 526521, 48, 290832),
    (687893, 214551, 80, 6064720),
]
for a, b, k, d in certificates:
    assert (360360 * pow(2,a,d) * pow(3,b,d) - k) % d == 0
    tau = 2*sum(d % j == 0 for j in range(1, isqrt(d)+1)) - (isqrt(d)**2 == d)
    assert 2*tau > k+2
    assert a > (d*d+k).bit_length()
    print(f"({a}, {b}) fails at {k} using d={d}, tau(d)={tau}.")
