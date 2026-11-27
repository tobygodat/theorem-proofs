"""Reproduce the uniform forced divisor count at the shift following a prime-power square tie."""
from math import isqrt, prod

M = 360360
powers = {}
for divisor in range(1, M + 1):
    if M % divisor:
        continue
    prime = divisor + 1
    if any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        continue
    exponent = 1
    phi = divisor
    while M % (phi * prime) == 0:
        exponent += 1
        phi *= prime
    assert phi == prime ** (exponent - 1) * (prime - 1)
    powers[prime] = exponent

assert len(powers) == 66
assert all(e == 1 for p, e in powers.items() if p > 13)
tau = prod(e + 1 for e in powers.values())
forced = prod(p**e for p, e in powers.items())
assert forced**2 < 2**4096
assert tau == 1867732837463092101120
print("prime powers", powers)
print("forced product divisor count", tau)
print("forced product bit length", forced.bit_length())
print("uniform divisor count using complementary divisors", tau)
print("largest exponent excluded by the strict inequality", (tau - 3) // 2)

root = 12613887**3 * 5**8
odd_factors = [12373679,33503641,1013398163,1089613709,1953790109,10737725123]
assert len(set(odd_factors)) == len(odd_factors)
assert all(all(p % d for d in range(2, isqrt(p) + 1)) for p in odd_factors)
assert root**2 - 1 == 2**6 * prod(odd_factors)
assert root == 3**18 * 5**8 * 11**9 * 13**3
assert prod([37, 17, 19, 7]) == 83657
assert (root**2 + 83657 - 2) % M == 0
print("first modular candidate: tau(D^2-1)", 7 * 2**len(odd_factors), "tau(D^2)", 83657)
