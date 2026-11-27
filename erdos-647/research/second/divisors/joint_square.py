"""Build an offset for a square progression and directly check a short sieve run."""

import math
import subprocess
from pathlib import Path

from joint_cutoff import first


HERE = Path(__file__).resolve().parent
STEP = 32 * 27 * 25 * 7 * 11 * 13
SHIFTS = (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24)


def offset():
    modulus, value = STEP, STEP - 1
    for p in (17, 19, 23, 29, 31, 37, 41, 43):
        h = {k % p for k in SHIFTS}
        scores = [sum(x == 0 or (x*x+c) % p in h for x in range(p)) for c in range(p)]
        value = min(value + modulus*((c-value)*pow(modulus, -1, p) % p)
                    for c, score in enumerate(scores) if score == min(scores))
        modulus *= p
        print("prime", p, "forbidden roots", min(scores), "offset", value)
    return value


def direct(c, start, length, D, cap):
    primes = [p for p in range(2, cap+1) if all(p % j for j in range(2, math.isqrt(p)+1))]
    primorial = math.prod(primes)
    expected = set()
    for t in range(start, start + length):
        root = STEP*t+1
        n = root*root+c
        if math.gcd(root, primorial) > 1:
            continue
        if any(math.gcd((n-k)//k, primorial) > 1 for k in SHIFTS):
            continue
        if first(n, D) is None:
            expected.add((n, root))
    args = (STEP, start, length, D, cap, c, "square")
    output = subprocess.check_output([str(HERE / ".joint_progression"), *map(str, args)], text=True)
    got = {tuple(map(int, line.split()[1:])) for line in output.splitlines() if line.startswith("pass ")}
    assert got == expected
    print("direct comparison", start, length, D, cap, "matching endpoints", len(got))


if __name__ == "__main__":
    c = offset()
    assert c == 3140061475459708799 and c % STEP == STEP-1
    direct(c, 5000, 25000, 71, 53)
    direct(c, 12345, 50000, 67, 127)
