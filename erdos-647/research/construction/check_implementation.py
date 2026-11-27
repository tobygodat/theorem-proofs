"""Compare the optimized sieve with direct arithmetic and the tail rule with a divisor sieve."""
import json
from pathlib import Path
import re
import subprocess
import sys

from certify import max_tau, probable_prime
from crt import rows
from structure import K
from whole import ambiguous


def direct(modulus, residue, start, count, forms, cutoff, branch):
    prime_table = [p for p in range(2, cutoff+1) if probable_prime(p)]
    counts = [0] * (forms+1)
    output = []
    for t in range(start, start+count):
        n = modulus*t+residue
        if any(any((n-k) % p == 0 for k in K[:forms]) for p in prime_table if modulus % p):
            continue
        counts[0] += 1
        for i, k in enumerate(K[:forms], 1):
            d = {8:16, 24:96}.get(k, k) if branch == 56 else k
            if not probable_prime((n-k)//d):
                break
            counts[i] += 1
        else:
            output.append([n, t])
    return counts, output


def check_run(binary, args, test_rows, modulus, forms, cutoff, branch):
    stdin = "".join(f"{r} {t} {c}\n" for r, t, c in test_rows) if args[0] == "--batch" else ""
    result = subprocess.run([binary, *map(str, args)], input=stdin, text=True, capture_output=True, check=True)
    counts = list(map(int, re.search(r"survivors_of_sieve_and_each_form ([0-9 ]+)", result.stderr)[1].split()))
    out = [list(map(int, v.split())) for v in result.stdout.splitlines()]
    expected = [direct(modulus, *row, forms, cutoff, branch) for row in test_rows]
    assert counts == list(map(sum, zip(*(v[0] for v in expected))))
    assert out == [item for v in expected for item in v[1]]
    return {"counts": counts, "matched": len(out), "multipliers": sum(c for _, _, c in test_rows)}


def check_tail():
    high = 20000
    d = [0] * (high+1)
    for i in range(1, high+1):
        for j in range(i, high+1, i):
            d[j] += 1
    for n in [24,25,2520,7777,19997]:
        ceiling, uncertain = ambiguous(n)
        assert ceiling == max(d[:n+1]) == max_tau(n)
        actual = {k for k in range(1,n+1) if d[n-k] > k+2}
        observed = {k for k, (t, c) in uncertain.items() if t*d[c] > k+2}
        assert actual == observed
    print("Tail and factor stripping agree with direct divisor enumeration at five n, including 24.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    binary = str(Path(sys.argv[1]).resolve())
    # The first test crosses a 262144-bit block boundary and ends partway through a word.
    odd = 27*25*7*11*13
    modulus = 64*odd
    r = 56*pow(odd,-1,64)%64*odd
    result1 = check_run(binary, [13, 1113, 262183, 5, 17, 56],
                        [(r, 1113, 262183)], modulus, 5, 17, 56)
    modulus = 64*27*25*49*11*13*17*19*23*29*31*37*41
    source = rows(0, 1, 10**22+1, 6*10**23)
    test_rows = [(r, t+2, c) for c, (r,t,_) in zip((137,900,2547), source)]
    result2 = check_run(binary, ["--batch",41,1,701,56,7], test_rows, modulus, 1, 701, 56)
    print(json.dumps({"block_boundary": result1, "high_n_crt": result2}))
    check_tail()
