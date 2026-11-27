"""Exact gap below sqrt(n) in the small-divisor half of the only relevant shifts."""

import json
import math
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "construction"))
import certify
import whole


def closest(n, end):
    s = math.isqrt(n)
    R = n - s*s
    assert 0 < end < s - 1
    best = s
    t = 0
    while True:
        target = s*t - R + 1
        if target <= 0:
            u = 0
        else:
            u = (math.isqrt(t*t + 4*target) - t) // 2
            if u*(u + t) < target:
                u += 1
        if u >= best:
            return answer
        k = R - s*t + u*(u + t)
        if 1 <= k <= end:
            best = u
            answer = (s-u, k, t)
        t += 1


def brute_gap(n, end):
    for d in range(math.isqrt(n), 0, -1):
        k = n % d or d
        if k <= end and d*d <= n-k:
            return d


def small_check():
    for n in range(64, 10001):
        s = math.isqrt(n)
        end = s // 3
        d, k, t = closest(n, end)
        assert d == brute_gap(n, end)
        assert 1 <= k <= end and n-k == d*(2*s-d+t)
    print("cross-checked nearest small divisor on all 9937 endpoints from 64 through 10000",
          file=sys.stderr)


def divisors(factors):
    out = [1]
    for p, e in factors:
        old = out.copy()
        for j in range(1, e+1):
            out.extend(d * p**j for d in old)
    return sorted(out)


def classify_rows(path, primes, full=False):
    doc = json.loads(path.read_text())
    n = doc["n"]
    jmax = doc["ceiling"] - 3
    assert doc["ceiling"] == certify.max_tau(n)
    assert doc["small_prime_bound"] == primes[-1]
    extra = 16 if n % 16 == 0 else n % 128
    assert extra in (16, 56, 120)
    compulsory = (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24, extra)
    qs = []
    for h in compulsory:
        c, td = n-h, 1
        for p in (2, 3, 5, 7):
            if h % p:
                continue
            e = 0
            while c % p == 0:
                c //= p
                e += 1
            td *= e+1
        assert 2*td <= h+2
        certify.certify_prime(c, doc["primes"])
        qs.append(c)
    assert len(set(qs)) == 14
    certify.check({"primes": doc["primes"], "cases": []})
    failures = []
    for label, large in doc["factors"].items():
        k = int(label)
        small, rem = divmod(n-k, math.prod(p**e for p, e in large))
        assert rem == 0 and all(str(p) in doc["primes"] for p, _ in large)
        fac = list(large)
        for p in primes:
            if p*p > small:
                break
            if small % p:
                continue
            e = 0
            while small % p == 0:
                e += 1
                small //= p
            fac.append((p, e))
        if small > 1:
            assert small <= primes[-1]
            fac.append((small, 1))
        tau = math.prod(e+1 for p, e in fac)
        if tau > k+2:
            ds = divisors(fac)
            d = ds[k//2+1]
            assert d*d <= n-k and len(ds) == tau and len(set(ds)) == tau
            failures.append((d, k))
    if not failures:
        replay = whole.replay(doc)
        if replay["count_of_violations"] == 0:
            raise SystemExit(f"FULL SURVIVOR {n} IN {path}")
        raise AssertionError("the small-divisor and whole-certificate classifications differ")
    low, high = min(failures), max(failures)
    if full:
        replay = whole.replay(doc)
        assert {k for d, k in failures} == {k for k, tau in replay["violations_k_and_tau"]}
    d, k, t = closest(n, jmax)
    s = math.isqrt(n)
    assert (n-k) % d == 0 and d <= (n-k)//d and 1 <= k <= jmax
    return dict(n=n, J=jmax, sqrt_floor=s, gap=s-d, nearest=d, nearest_k=k, t=t,
                failures=len(failures), first_D=low[0], first_k=low[1],
                last_D=high[0], last_k=high[1])


if __name__ == "__main__":
    small_check()
    primes = certify.primes_to(65521)
    docs = {int(p.stem.split("-")[1]):p for p in (ROOT / "second/construct/runs").glob("*/fourteen-*.json")}
    for n, p in sorted(docs.items()):
        print(json.dumps(classify_rows(p, primes, "--full" in sys.argv)))
