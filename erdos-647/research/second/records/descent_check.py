"""Certify every tight shift and each rounded divisor descent at the supplied tuples."""

import json
import sys
from math import isqrt, prod
from pathlib import Path

sys.dont_write_bytecode = True
RESEARCH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RESEARCH / "construction"))
import certify
import whole


def checked_factors(number, certificates, supplied=None):
    factors = certify.prime_powers(number) if supplied is None else supplied
    assert len({p for p, _ in factors}) == len(factors)
    assert all(p >= 2 and e >= 1 for p, e in factors)
    assert prod(p**e for p, e in factors) == number
    for p, _ in factors:
        certify.certify_prime(p, certificates)
    return factors


def positive_excesses(n, certificates, supplied=None):
    # Testing the strict inequality at n-2 keeps exactly the old shifts with
    # tau(n-k) >= k+1, after correcting the first two boundary terms.
    _, uncertain = whole.ambiguous(n - 2)
    rows = {}
    for k in (1, 2):
        value = certify.tau(checked_factors(n - k, certificates))
        if value > k:
            rows[k] = value
    for shifted, (smooth_count, remainder) in uncertain.items():
        k = shifted + 2
        supplied_factor = supplied.get(str(k)) if supplied is not None else None
        factors = checked_factors(remainder, certificates, supplied_factor)
        assert all(p > whole.B for p, _ in factors)
        value = smooth_count * certify.tau(factors)
        if value > k:
            rows[k] = value
    return rows


def divisors(factors):
    result = [1]
    for p, e in factors:
        result = [d * p**a for d in result for a in range(e + 1)]
    return result


def parity_maxima(n, rows):
    return [max((value - k, k) for k, value in rows.items() if (n-k) % 2 == parity)
            for parity in (1, 0)]


def first_failure(v, certificates):
    for k in range(1, min(v, 1001)):
        value = certify.tau(checked_factors(v-k, certificates))
        if value > k + 2:
            return k
    raise ValueError(f"no certificate of failure through shift 1000 at {v}")


def analyze(n, path):
    doc = json.loads(path.read_text()) if path is not None else None
    assert n % 360360 == 0
    if doc is not None:
        assert n == doc["n"] and doc["small_prime_bound"] == whole.B
    certificates = doc["primes"].copy() if doc else {}
    rows = positive_excesses(n, certificates, doc["factors"] if doc else None)
    failures = [[k, value] for k, value in sorted(rows.items()) if value > k+2]
    if path is not None:
        reference = json.loads(path.with_suffix(".result").read_text())
        assert failures == reference["violations_k_and_tau"]
    ties = sorted(k for k, value in rows.items() if value == k+2)
    assert {2, 4, 6} <= set(ties)
    last_at_least_tight = max(k for k, value in rows.items() if value >= k+2)
    strict_ties = [last_at_least_tight] if last_at_least_tight in ties else []
    if path is None:
        assert n == 177521263920 and strict_ties == [126]
        assert len(failures) == 13 and failures[0][0] == 7
    half = n // 2
    half_rows = positive_excesses(half, certificates)
    outputs = set()
    for b in ties:
        factors = checked_factors(n-b, certificates)
        ds = divisors(factors)
        assert len(set(ds)) == len(ds) == b+2
        for d in ds:
            if d > 1:
                outputs.update(v for v in (n//d, (n+d-1)//d) if 24 < v < n)
    stops = [first_failure(v, certificates) for v in sorted(outputs)]
    certify.check({"primes": certificates, "cases": []})
    return {"n": n, "input": "fourteen primes" if doc else "strict record endpoint",
            "ties": ties, "strict_ties": strict_ties, "parent_first_failure": failures[0][0],
            "parent_odd_even_max_and_shift": parity_maxima(n, rows),
            "half_odd_even_max_and_shift": parity_maxima(half, half_rows),
            "half_first_failure": min(k for k, value in half_rows.items() if value > k+2),
            "half_violations": sum(value > k+2 for k, value in half_rows.items()),
            "distinct_rounded_children_above_24": len(outputs), "largest_first_failure": max(stops)}


def check_small_parity_cases(limit=50000):
    counts = [0] * (limit+1)
    for d in range(1, limit+1):
        for m in range(d, limit+1, d):
            counts[m] += 1
    maxima = [0, 0]
    differences = []
    for t in range(2, limit+1):
        m = t-1
        maxima[m % 2] = max(maxima[m % 2], m+counts[m])
        if t % 2 == 0 and t >= 4:
            even, odd = (value-t for value in maxima)
            full = max(even, odd) <= 2
            relaxed = even <= 3 and odd <= 1
            if full != relaxed:
                square = isqrt(t-1)**2
                assert square % 2 == int(full)
                assert square+counts[square]-t == (2 if full else 3)
                differences.append(t)
            if t == 60:
                assert (odd, even) == (1, 4)
            if t == 120:
                assert (odd, even) == (3, 2)
    assert differences == [10, 18]


def main():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    check_small_parity_cases()
    paths = sorted((RESEARCH / "second/construct/runs").glob("*/fourteen-*.json"))
    cases = {int(path.stem.split("-")[1]): path for path in paths if path.with_suffix(".result").exists()}
    cases[177521263920] = None
    if len(sys.argv) > 1:
        if len(sys.argv) != 3 or sys.argv[1] != "--replay":
            raise ValueError("expected --replay <recorded JSONL>")
        for line in Path(sys.argv[2]).read_text().splitlines():
            record = json.loads(line)
            n = record["n"]
            assert json.loads(json.dumps(analyze(n, cases[n]))) == record
        print("Every recorded field verified.")
        return
    for n, path in sorted(cases.items()):
        result = analyze(n, path)
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
