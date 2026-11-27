"""Search actual early prime tuples after protecting three specific middle shifts."""

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent.parent / "construction"))
import certify
import whole


MODULUS = 2**8 * 3**5 * 5**2 * 7**2 * math.prod((11, 13, 17, 19, 23, 29, 31))
SHIFTS = (1, 2, 3, 4, 5, 6, 18, 24)
SECOND_SHIFTS = (1, 2, 3, 4, 5, 6, 8, 9, 18, 24)
LOW = 10**22 // MODULUS + 1


def scan(number, start, shifts, segment=2_000_000):
    primes = certify.primes_to(5000)
    roots = {
        p: [pow(MODULUS // k, -1, p) for k in shifts]
        for p in primes if MODULUS % p
    }
    candidates = []
    for base in range(start, start + number, segment):
        length = min(segment, start + number - base)
        survivors = bytearray(b"\1") * length
        for p, residues in roots.items():
            for residue in residues:
                first = (residue - base) % p
                survivors[first::p] = bytes(len(range(first, length, p)))
        first = survivors.find(1)
        while first != -1:
            n = MODULUS * (base + first)
            if all(certify.probable_prime(n // k - 1) for k in shifts):
                candidates.append(n)
            first = survivors.find(1, first + 1)
    return candidates


def make(start, number, results, shifts):
    ns = scan(number, start, shifts)
    doc = {"start": start, "number": number, "modulus": MODULUS,
           "shifts": shifts, "candidates": [], "primes": {}}
    for n in ns:
        for k in shifts:
            certify.certify_prime(n // k - 1, doc["primes"])
        factors = certify.prime_powers(n // 120 - 1)
        for p, _ in factors:
            certify.certify_prime(p, doc["primes"])
        item = {"n": n, "cofactor_120": factors}
        if certify.tau(factors) <= 7:
            item["all_shifts"] = whole.make(n)
        doc["candidates"].append(item)
    results.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    return check(doc, False)


def check(doc, rerun):
    shifts = tuple(doc["shifts"])
    if doc["modulus"] != MODULUS or shifts not in (SHIFTS, SECOND_SHIFTS):
        raise ValueError("wrong progression or prime forms")
    certify.check({"primes": doc["primes"], "cases": []})
    proven = {2} | set(map(int, doc["primes"]))
    start, number = doc["start"], doc["number"]
    rows = doc["candidates"]
    endpoints = [row["n"] for row in rows]
    assert len(endpoints) == len(set(endpoints))
    if rerun:
        assert scan(number, start, shifts) == endpoints
    complete = []
    for row in rows:
        n = row["n"]
        assert n > 10**22 and n % MODULUS == 0 and start <= n // MODULUS < start + number
        for k in shifts:
            prime = n // k - 1
            assert prime in proven and math.gcd(k, prime) == 1
            assert 2 * certify.tau(certify.prime_powers(k)) <= k + 2
        fac = row["cofactor_120"]
        assert len(fac) == len({p for p, _ in fac})
        assert all(p in proven and e > 0 for p, e in fac)
        assert math.prod(p ** e for p, e in fac) == n // 120 - 1
        assert math.gcd(n // 120 - 1, 120) == 1
        assert ("all_shifts" in row) == (16 * certify.tau(fac) <= 122)
        if "all_shifts" in row:
            assert row["all_shifts"]["n"] == n
            outcome = whole.replay(row["all_shifts"])
            bad = outcome["violations_k_and_tau"]
            assert not set(shifts + (120,)).intersection(k for k, _ in bad)
            complete.append({
                "n": n, "violations": len(bad), "first": bad[0][0] if bad else None,
                "last": bad[-1][0] if bad else None, "all_bad_shifts": bad,
            })
    return {"start": start, "number": number, "prime_shifts": shifts, "verified": len(rows),
            "passing_120": len(complete), "completely_checked": complete}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--number", type=int)
    parser.add_argument("--start", type=int, default=LOW)
    parser.add_argument("--rescan", action="store_true")
    parser.add_argument("--protect-8-9", action="store_true")
    args = parser.parse_args()
    if args.number is not None:
        shifts = SECOND_SHIFTS if args.protect_8_9 else SHIFTS
        output = make(args.start, args.number, args.certificate, shifts)
    else:
        output = check(json.loads(args.certificate.read_text()), args.rescan)
    print(json.dumps(output, separators=(",", ":")))
