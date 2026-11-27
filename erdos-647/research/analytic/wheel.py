"""Compute the exact fixed-shift exclusions modulo 360360 * 17 * 19 * 23 * 29."""

import argparse
import csv
import gzip
import hashlib
import json
from itertools import combinations_with_replacement, product
from math import gcd, prod
from pathlib import Path
from urllib.request import urlopen


BASE = 360360
EXTRA = (17, 19, 23, 29)
PERIOD = prod(EXTRA)
MODULUS = BASE * PERIOD
POWERS = ((2, 3), (3, 2), (5, 1), (7, 1), (11, 1), (13, 1)) + tuple(
    (p, 1) for p in EXTRA
)
PRIMES = tuple(p for p, _ in POWERS)
EXPONENTS = tuple(e for _, e in POWERS)
PUBLISHED_URL = (
    "https://raw.githubusercontent.com/fjordmindlabs/math/"
    "cafed67b9b71e29a39f3dc231531ff23d6225084/"
    "erdos647-sparse/data/rung4_survivors.json.gz"
)
PUBLISHED_SHA256 = "b8ea51bf8df0a552ea2b46ce0fbae1c0d97aabc0c7ba178bfa64f9894ec52b4e"


def divisor_count(exponents):
    return prod(e + 1 for e in exponents)


def divisor_count_product(left, right):
    return prod(a + b + 1 for a, b in zip(left, right))


def exceptional_cofactors():
    # If tau(d*u) < 2*tau(d), all primes of u divide d and Omega(u) <= max v_p(d).
    possible = []
    for count in range(max(EXPONENTS) + 1):
        for factors in combinations_with_replacement(PRIMES, count):
            exponents = tuple(factors.count(p) for p in PRIMES)
            if divisor_count_product(EXPONENTS, exponents) < 2 * divisor_count(EXPONENTS):
                possible.append((prod(factors), exponents))
    return possible


def enumerate_classes():
    assert prod(p**e for p, e in POWERS) == MODULUS
    cofactors = exceptional_cofactors()
    best = [None] * PERIOD
    tau = {}
    for es in product(*(range(a + 1) for a in EXPONENTS)):
        d = prod(p**e for p, e in zip(PRIMES, es))
        tau[d] = divisor_count(es)
        largest_k = 2 * tau[d] - 3
        a = gcd(d, BASE)
        if largest_k < a:
            continue
        m = d // a
        inverse = pow(BASE // a, -1, m)
        counts = [(u, divisor_count_product(es, fs)) for u, fs in cofactors]
        for k in range(a, largest_k + 1, a):
            u = max((value for value, count in counts if count <= k + 2), default=0)
            certificate = (k + d * u, k, d, u)
            # d | BASE*t-k iff t = (k/a)*(BASE/a)^(-1) modulo m.
            first = (k // a * inverse) % m
            for t in range(first, PERIOD, m):
                if best[t] is None or certificate < best[t]:
                    best[t] = certificate
    return best, tau


def verify(best, tau):
    last_k = 2 * tau[MODULUS] - 3
    survivors = []
    for t, certificate in enumerate(best):
        r = BASE * t
        if certificate is None:
            # This independent gcd test also proves that no larger k can improve the list.
            assert all(
                2 * tau[gcd(MODULUS, r - k)] <= k + 2
                for k in range(1, last_k + 1)
            )
            survivors.append(t)
        else:
            threshold, k, d, u = certificate
            assert MODULUS % d == 0 and (r - k) % d == 0
            assert 2 * tau[d] > k + 2 and threshold == k + d * u
            first_positive = r if r else MODULUS
            assert first_positive > threshold
    assert len(survivors) == 4374
    print(f"{PERIOD:,} residue classes of n/{BASE}; {len(survivors):,} survive")
    print(f"All surviving classes independently tested at every k <= {last_k}")
    print(f"Largest certificate threshold: {max(c for c in best if c)[0]:,}")
    print("Every discarded class starts above its own threshold")


def residues(t):
    return tuple(BASE * t % p for p in EXTRA)


def compare_published(best, csv_path):
    with urlopen(PUBLISHED_URL, timeout=15) as response:
        data = response.read()
    assert hashlib.sha256(data).hexdigest() == PUBLISHED_SHA256
    old = {tuple(row) for row in json.loads(gzip.decompress(data))["mod23_29"]}
    new = {residues(t) for t, cert in enumerate(best) if cert is None}
    removed = old - new
    assert len(old) == 4431 and new <= old and len(removed) == 57
    rows = []
    for t, certificate in enumerate(best):
        cs = residues(t)
        if cs in removed:
            threshold, k, d, u = certificate
            rows.append((*cs, t, k, d, u, threshold))
    print("Published list compared directly: exactly 57 additional exclusions")
    if csv_path:
        with csv_path.open("w", newline="") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(("n_mod_17", "n_mod_19", "n_mod_23", "n_mod_29",
                             "n_over_360360_mod_215441", "shift", "divisor",
                             "largest_good_cofactor", "threshold"))
            writer.writerows(sorted(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-published", action="store_true")
    parser.add_argument("--write-difference", type=Path, metavar="CSV")
    args = parser.parse_args()
    certificates, divisor_counts = enumerate_classes()
    verify(certificates, divisor_counts)
    if args.compare_published or args.write_difference:
        compare_published(certificates, args.write_difference)
