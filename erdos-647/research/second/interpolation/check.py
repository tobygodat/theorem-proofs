"""Check the prime placements and the congruences in the interpolation note."""

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
CONSTRUCTION = Path(__file__).resolve().parents[2] / "construction"
sys.path.insert(0, str(CONSTRUCTION))
import certify


def primes_through(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, math.isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = b"\x00" * ((limit - p * p) // p + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def primes_inclusive(left, right):
    sieve = bytearray(b"\x01") * (right - left + 1)
    for p in primes_through(math.isqrt(right)):
        start = max(p * p, -(-left // p) * p)
        if start <= right:
            sieve[start - left :: p] = b"\x00" * ((right - start) // p + 1)
    return [left + i for i, is_prime in enumerate(sieve) if is_prime]


def band(k, multiplier):
    # The strict bound on the displacement is multiplier * k^(11/20).
    target = multiplier**20 * k**11
    lo, hi = 0, 1
    while hi**20 < target:
        hi *= 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**20 < target:
            lo = mid
        else:
            hi = mid
    return primes_inclusive(k + 1, k + lo)


def actual_endpoint():
    data = json.loads((CONSTRUCTION / "results/prime_tuple_1.json").read_text())
    n = data["n"]
    proofs = data["primes"].copy()
    early = {
        1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 8: 16, 9: 9, 10: 10,
        12: 12, 18: 18, 20: 20, 24: 96, 56: 7168,
    }
    for h, d in early.items():
        prime, remainder = divmod(n - h, d)
        assert remainder == 0 and str(prime) in proofs
        assert math.gcd(d, prime) == 1 and 2 * certify.tau(certify.prime_powers(d)) <= h + 2

    def exact_tau(m):
        factors = certify.prime_powers(m)
        assert math.prod(p**e for p, e in factors) == m
        for p, _ in factors:
            certify.certify_prime(p, proofs)
        return certify.tau(factors)

    k = 50_000_000
    primes = band(k, 3)
    inner = set(band(k, 1))
    ceiling = 2 * certify.max_tau(n // k)
    maximum = certify.max_tau(n)
    product_hits = 0
    analytic_hits = 0
    two_hits = 0
    min_shift = k
    checked = {}
    for p in primes:
        r = n % p
        if 1 <= r <= k:
            product_hits += 1
            min_shift = min(min_shift, r)
        if p in inner and (min(r, p - r) * k) ** 20 >= p**20 * k**11:
            assert 1 <= r <= k
            analytic_hits += 1
        if p in inner and 1 <= r <= 2 * k - p:
            # p^2 > 2k, so the denominator (2k)! has valuation one.
            two_hits += 1
        stop = 2 * k if p in inner else k
        for h in range(r or p, stop + 1, p):
            assert (n - h) % p == 0
            if h + 2 < ceiling:
                value = exact_tau(n - h)
                checked[h] = value
                assert value <= h + 2
    first_failure = next(h for h in range(1, 57) if exact_tau(n - h) > h + 2)
    certify.check({"primes": proofs, "cases": []})
    return {
        "endpoint": n, "prime_forms_checked": len(early), "first_failure": first_failure,
        "first_failure_tau": exact_tau(n - first_failure),
        "K": k, "maximum_tau_through_n": maximum, "band_cofactor_tau_bound": ceiling,
        "band_primes": len(primes), "band_primes_hitting_first_K": product_hits,
        "minimum_hit_shift_in_first_K": min_shift, "inner_band_primes": len(inner),
        "inner_primes_outside_Konyagin_arc": analytic_hits,
        "inner_primes_dividing_binomial_by_two_multiples": two_hits,
        "small_hits_factored": sorted(checked.items()),
    }


def crt_prefix(k, w_limit, a):
    bound = 2 * k
    y = max(65 * a, math.isqrt(a * bound + 1))
    lcm = math.lcm(*range(1, bound + 1))
    support = [p for p in primes_through(bound) if p > y]
    prime_product = math.prod(support)
    small_modulus = (lcm // prime_product) ** 2
    large_modulus = prime_product**2
    r = small_modulus * (-pow(a * small_modulus, -1, large_modulus) % large_modulus)
    assert a in primes_through(2 * w_limit) and w_limit < a <= 2 * w_limit
    for h in range(1, bound + 1):
        extra = math.gcd(a * h + 1, prime_product)
        d = h // math.gcd(h, prime_product) * extra
        assert extra == 1 or extra in support
        assert (r - h) % d == 0 and lcm % d == 0
        assert math.gcd((r - h) // d, lcm) == 1
        assert 2 * certify.tau(certify.prime_powers(d)) <= h + 2
    outer = band(k, 3)
    for p in outer:
        j = r % p
        assert 1 <= j <= k and j + p <= bound
        assert a * min(j, p - j) >= p - 1
    rational_points = 0
    for p in support:
        for w in range(2, w_limit + 1):
            u = w * p
            if not (u > k and (u - k) ** 5 <= k**4):
                continue
            rational_points += 1
            for top in (r, r - 1):
                for q in range(1, w_limit + 1):
                    rem = top * q % u
                    assert 2 * a * w * w_limit * min(rem, u - rem) >= u * q
    return {
        "K": k, "prefix_length": bound, "W": w_limit, "A": a, "Y": y,
        "controlled_large_primes": len(support), "band_primes_with_two_legal_labels": len(outer),
        "prime_products_checked_against_every_denominator": rational_points,
        "modulus_bits": (lcm**2).bit_length(),
    }


def factorial_removal(n, width, cutoff):
    factors = [dict(certify.prime_powers(n - h)) for h in range(1, width + 1)]
    primes = primes_through(cutoff)
    exceptional = {max(range(width), key=lambda h: factors[h].get(p, 0)) for p in primes}
    for p in primes:
        total = sum(f[p] for i, f in enumerate(factors) if i not in exceptional and p in f)
        power, bound = p, 0
        while power < width:
            bound += (width - 1) // power
            power *= p
        assert total <= bound


def binomial_example():
    k = 200_000
    n = k * k + 3 * k // 7
    divisors = certify.max_tau(n)
    assert divisors**5 < k**4
    w_limit = 3
    products = {}
    outside = []
    for p in primes_through(k):
        for w in range(2, w_limit + 1):
            u = w * p
            if u <= k or (u - k) ** 5 >= k**4:
                continue
            assert u not in products
            products[u] = p
            for q in range(1, w_limit + 1):
                rem = q * (n - 1) % u
                if min(rem, u - rem) ** 5 * k <= (u * q) ** 5:
                    break
            else:
                h = n % p
                assert p * p > k and k // p == w - 1
                assert h**5 > k**4 and h + (w - 1) * p <= k < h + w * p
                outside.append(p)
    assert len(set(products.values())) == len(products) and len(set(outside)) == len(outside)
    return {"n": n, "K": k, "illustrative_W": w_limit, "eligible_prime_products": len(products),
            "outside_all_arcs_and_hitting_only_passing_shifts": len(outside),
            "maximum_tau_through_n": divisors}


def in_range_example():
    exponent = 521
    assert exponent in primes_through(exponent)
    p = 2**exponent - 1
    residue = 4
    for _ in range(exponent - 2):
        residue = (residue * residue - 2) % p
    assert residue == 0
    k = p - 1
    modulus = math.lcm(*range(1, 121)) ** 2
    n = (k * k + k // 2) // modulus * modulus
    assert 6 * modulus < p and k * k <= n < 2 * k * k
    for h in range(1, 121):
        assert n % h == 0 and math.gcd(n // h - 1, modulus) == 1
    j = n % p
    assert 3 * min(j, p - j) > p and j + p <= 2 * k
    assert n - j == p * (p - 2) and n - j - p == p * (p - 3)
    assert (j + 2) ** 2 >= 16 * (p - 2)
    return {"p": "2^521-1", "K": "p-1", "local_roughness": 120,
            "endpoint_decimal_digits": len(str(n)), "confirmed_band_prime": 1,
            "passing_multiples_in_binomial_numerator": 2}


def selberg_identity(z):
    mu = [0] * (z + 1)
    phi = [0] * (z + 1)
    for d in range(1, z + 1):
        factors = certify.prime_powers(d)
        mu[d] = 0 if any(e > 1 for _, e in factors) else (-1) ** len(factors)
        phi[d] = math.prod((p - 1) * p ** (e - 1) for p, e in factors)
    g = sum(Fraction(mu[d] ** 2, phi[d]) for d in range(1, z + 1))
    weights = {d: d * sum(Fraction(mu[r // d] * mu[r], phi[r]) / g for r in range(d, z + 1, d))
               for d in range(1, z + 1)}
    assert weights[1] == 1
    assert sum(a * b / math.lcm(d, e) for d, a in weights.items()
               for e, b in weights.items()) == 1 / g


def sifted_example():
    k = 10**11
    n = k * k + k // 3
    r = 4096
    left = k // 2 + 1
    right = (k * (8 * r + 1) - 1) // (16 * r)
    primes = primes_inclusive(left, right)
    maximum = certify.max_tau(n)
    assert 4 * r * maximum < k
    passing = 0
    for p in primes:
        t = (n - 1) % p
        if 2 * r * min(t, p - t) > p:
            h = t + 1
            assert h > maximum and h + p <= k < h + 2 * p
            assert (n - h) % p == 0 and k // p == 1
            passing += 1
    return {"K": k, "n": n, "R": r, "primes_in_interval": len(primes),
            "primes_outside_arc_with_two_passing_shifts": passing, "maximum_tau_through_n": maximum}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    for n, width, cutoff in [(363, 83, 50), (100_001, 230, 230), (8_382_032, 160, 103)]:
        factorial_removal(n, width, cutoff)
    for z in (11, 23, 47):
        selberg_identity(z)
    print(json.dumps({"actual": actual_endpoint(), "binomial": binomial_example(),
                      "sifted": sifted_example(), "selberg_identity_cutoffs": [11, 23, 47],
                      "in_range": in_range_example(),
                      "crt": [crt_prefix(512, 2, 3), crt_prefix(2048, 3, 5)],
                      "factorial_removal_examples": 3}, indent=2))
