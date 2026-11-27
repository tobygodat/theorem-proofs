"""Replay a square-root divisor count and the necessary primes in its certificates."""

from bisect import bisect_right
from decimal import Decimal, localcontext
import json
from math import isqrt, prod
from pathlib import Path
import sys

sys.dont_write_bytecode = True
RESEARCH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RESEARCH / 'prime-branches'))
from certificate import primes, proven_primes


SOURCE = RESEARCH / 'second/construct/runs/larger41/fourteen-5640244677431224654591717920.json'
COMPULSORY = {k: k for k in (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 24)}
COMPULSORY[20] = 100


def split_small(value):
    factors = []
    for p in primes():
        if value % p:
            continue
        e = 0
        while value % p == 0:
            value //= p
            e += 1
        factors.append((p, e))
        if value == 1:
            break
    return factors, value


def prime_needed(k, factors, bound):
    divisors = [1]
    for p, e in factors:
        old = len(divisors)
        extended = divisors.copy()
        for a in range(1, e + 1):
            power = p**a
            stop = bisect_right(divisors, bound // power)
            extended.extend(d * power for d in divisors[:stop])
        divisors = sorted(extended)
        if 2 * len(divisors) > k + 2:
            return {'k': k, 'least_prime_cutoff': p, 'B_before': old,
                    'B_at': len(divisors), 'tau': prod(a + 1 for _, a in factors)}
    return None


def main():
    doc = json.loads(SOURCE.read_text())
    n = doc['n']
    bound = isqrt(n)
    certified = proven_primes(doc['primes'])
    small_bound = doc['small_prime_bound']
    assert primes()[-1] == small_bound
    fixed = {}
    for k, g in sorted(COMPULSORY.items()):
        q, remainder = divmod(n - k, g)
        assert remainder == 0 and q in certified and g % q and 2 <= q
        small, rest = split_small(g)
        tau = 2 * prod(e + 1 for _, e in small)
        assert rest == 1 and tau <= k + 2
        fixed[k] = {'fixed_factor': g, 'prime_cofactor': q, 'tau': tau}

    with localcontext() as ctx:
        ctx.prec = 50
        exponent = Decimal(1).exp() * Decimal(2).ln()
        critical_value = (exponent * Decimal(bound).ln().ln()).exp()
    band = int(critical_value)
    assert band == 683
    all_rows = []
    for k in range(1, 1441):
        small, rough = split_small(n - k)
        record = doc['factors'].get(str(k))
        if record is None:
            upper_omega = 0
            minimum = 1
            while minimum * (small_bound + 1) <= rough:
                minimum *= small_bound + 1
                upper_omega += 1
            tau_upper = prod(e + 1 for _, e in small) * 2**upper_omega
            # Here floor(sqrt(n)) is also floor(sqrt(n-k)), and no n-k is a square.
            assert bound**2 < n - k < (bound + 1)**2
            assert tau_upper <= k + 2
            continue
        large = sorted((p, e) for p, e in record)
        assert all(p > small_bound and p in certified and e >= 1 for p, e in large)
        assert len({p for p, _ in large}) == len(large)
        assert prod(p**e for p, e in large) == rough
        factors = small + large
        assert prod(p**e for p, e in factors) == n - k
        assert bound**2 < n - k < (bound + 1)**2
        row = prime_needed(k, factors, bound)
        tau = prod(e + 1 for _, e in factors)
        assert (row is not None) == (tau > k + 2)
        if row:
            all_rows.append(row)

    selected = [r for r in all_rows if r['k'] in (693, 828, 864, 1056, 1064)]
    assert len(selected) == 5 and all(band < r['k'] <= 2 * band for r in selected)
    product = prod(r['least_prime_cutoff'] for r in selected)
    assert product == 972506841314529335587516694607933651341
    assert product > n
    protected = [r for r in all_rows if r['least_prime_cutoff'] > 1440]
    strongest = prod(r['least_prime_cutoff'] for r in protected)
    assert strongest > n**11 and len(protected) == 50
    print(json.dumps({'n': n, 'D': bound, 'critical_band_floor': band,
                      'certified_primes_above_2': len(certified) - 1,
                      'fourteen_prime_cofactors': fixed, 'five_rows': selected,
                      'five_row_minimum_modulus_lower_bound': product,
                      'failures_in_closed_scan_1_to_1440': len(all_rows),
                      'failures_in_critical_band': sum(band < r['k'] <= 2 * band for r in all_rows),
                      'rows_requiring_a_prime_above_1440': len(protected),
                      'modulus_lower_bound_for_these_rows': strongest}, indent=2))


if __name__ == '__main__':
    main()
