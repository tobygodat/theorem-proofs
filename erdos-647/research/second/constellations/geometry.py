"""Enumerate the affine and dyadic incidences of jointly possible prime forms."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd
import json
from transfer import K, shapes


def profiles():
    ds = defaultdict(list)
    for k, d in shapes():
        ds[k].append(d)
    threes = [(k, d) for k in (9, 18) for d in ds[k] if k != d]
    fives = [(k, d) for k in (5, 10, 20) for d in ds[k] if k != d]
    for extra in (16, 56, 120):
        for three, five, de in product([None] + threes, [None] + fives, ds[extra]):
            d = {k:k for k in K}
            if extra != 16:
                d.update({8:16, 24:96})
            for pair in (three, five, (extra, de)):
                if pair is not None:
                    d[pair[0]] = pair[1]
            yield extra, tuple(d.items())


def primitive_line(P, Q):
    k, d = P
    j, e = Q
    a, b = k-j, e-d
    g = gcd(a,b)
    if a < 0:
        g = -g
    a, b = a//g, b//g
    return a, b, a*d+b*k


def main():
    profiles_count = Counter()
    min_spacing = Fraction(10)
    max_det = 0
    witness = None
    exceptions = defaultdict(set)
    largest_off_diagonal = 0
    columns = defaultdict(set)
    largest_column = Counter()
    possible_ap_offsets = set()
    for extra, pts in profiles():
        profiles_count[extra] += 1
        assert len(pts) == len({d for k,d in pts}) == 14
        dyadic = Counter((d-k, d//(d&-d)) for k,d in pts)
        columns[extra].add(len(dyadic))
        largest_column[extra] = max(largest_column[extra], max(dyadic.values()))
        lines = defaultdict(set)
        for P, Q in combinations(pts, 2):
            k,d = P
            j,e = Q
            min_spacing = min(min_spacing, Fraction(max(d,e),min(d,e)))
            if (k-j) % (e-d) == 0:
                possible_ap_offsets.add((k-j)//(e-d))
            lines[primitive_line(P,Q)].update((P,Q))
        for line, points in lines.items():
            if line == (1,-1,0):
                continue
            largest_off_diagonal = max(largest_off_diagonal,len(points))
            if len(points) >= 3:
                exceptions[line].update(points)
        for P,Q,R in combinations(pts,3):
            (k,d),(j,e),(m,v) = P,Q,R
            area = abs((d-e)*(m-j)-(k-j)*(v-e))
            if area > max_det:
                max_det,witness = area,(P,Q,R)

    max_gcd = max(gcd(*(k-g[0] for k in g[1:])) for g in combinations(K+(16,),4))
    assert (max_det,largest_off_diagonal,len(exceptions),max_gcd) == (5641152,3,13,6)
    assert min_spacing == Fraction(25,24)
    return {
        'profiles_in_superset': profiles_count,
        'maximum_determinant': max_det, 'attaining_triple': witness,
        'maximum_non_diagonal_collinearity': largest_off_diagonal,
        'non_diagonal_triple_lines': [
            {'a_d_plus_b_k_equals_c':key,'pairs_k_d':sorted(exceptions[key])}
            for key in sorted(exceptions)],
        'maximum_difference_gcd_of_four_normal_shifts': max_gcd,
        'integral_intercepts_allowing_two_for_large_modulus': sorted(possible_ap_offsets),
        'minimum_ratio_of_distinct_denominators': str(min_spacing),
        'possible_dyadic_column_counts': {k:sorted(v) for k,v in columns.items()},
        'max_entries_in_one_dyadic_column': largest_column
    }


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
