"""Exhaustive finite checks of the valuation atoms and stopped expansion."""

from collections import Counter
from fractions import Fraction
from math import prod


PRIMES = ((3, 2), (5, 2), (7, 1))
PERIOD = prod(p**e for p, e in PRIMES)
LABELS = (1, 2, 3, 4, 5, 6)
AUX = 8


def valuation(n, p, cap):
    v = 0
    while v < cap and n % p == 0:
        n //= p
        v += 1
    return v


def rows(label):
    return [h for h, (p, _) in enumerate(PRIMES) if label == AUX or label <= p]


def atom_mass(observations):
    mass = Fraction(1)
    for h, (p, cap) in enumerate(PRIMES):
        tested = [(k, v) for k, i, v in observations if i == h]
        vmax = max((v for _, v in tested), default=0)
        residue = next((k % p**vmax for k, v in tested if v == vmax), 0)
        forbidden = set()
        for k, v in tested:
            if (k - residue) % p**v:
                return 0
            if v < vmax and (k - residue) % p**(v + 1) == 0:
                return 0
            if v == vmax and v < cap:
                forbidden.add(((k - residue) // p**vmax) % p)
        mass *= Fraction(p - len(forbidden), p**(vmax + 1))
    return mass


def check_atoms():
    comparisons = 0
    for ordered in ((AUX, 1, 3), (2, 5, AUX), (AUX, 2, 4, 5)):
        queries = [(k, h) for k in ordered for h in rows(k)]
        for length in range(len(queries) + 1):
            counter = Counter()
            for n in range(PERIOD):
                marks = tuple((k, h, valuation(n - k, *PRIMES[h])) for k, h in queries[:length])
                counter[marks] += 1
            for marks, points in counter.items():
                assert atom_mass(marks) == Fraction(points, PERIOD)
                comparisons += 1
    return comparisons


def check_tree():
    checks = 0
    cases_with_cutoff_error = 0
    cases_with_overflow = 0
    for n in range(PERIOD):
        values = {
            k: {h: valuation(n - k, *PRIMES[h]) for h in rows(k)} for k in (*LABELS, AUX)
        }
        fails = {k: 2 * prod(1 + v for v in values[k].values()) > k + 2 for k in LABELS}
        aux = int(prod(1 + v for v in values[AUX].values()) <= 4)
        true_value = aux * int(not any(fails.values()))

        for limit, depth in ((7, 2), (50, 3), (225, 5), (PERIOD, len(LABELS) + 1)):
            def examine(k, maxima):
                lifted = list(maxima)
                for h, v in values[k].items():
                    lifted[h] = max(lifted[h], v)
                    if prod(p**a for (p, _), a in zip(PRIMES, lifted)) > limit:
                        return None
                return lifted

            def subtree(start, level, maxima):
                if level == depth:
                    return 0, 1, 0
                kept, remainder, overflow = 1, 0, 0
                for i in range(start, len(LABELS)):
                    k = LABELS[i]
                    lifted = examine(k, maxima)
                    if lifted is None:
                        remainder += 1
                        overflow += 1
                    elif fails[k]:
                        approx, cost, crossed = subtree(i + 1, level + 1, lifted)
                        kept -= approx
                        remainder += cost
                        overflow += crossed
                return kept, remainder, overflow

            initial = examine(AUX, [0] * len(PRIMES))
            if initial is None:
                kept, remainder, overflow = 0, 1, 1
            else:
                kept, remainder, overflow = subtree(0, 0, initial)
                kept *= aux
                remainder *= aux
            assert abs(true_value - kept) <= remainder
            if limit == PERIOD:
                assert kept == true_value and remainder == 0
            cases_with_cutoff_error += kept != true_value
            cases_with_overflow += overflow > 0
            checks += 1
    assert cases_with_cutoff_error > 0 and cases_with_overflow > 0
    return checks, cases_with_cutoff_error, cases_with_overflow


if __name__ == "__main__":
    print("Exact partial-configuration probabilities:", check_atoms())
    print("Stopped trees, nonzero cutoff errors, and overflows:", *check_tree())
