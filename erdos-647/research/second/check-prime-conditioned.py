"""Replay the conditioned residue calculation on complete finite periods."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod


PRIMES = (7, 11, 13, 17)
LABELS = (1, 2, 3, 4, 5, 6)
THRESHOLDS = {1: 0, 2: 1, 3: 2, 4: 1, 5: 2, 6: 3}
PRODUCT_LIMIT = 1500


def first_hits(k, hits):
    t = THRESHOLDS[k]
    return len(hits) >= t and prod(hits[:t]) <= PRODUCT_LIMIT


def check(special):
    other = tuple(k for k in LABELS if k not in special)
    model = Counter()
    restrictions = [tuple(r for r in range(p) if r not in special) for p in PRIMES]
    for residues in product(*restrictions):
        passed = tuple(k for k in other if first_hits(k, [p for p, r in zip(PRIMES, residues) if r == k]))
        model[passed] += 1

    actual = Counter()
    for n in range(prod(PRIMES)):
        if any((n - s) % p == 0 for p in PRIMES for s in special):
            continue
        passed = tuple(k for k in other if first_hits(k, [p for p in PRIMES if (n - k) % p == 0]))
        actual[passed] += 1
    assert model == actual
    total = prod(p - len(special) for p in PRIMES)
    assert sum(actual.values()) == total

    def joint(labels):
        return Fraction(sum(v for mask, v in actual.items() if all(k in mask for k in labels)), total)

    marginals = {k: joint((k,)) for k in other}
    u = Fraction(1, 3)
    exact = sum((1 - u) ** len(mask) * v for mask, v in actual.items()) / total
    assert exact <= prod(1 - u * marginals[k] for k in other)
    partial = 1
    for rank in range(1, len(other) + 1):
        for labels in combinations(other, rank):
            term = joint(labels)
            assert term <= prod(marginals[k] for k in labels)
            partial += (-u) ** rank * term
        assert partial <= exact if rank % 2 else partial >= exact
    assert partial == exact

    # A disjoint prime with a nonconstant, nonnegative Selberg square weight.
    outer = 19
    coefficient = Fraction(-3, 5)
    weight_mean = 1 + Fraction(len(special), outer) * ((1 + coefficient) ** 2 - 1)
    joint_sum = Fraction(0)
    for residue in range(prod(PRIMES)):
        if any((residue - s) % p == 0 for p in PRIMES for s in special):
            continue
        hits = sum(first_hits(k, [p for p in PRIMES if (residue - k) % p == 0]) for k in other)
        weighted_outer = sum((1 + coefficient * ((residue + i * prod(PRIMES)) % outer in special)) ** 2 for i in range(outer))
        joint_sum += (1 - u) ** hits * weighted_outer
    assert joint_sum / (prod(PRIMES) * outer) == Fraction(total, prod(PRIMES)) * exact * weight_mean
    return total, len(model)


if __name__ == '__main__':
    for spec in ((2,), (1, 4), (1, 3, 5)):
        print(spec, *check(spec))
