"""Finite and exact checks for the multiscale and external-sieve estimates."""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod
import json


def logarithm_bounds(x, terms=48):
    t = (x - 1) / (x + 1)
    middle = 2 * sum(t ** (2 * i + 1) / (2 * i + 1) for i in range(terms))
    radius = 2 * abs(t) ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))
    return middle - radius, middle + radius


def scale_interval(coefficient, bounds):
    return tuple(sorted(coefficient * side for side in bounds))


def certificates():
    # A rational alternative to s=1/log(2) gives a direct strict crossing.
    beta = Q(189, 100)
    moment = Q(3, 2)
    c = beta - 1
    sqrt_upper = Q(141422, 100000)
    sqrt_lower = Q(141421, 100000)
    assert sqrt_lower**2 < 2 < sqrt_upper**2
    mesh = Q(1, 2000)
    epsilon = Q(1, 10000)
    # On (H_(i+1),H_i], sum k^-s from the lower endpoint. Worst bin is
    # the first one having t=1, starting at exponent beta-mesh.
    rho_upper = (1 - moment) * (beta - mesh) + 2 * sqrt_upper - 1 + moment * epsilon
    assert rho_upper < Q(886, 1000) < Q(888, 1000) < c
    # Sum_{i>=0} 1/i! with rational tail, and independent ln(2) enclosure.
    term = Q(1)
    exp_lower = term
    for j in range(1, 21):
        term /= j
        exp_lower += term
    exp_upper = exp_lower + (term / 21) / (1 - Q(1, 22))
    ln2_lower, ln2_upper = logarithm_bounds(Q(2))
    height_lo, height_hi = exp_lower * ln2_lower, exp_upper * ln2_upper
    assert Q(188416, 100000) < height_lo < height_hi < Q(188418, 100000)
    a, b, theta = Q(11, 50), Q(53, 200), Q(49, 100)
    scores = [
        scale_interval(a / theta, logarithm_bounds(theta / a - 1)),
        scale_interval(-a / ((4 - 1 / b) * theta), logarithm_bounds(b / a)),
        scale_interval(-a * (1 / theta - 1 / b) / (4 - 1 / b),
                       logarithm_bounds((theta - a) / (theta - b))),
    ]
    score_lo = sum(item[0] for item in scores)
    score_hi = sum(item[1] for item in scores)
    assert Q(2987, 100000) < score_lo < score_hi < Q(2989, 100000)
    cube_lower, cube_upper = Q(125992, 100000), Q(125993, 100000)
    assert cube_lower**3 < 2 < cube_upper**3
    window_gap = Q(47, 300) - Q(51, 100) * (cube_upper - 1)
    assert window_gap > Q(241, 10000) > Q(1, 50)
    # Elementary 14-root upper/lower sieve. The step ratio for the
    # relative-gap bounds is at most exp(-2/3) once 10e/51 < exp(-.6).
    assert exp_upper < Q(272, 100)
    assert 10 * exp_upper / 51 < Q(54, 100)
    assert (Q(54, 100) ** 51 / (1 - Q(54, 100) ** 2)) * (Q(272, 100)**11) < Q(1, 10**7)
    assert 2 * 51 + 2 * 2 == 106
    other_window_gap = Q(3, 2) - Q(9, 19) * (2 * sqrt_upper - 1)
    assert other_window_gap > Q(46, 100)
    switched_a, switched_b, switched_theta = Q(1, 8), Q(1, 3), Q(499, 1000)
    grid = 100
    step = (switched_b - switched_a) / grid
    # The integrand is positive and decreasing throughout this interval.
    integral_upper = Q(0)
    for j in range(grid):
        u = switched_a + j * step
        log_upper = logarithm_bounds((1-u-switched_b)/switched_b, 12)[1]
        integral_upper += step * log_upper / (u * (1-u))
    switched_lower = (2 * logarithm_bounds(switched_theta/switched_a - 1)[0]
        - logarithm_bounds(switched_b/switched_a)[1]
        - logarithm_bounds((switched_theta-switched_a)/(switched_theta-switched_b))[1]
        - integral_upper)
    assert switched_lower > Q(25, 1000)
    assert switched_theta + Q(106, 250000) < Q(1, 2)
    return {
        "critical_height_exponent": float((height_lo + height_hi) / 2),
        "smooth_cutoff_exponent_limit": float(2 / (height_lo + height_hi)),
        "rational_example_delta": str(Q(10, 19)),
        "rho_upper_for_beta0_1.89": str(rho_upper),
        "weighted_sieve_coefficient_divided_by_2exp_gamma": float((score_lo + score_hi) / 2),
        "prime_window_single_label_saving_lower_bound": float(window_gap),
        "fourteen_root_sieve_modulus_cost": 106,
        "fourteen_root_window_single_label_saving_lower_bound": float(other_window_gap),
        "chen_theta_times_constant_rigorous_lower_bound": float(switched_lower),
        "chen_switched_integral_rigorous_upper_bound": float(integral_upper),
    }


def alternating_hits(hits, rank):
    return sum((-1)**j * comb(hits, j) for j in range(min(hits, rank) + 1))


def validate_block_comparison():
    blocks = ((3, 5, 7), (11, 13))
    roots = ((0, 1), (1, 2, 4))
    modulus = prod(p for block in blocks for p in block)
    count = lower_sum = upper_sum = 0
    # Check both a complete period and the concrete short interval at its end.
    short = [0, 0, 0]
    for n in range(modulus):
        hits = [sum(n % p in forbidden for p in block)
                for block, forbidden in zip(blocks, roots)]
        exact = int(not any(hits))
        uppers = [alternating_hits(hit, 2) for hit in hits]
        lowers = [alternating_hits(hit, 3) for hit in hits]
        upper = prod(uppers)
        lower = upper - sum((uppers[i] - lowers[i]) * uppers[1-i] for i in range(2))
        assert lower <= exact <= upper
        count += exact
        lower_sum += lower
        upper_sum += upper
        if n >= modulus - 113:
            for i, val in enumerate((lower, exact, upper)):
                short[i] += val
    expected = prod(p - len(forbidden) for block, forbidden in zip(blocks, roots) for p in block)
    assert count == expected
    assert lower_sum <= count <= upper_sum and short[0] <= short[1] <= short[2]
    return {"period": modulus, "exact_survivors": count,
            "weights_on_period": [lower_sum, upper_sum], "last_113": short}


def mark(p, depth, r, labels):
    vals = []
    for k in labels:
        i = 0
        while i < depth and (r - k) % p**(i+1) == 0:
            i += 1
        vals.append(i)
    return tuple(vals)


def finite_mark_value(left, right):
    return (3 * sum((i+1)*v for i,v in enumerate(left)) +
            5 * sum((i+2)*v for i,v in enumerate(right)) +
            sum((i+3)*v*w for i,(v,w) in enumerate(zip(left,right)))) % 13


def verify_congruence_tree():
    labels = (1, 4, 7, 10)
    prime_caps = ((3, 3), (5, 2))
    zero = (0,) * len(labels)
    chains = []
    for p, e in prime_caps:
        all_steps = [(0, 1, 0, zero, zero)]
        for depth in range(1, e+1):
            modulus = p**depth
            for center in sorted({k % modulus for k in labels}):
                all_steps.append((depth, modulus, center, mark(p, depth, center, labels),
                                  mark(p, depth-1, center, labels)))
        chains.append(all_steps)
    period = prod(p**e for p,e in prime_caps)
    weighted_total = exact_total = 0
    maximum_terms = 0
    for n in range(period):
        full = [mark(p,e,n,labels) for p,e in prime_caps]
        exact = finite_mark_value(*full)
        value = 0
        terms = 0
        for left, right in product(*chains):
            if n % left[1] != left[2] or n % right[1] != right[2]:
                continue
            terms += 1
            weight = finite_mark_value(left[3], right[3])
            if left[0]:
                weight -= finite_mark_value(left[4], right[3])
            if right[0]:
                weight -= finite_mark_value(left[3], right[4])
            if left[0] and right[0]:
                weight += finite_mark_value(left[4], right[4])
            value += weight
        assert value == exact
        maximum_terms = max(maximum_terms,terms)
        if (n-1) % 3 and (n-1) % 5:
            weighted_total += value
            exact_total += exact
    assert weighted_total == exact_total > 0
    return {"period":period, "labels":labels, "terminal_residues_checked":period,
            "prime_model_weighted_sum": weighted_total, "max_terms_on_one_residue": maximum_terms}


def validate_limited_independence():
    labels, rank, p = 15, 4, Q(2, 7)
    old = [comb(labels, j) * p**j * (1-p)**(labels-j) for j in range(labels+1)]
    new = list(old)
    for j in range(rank+2):
        new[j] -= old[0] * (-1)**j * comb(rank+1, j)
    assert new[0] == 0 and min(new) >= 0 and sum(new) == 1
    checked = 0
    for marks in range(rank+1):
        for hits in range(marks+1):
            # A fixed pattern has a marked successes and (m-a) marked failures.
            pattern = sum(new[j] * comb(labels-marks, j-hits) / comb(labels,j)
                          for j in range(hits, labels-marks+hits+1))
            assert pattern == p**hits * (1-p)**(marks-hits)
            checked += comb(labels,marks)*comb(marks,hits)
    return {"labels": labels, "rank": rank, "joint_patterns": checked, "new_void_probability": 0}


def verify_two_stage_endpoint():
    labels = range(1, 7)
    primary = range(2, 6)
    periods = (25, 7, 11, 13)
    period = prod(periods)
    outer = 17
    low = (0, 1, 2, 1, 3, 1, 2)
    valuations = []
    for p, cap in ((5, 2), (7, 1), (11, 1), (13, 1)):
        valuations.append([[1 + v for v in mark(p, cap, r, labels)]
                           for r in range(p**cap)])

    def evaluate(rows):
        if rows[0] % 5 in (1, 2) or any(r == 1 for r in rows[1:]):
            return (0,) * 4, []
        mid = valuations[0][rows[0]]
        high = [prod(valuations[i][rows[i]][k-1] for i in (1, 2, 3)) for k in labels]
        bad = [k for k in primary if 2 * low[k] * high[k-1] > k + 2]
        all_pass = not bad and all(2*low[k]*mid[k-1]*high[k-1] <= k+2 for k in labels)
        one_tail_fail = not bad and 2*low[6]*mid[5]*high[5] > 8
        return (1, int(not bad), int(all_pass), int(one_tail_fail)), bad

    model = [0] * 4
    marginals = {k: 0 for k in primary}
    pairs = {(u, v):0 for u in primary for v in primary if u<v}
    for rows in product(*(range(q) for q in periods)):
        values, bad = evaluate(rows)
        model = [a+b for a,b in zip(model, values)]
        for k in bad:
            marginals[k] += 1
        for u,v in pairs:
            pairs[u,v] += u in bad and v in bad
    for (u, v), both in pairs.items():
        assert both * model[0] <= marginals[u] * marginals[v]
    actual = [0] * 4
    for m in range(2 * period * outer + 1, 3 * period * outer + 1):
        n = 16*m
        if n % outer != 2:
            continue
        values, _ = evaluate(tuple(n%q for q in periods))
        actual = [a+b for a,b in zip(actual, values)]
    assert actual == model and 0 < model[3] < model[1] and 0 < model[2] < model[1] < model[0]
    return {"base":16, "external":17, "consecutive_base_points":period*outer,
            "conditioned_product_counts":model, "arithmetic_counts_in_one_external_class":actual,
            "pairwise_failure_correlations_checked":len(pairs)}


if __name__ == "__main__":
    print(json.dumps({"constants": certificates(), "block_comparison": validate_block_comparison(),
                      "valuation_tree":verify_congruence_tree(),
                      "limited_independence":validate_limited_independence(),
                      "two_stage_endpoint":verify_two_stage_endpoint()}, indent=2))
