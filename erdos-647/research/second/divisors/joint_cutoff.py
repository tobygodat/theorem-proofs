"""First exact rejection by the full truncated-divisor system at a given integer."""

import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]


def first(n, limit):
    # No k > 2D-3 can fail at D, even for n-k=0 interpreted periodically.
    end = 2 * limit - 3
    counts = [0] * (max(0, end) + 1)
    for d in range(1, limit + 1):
        failed = []
        for k in range(n % d or d, end + 1, d):
            counts[k] += 1
            if counts[k] == k // 2 + 2:
                failed.append(k)
        if failed:
            return d, failed
    return None


def cutoff(n):
    limit = 32
    while True:
        result = first(n, limit)
        if result is not None:
            return result
        if limit >= 262144:
            return from_whole(n)
        limit *= 2


def from_whole(n):
    sys.path.insert(0, str(RESEARCH / "construction"))
    import certify
    import whole
    s = math.isqrt(n)
    root = RESEARCH / "second/construct"
    saved = root / "evidence" / f"{n}.json"
    if not saved.exists():
        saved = next((root / "runs").glob(f"*/fourteen-{n}.json"), None)
    doc = json.loads(saved.read_text()) if saved else whole.make(n)
    summary = whole.replay(doc)
    if not summary["count_of_violations"]:
        if not saved:
            saved = HERE / f"survivor-{n}.json"
            saved.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
        raise SystemExit(f"FULL SURVIVOR {n} IN {saved}")
    assert 2 * summary["max_tau_through_n"] < s
    hits = []
    for k, tau in summary["violations_k_and_tau"]:
        ds = [1]
        for p, e in certify.prime_powers(n-k):
            ds = [d * p**j for d in ds for j in range(e+1)]
        ds.sort()
        assert len(set(ds)) == tau and all((n-k) % d == 0 for d in ds)
        hits.append((ds[k//2+1], k))
    d = min(x for x, k in hits)
    ks = {k for x, k in hits if x == d}
    R = n - s*s
    if d == s and 0 < R <= 2*summary["max_tau_through_n"] and R not in ks:
        factors = certify.prime_powers(s)
        certs = {}
        for p, _ in factors:
            certify.certify_prime(p, certs)
        certify.check({"primes": certs, "cases": []})
        if math.prod(2*e+1 for p, e in factors) == R+2:
            ks.add(R)
    return d, sorted(ks)


def certify(n, d, keys):
    # A separate k-first loop checks all shifts at both neighboring cutoffs.
    ties = []
    for k in range(1, 2 * d - 2):
        divisors = [u for u in range(1, d + 1) if (n - k) % u == 0]
        assert 2 * sum(u < d for u in divisors) <= k + 2
        if 2 * len(divisors) > k + 2:
            ties.append((k, divisors))
    assert [k for k, divs in ties] == keys
    return ties


def display(n, d, keys):
    if d <= 4096:
        return certify(n, d, keys)
    return keys


def load_groups():
    groups = defaultdict(set)
    construct = RESEARCH / "second/construct"
    for line in (construct / "verified14.jsonl").read_text().splitlines():
        groups["fourteen"].add(json.loads(line)["n"])
    for path in construct.glob("runs/*/fourteen-*.json"):
        groups["fourteen"].add(int(path.stem.split("-")[1]))
    for path in construct.glob("runs/*/*.hits"):
        for line in path.read_text().splitlines():
            n, mask = map(int, line.split())
            groups["archived-mask/" + str(mask.bit_count())].add(n)
    for path in sorted(construct.glob("*control*.jsonl")):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            label = row.get("arm", row.get("group", "all"))
            groups[f"{path.stem}/{label}"].add(row["n"])
    with gzip.open(RESEARCH / "construction/results/whole.jsonl.gz", "rt") as rows:
        groups["whole94"].update(json.loads(line)["n"] for line in rows)
    groups["other-certified"].update(int(p.stem) for p in (construct / "evidence").glob("*.json"))
    return groups


def data():
    groups = load_groups()
    table = {}
    for n in sorted(set.union(*groups.values())):
        d, ks = cutoff(n)
        assert all(1 <= k <= 2*d-3 for k in ks)
        table[n] = (d, ks)
        if n in groups["fourteen"]:
            print("fourteen", n, d, display(n, d, ks))
    with (HERE / "joint-controls.jsonl").open("w") as f:
        for n, (d, ks) in table.items():
            labels = [label for label, ns in groups.items() if n in ns]
            print(json.dumps(dict(n=n, first_D=d, shifts=ks, groups=labels)), file=f)
    for label, ns in groups.items():
        values = [table[n][0] for n in ns]
        maxval, best = max((table[n][0], n) for n in ns)
        print(label, len(values), min(values), median(values), maxval, "maximizer", best)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        data()
    else:
        for val in map(int, sys.argv[1:]):
            d, ks = cutoff(val)
            print(val, d, display(val, d, ks))
