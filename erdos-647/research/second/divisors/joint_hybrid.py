"""Apply the fourteen mandatory primality conditions to fixed-cutoff survivors."""

import json
import sys
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "construction"))
import certify
import whole


CORE = (1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24)


def quotients(n):
    branch = 16 if n % 16 == 0 else n % 128
    if branch not in (16, 56, 120):
        return None
    out = []
    for k in (*CORE, branch):
        c = n - k
        td = 1
        for p in (2, 3, 5, 7):
            if k % p:
                continue
            e = 0
            while c % p == 0:
                c //= p
                e += 1
            td *= e + 1
        if 2 * td > k + 2:
            return None
        out.append(c)
    return out


def main(path):
    histogram = Counter()
    best = -1
    for line in path.read_text().splitlines():
        if not line.startswith("pass "):
            continue
        n = int(line.split()[1])
        qs = quotients(n)
        score = -1 if qs is None else sum(map(certify.probable_prime, qs))
        histogram[score] += 1
        if score > best:
            print("new high", n, score, flush=True)
            best = score
        if score >= 13:
            prm = {}
            for q in qs:
                if certify.probable_prime(q):
                    certify.certify_prime(q, prm)
            certify.check({"primes": prm, "cases": []})
            print("certified", n, score, flush=True)
        if score == 14:
            doc = whole.make(n)
            result = whole.replay(doc)
            (HERE / f"joint-fourteen-{n}.json").write_text(json.dumps(doc) + "\n")
            print("whole", json.dumps(result), flush=True)
            if not result["count_of_violations"]:
                raise SystemExit("FULL SURVIVOR " + str(n))
    print("histogram", sorted(histogram.items()), "total", sum(histogram.values()))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
