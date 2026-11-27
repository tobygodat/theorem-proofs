"""Measure a two-shift large-least-factor gate on existing whole-integer certificates."""
from collections import defaultdict
import gzip
import json
from pathlib import Path
from statistics import mean
from design import ROOT
from score_real import primes_to

HEADS = (15, 36)
BOUNDS = (37, 251, 997, 4001, 30011)
SMALL = primes_to(65521)

def measure(doc):
    result = []
    for h in HEADS:
        c = doc['n'] - h
        td, least = 1, 65522
        for p in SMALL:
            if c % p:
                continue
            e = 0
            while c % p == 0:
                e += 1
                c //= p
            td *= e + 1
            if p > 37:
                least = min(least, p)
        residual = doc['factors'].get(str(h))
        if residual is None:
            s = 0
            while (65522 ** (s + 1)) <= c:
                s += 1
            assert td * (1 << s) <= h + 2
            passed = True
        else:
            for p, e in residual:
                assert p > 65521
                c, remainder = divmod(c, p ** e)
                assert not remainder
                td *= e + 1
            assert c == 1
            passed = td <= h + 2
        result.append((least, passed))
    return result

def main():
    groups = defaultdict(dict)
    for path in sorted((ROOT/'runs').glob('*/fourteen-*.json')):
        doc = json.loads(path.read_text())
        if doc['n'] in groups['fourteen']:
            continue
        res = json.loads(path.with_suffix('.result').read_text())
        groups['fourteen'][doc['n']] = (measure(doc), res['count_of_violations'])
    for path in sorted((ROOT/'evidence').glob('*.json')):
        doc = json.loads(path.read_text())
        res = json.loads(path.with_suffix('.result').read_text())
        groups['near-prime'][doc['n']] = (measure(doc), res['count_of_violations'])
    for path in sorted(ROOT.glob('*control-certificates.jsonl.gz')):
        if path.name.startswith(('planted-', 'trade1536-')):
            continue
        key = path.name.removesuffix('-certificates.jsonl.gz')
        labels = [json.loads(s) for s in (ROOT/(key+'.jsonl')).read_text().splitlines()]
        by_n = {row['n']:row for row in labels}
        with gzip.open(path, 'rt') as stream:
            for line in stream:
                doc = json.loads(line)
                rec = by_n[doc['n']]
                groups['preexisting-controls'][doc['n']] = (measure(doc), rec.get('outside14'))
    out = {}
    for key, docs in groups.items():
        for exact in (False, True):
            rows = [(m, c) for n, (m,c) in docs.items()
                    if not exact or (n % 27 != 9 and n % 25 == 0)]
            if not rows:
                continue
            label = key + ('-valuations' if exact else '')
            data = []
            for bound in BOUNDS:
                keep = [(m, c) for m, c in rows if all(p > bound for p, ok in m)]
                passes = [sum(int(m[j][1]) for m,c in keep) for j in range(2)]
                both = sum(all(ok for p,ok in m) for m,c in keep)
                c = [v for m,v in keep if v is not None]
                values = dict(tested=len(rows), retained=len(keep), k15=passes[0], k36=passes[1],
                              both=both, mean_recorded_failures=mean(c) if c else None)
                data.append(dict(bound=bound, **values))
                print(label, bound, len(rows), len(keep), *passes, both,
                      round(mean(c), 2) if c else None)
            out[label] = data
    (ROOT/'rough-head-control.json').write_text(json.dumps(out, indent=2)+'\n')

if __name__ == '__main__':
    main()
