"""Recover the previously searched near-miss corpus and its invariant cores."""
from pathlib import Path
import gzip
import json
import sys


def sources():
    ns=set()
    for path in Path('../../prime-branches/runs').glob('*.tsv.gz'):
        with gzip.open(path,'rt') as f:ns.update(int(s.split()[0]) for s in f)
    for path in Path('../../construction/results/raw').glob('*.txt'):
        for row in path.read_text().splitlines():
            f=row.split()
            if f and f[0].isdigit():ns.add(int(f[0]))
    return {n for n in ns if n>10**22 and n%360360==0}


def core(n):
    for p in (2,3,5,7):
        while n%p==0:n//=p
    return n


if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='catalogue':
        with gzip.open('roots.csv.gz','rt') as f:
            next(f);out={core(int(l.split(',')[1],16)+1) for l in f}
    elif mode=='walk':
        out=set(map(int,Path('local-seeds.txt').read_text().split()))
        for name in ('offset-wide.log','offset-local.log'):
            for row in Path(name).read_text().splitlines():
                if row.startswith('AFFINE '):out.add(int(row.split()[2]))
        out.update(int(row.split()[0]) for row in Path('chain-hits.tsv').read_text().splitlines())
    elif mode=='certified':
        with gzip.open('../../construction/results/whole.jsonl.gz','rt') as f:
            out={json.loads(s)['n'] for s in f}
        for p in Path('../../prime-branches').glob('*-result.json'):
            out.add(json.loads(p.read_text())['n'])
    else:
        out=sources()
        if mode=='cores':out={core(n) for n in out}
        elif mode!='numbers': raise ValueError('unknown corpus')
    for n in sorted(out): print(n)
