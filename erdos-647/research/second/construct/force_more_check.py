"""Replay disjoint impossibility and multiple-prime certificates using integer square-residue tables."""
import argparse
from collections import Counter,defaultdict
import gzip
import json
import math
import numpy as np
from force_tree_check import CORE,LOW,M,P,ROOT,W,verify

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--target',type=int,default=2);a=ap.parse_args()
    cells=defaultdict(set);counts=Counter()
    with gzip.open(ROOT/f'force{a.target}-certificates.tsv.gz','rt') as f:
        for line in f:
            typ,*values=line.split();ex,j,r,*hs=map(int,values)
            assert 0<=r<M[j] and r%360360==0
            assert r%16==0 if ex==16 else r%128==ex
            assert all(r%p not in {v%p for v in CORE+(ex,)} for p in W[:j])
            assert r not in cells[ex,j];cells[ex,j].add(r);counts[ex,typ,j]+=1
            if typ=='P':
                assert len(hs)==len(set(hs))==a.target
                for h in hs:
                    verify(j,r,h,ex);d=math.gcd(r-h,M[j])
                    assert LOW-h>d*d*max(abs(h-v) for v in hs)
            else:
                assert typ=='X' and len(hs)==1;h=hs[0];d=math.gcd(r-h,M[j])
                td=1;x=d
                for p in P[:6+j]:
                    e=0
                    while x%p==0:x//=p;e+=1
                    td*=e+1
                assert x==1 and LOW-h>d*d and 2*td>h+2
    viable=defaultdict(set)
    if a.target==2:
        for line in (ROOT/'supplement-viable.tsv').read_text().splitlines():
            ex,r,h,d=map(int,line.split());viable[ex].add((r,h))
        for ex in (16,56,120):
            for slot in (62,64):
                with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as z:viable[ex].update((int(r),) for r in z['residues'])
    data=json.loads((ROOT/f'force{a.target}.json').read_text())
    for row in data:
        ex=row['ex'];opts=[p-len({k%p for k in CORE+(ex,)}) for p in W]
        for j in range(7):
            for r in cells[ex,j]:assert all(r%M[i] not in cells[ex,i] for i in range(j))
        live=set()
        with gzip.open(ROOT/f'force{a.target}-live-{ex}.tsv.gz','rt') as f:
            for line in f:
                v=tuple(map(int,line.split()));r=v[0]
                assert v not in live and all(r%M[j] not in cells[ex,j] for j in range(7))
                live.add(v)
        if a.target==2:assert live==viable[ex]
        num={t:sum(counts[ex,t,j]*math.prod(opts[j:]) for j in range(7)) for t in ('X','P')}
        total=(840 if ex==16 else 105)*math.prod(opts)
        assert total==row['total']==sum(num.values())+len(live)
        assert num['X']==row['impossible'] and num['P']==row['force_additional']
        print(ex,'impossible',num['X'],'forced',num['P'],'remaining',len(live),flush=True)
if __name__=='__main__':main()
