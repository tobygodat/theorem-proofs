"""Replay the subtree certificates using independent divisor enumeration and explicit square tables."""
from collections import defaultdict
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent
P=(2,3,5,7,11,13,17,19,23,29,31,37)
Q=(128,27,25,49,11,13,17,19,23,29,31,37)
W=P[6:]
CORE=(1,2,3,4,5,6,8,9,10,12,18,20,24)
M=[math.prod(Q[:6+i]) for i in range(7)]
LOW=10**22

@lru_cache(maxsize=None)
def possible(i,d,h):
    active=6+i;options=[]
    for p,cap in zip(P[:active],Q[:active]):
        a=0
        while d%(p**(a+1))==0:a+=1
        if p**a<cap:
            options.append([(p**a,a+1)])
        else:
            options.append([(p**e,e+1) for e in range(a,h+2)])
    def visit(j,D,td):
        if j==active:
            yield D,td;return
        for prime_power,part in options[j]:
            if td*part>h+2:break
            yield from visit(j+1,D*prime_power,td*part)
    return list(visit(0,1,1))

@lru_cache(maxsize=None)
def unit_squares(mod):
    return {t*t%mod for t in range(mod) if math.gcd(t,mod)==1}

def verify(i,r,h,branch):
    m=M[i];d=math.gcd(r-h,m);td=1
    for p in P[:6+i]:
        v=d;e=0
        while v%p==0:v//=p;e+=1
        td*=e+1
    assert h>0 and h not in CORE+(branch,) and 4*td>h+2
    assert LOW-h>d*d*max(37,max(abs(h-u) for u in CORE+(branch,)))
    w=(r-h)//d;rem=m//d
    qs=[math.gcd(rem,q) for q in Q[:6+i]]
    for D,t in possible(i,d,h):
        assert D%d==0 and math.gcd(D,m)==d
        assert h+D<=LOW or (h+D-r)%m
        if 3*t>h+2:continue
        # Multiplication by (D/d)^2 preserves square classes of units.
        evaluate=w*(D//d)
        assert any(evaluate%q not in unit_squares(q) for q in qs if q>1)

def main():
    lookup=defaultdict(set);proofs=defaultdict(int)
    with gzip.open(ROOT/'force-tree-certificates.txt.gz','rt') as f:
        for line in f:
            ex,i,r,h=map(int,line.split());assert 0<=r<M[i] and r%360360==0
            assert (r%16==0 if ex==16 else r%128==ex)
            assert all(r%p not in {k%p for k in CORE+(ex,)} for p in W[:i])
            assert r not in lookup[ex,i]
            verify(i,r,h,ex);lookup[ex,i].add(r);proofs[ex]+=1
    src=json.loads((ROOT/'force-tree.json').read_text())
    for row in src:
        ex=row['branch'];options=[p-len({k%p for k in CORE+(ex,)}) for p in W]
        total=(840 if ex==16 else 105)*math.prod(options)
        covered=0
        for i in range(7):
            for r in lookup[ex,i]:
                assert all(r%M[j] not in lookup[ex,j] for j in range(i))
            covered+=len(lookup[ex,i])*math.prod(options[i:])
        assert total==row['total'] and covered==row['covered']
        print(ex,proofs[ex],covered,total-covered,flush=True)
if __name__=='__main__':main()
