"""Measure the least divisor proving a failure by complementary pairing."""
from pathlib import Path
from math import prod, isqrt
import sys,json,gzip
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research/construction'))
from certify import primes_to
P=primes_to(65521)

def divisors(f):
    ds=[(1,1)]
    for p,e in f:
        ds=[(a*p**i,t*(i+1)) for a,t in ds for i in range(e+1)]
    return ds

def evaluate(doc):
    n=doc['n']; best=None;allrows=[]
    for sk,rough in doc['factors'].items():
        k=int(sk);m=n-k;c=m;f=[]
        for p in P:
            if c%p:continue
            e=0
            while c%p==0: e+=1;c//=p
            f.append((p,e))
        assert c==prod(p**e for p,e in rough)
        f.extend(rough)
        tau=prod(e+1 for p,e in f)
        if tau<=k+2:continue
        possible=[d for d,t in divisors(f) if d*d<m and 2*t>k+2]
        d=min(possible,default=None)
        if d is not None and (best is None or d<best[0]):best=(d,k)
        allrows.append((k,tau,d))
    return (n,best,sum(r[2] is not None for r in allrows),len(allrows),allrows)
if __name__=='__main__':
    docs=[json.loads(line) for line in gzip.open(ROOT/'research/construction/results/whole.jsonl.gz','rt')]
    allres=[evaluate(d) for d in docs]
    print('whole certified integers',len(allres),'pairable in at least one shift',sum(r[1] is not None for r in allres))
    print('largest first qualifying divisors',sorted((r[1][0],r[0],r[1][1]) for r in allres if r[1])[-8:])
    for r in allres:
        if r[0]==77733076741658784646200:print('14-tuple',r)
