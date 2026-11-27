"""Classify the fifteenth cofactor on every CRT ray with precisely one additional divisor budget."""
from collections import Counter,defaultdict
from functools import lru_cache
import json
import math
import numpy as np
from design import ROOT,WHEEL
from prepare import MODULUS,SMALL
P=(2,3,5,7,11,13)+WHEEL
Q=SMALL+WHEEL

@lru_cache(maxsize=None)
def upgrade_options(d,k,modulus=MODULUS):
    tau=1;saturated=[]
    for p,q in zip(P,Q):
        z=d;e=0
        while z%p==0:z//=p;e+=1
        tau*=e+1
        if modulus%p==0 and d%q==0:saturated.append((p,e))
    x=[(1,tau)]
    for p,e in saturated:
        nx=[]
        for power,td in x:
            new_exp=e
            while td//(e+1)*(new_exp+1)<=k+2:
                nx.append((power,td//(e+1)*(new_exp+1)))
                power*=p;new_exp+=1
        x=nx
    assert all(t<=k+2 for _,t in x)
    return x

def square_unit(v,m):
    if m%8==0 and v%8!=1:return False
    if m%4==0 and v%4!=1:return False
    return all(pow(v%p,(p-1)//2,p)==1 for p in P[1:] if m%p==0)

def classify(r,k,modulus=MODULUS):
    d=math.gcd(r-k,modulus);m=modulus//d;w=(r-k)//d
    assert math.gcd(w,m)==1
    squares=[];units=[]
    for t,td in upgrade_options(d,k,modulus):
        if (t-w)%m==0:units.append(k+t*d)
        if 3*td<=k+2 and square_unit(w*pow(t,-1,m),m):
            squares.append(d*t)
    return d,units,squares

def main():
    out=ROOT/'supplementary.jsonl';total=Counter()
    with out.open('w') as f:
        for ex in (16,56,120):
            stats=Counter();exceptions=[];square_offsets=Counter()
            for slot in (63,65):
                with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as z:
                    for rr,kk in zip(z['residues'],z['extra_shift']):
                        r=int(rr);k=int(kk);d,units,squares=classify(r,k)
                        stats['rays']+=1;stats['nonsquare_rays']+=not squares
                        if squares:square_offsets[k]+=1
                        exceptions.extend(units)
                        stats['unit_exceptions']+=len(units)
                        stats['unit_above_cutoff']+=sum(n>10**22 for n in units)
                        print(json.dumps(dict(ex=ex,r=r,k=k,d=d,ones=units,square_D=squares),separators=(',',':')),file=f)
            print(ex,dict(stats),'largest_unit',max(exceptions,default=0),'square_offsets',dict(sorted(square_offsets.items())),flush=True)
            total.update(stats)
    print('total',dict(total),flush=True)
if __name__=='__main__':main()
