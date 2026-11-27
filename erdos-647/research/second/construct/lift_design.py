"""Search joint 2/3/5/7-adic lifts, including each branch-dependent compulsory shift."""
import itertools
import json
import math
from pathlib import Path
import numpy as np
from design import ROOT,WHEEL,rough_model

P=(2,3,5,7)
Q=(512,81,125,49)
CORE=(1,2,3,4,5,6,8,9,10,12,18,20,24)
M=math.prod(Q)*143*math.prod(WHEEL)

def ks(r):
    if r%16==0: extra=16
    elif r%128==56: extra=56
    elif r%128==120: extra=120
    else: return None
    return tuple(sorted(CORE+(extra,)))

def evaluate(window=1024,magnitude=2e23):
    k=np.arange(1,window+1)
    ts0=np.ones(window,dtype=int)
    ld0=np.zeros(window)
    base={}
    for p in (11,13)+WHEEL:
        mask=k%p==0
        ts0[mask]*=2
        ld0[mask]+=math.log(p)
    for p,q,step in zip(P,Q,(8,9,5,7)):
        for r in range(0,q,step):
            d=np.gcd(np.abs(k-r),q)
            base[p,r]=(np.rint(np.log(d)/math.log(p)).astype(int)+1,np.log(d))
    dist,res=rough_model()
    candidates=[]
    for r2 in range(0,Q[0],8):
        K=ks(r2)
        if K is None: continue
        ai=np.array(K)-1;other=np.ones(window,dtype=bool);other[ai]=False
        t2,l2=base[2,r2]
        inner=[(r3,r5,r7) for r3 in range(0,Q[1],9) for r5 in range(0,Q[2],5) for r7 in range(0,Q[3],7)]
        for i in range(0,len(inner),100):
            parts=inner[i:i+100]
            t=np.broadcast_to(ts0*t2,(len(parts),window)).copy()
            ld=np.broadcast_to(ld0+l2,(len(parts),window)).copy()
            for j,p in enumerate((3,5,7)):
                t*=np.array([base[p,r[j]][0] for r in parts])
                ld+=np.array([base[p,r[j]][1] for r in parts])
            valid=np.all(2*t[:,ai]<=k[ai]+2,axis=1)
            # Exact denominators at all compulsory offsets, and preserved primitive forms.
            for j,(p,q) in enumerate(zip(P,Q)):
                r=np.array([r2 if j==0 else v[j-1] for v in parts])
                valid&=~np.any((r[:,None]-k[ai])%q==0,axis=1)
            h=np.floor(np.log2(np.maximum((k+2)//t,1))).astype(int)
            u=(math.log(magnitude)-ld)/math.log(WHEEL[-1])
            ix=np.rint(u*res).astype(int)
            prob=dist[h,ix]
            losses=(-np.log(np.maximum(prob[:,other],1e-15))).sum(axis=1)
            bad=(1-prob[:,other]).sum(axis=1)
            for j in np.nonzero(valid)[0]:
                r=(r2,)+parts[j]
                candidates.append((float(losses[j]),float(bad[j]),K[-1] if K[-1]>24 else 16,r))
    return sorted(candidates)

if __name__=='__main__':
    a=evaluate()
    with (ROOT/'lifts.jsonl').open('w') as f:
        for row in a: print(json.dumps(row,separators=(',',':')),file=f)
    print('valid templates',len(a),'M',M)
    for extra in (16,56,120):
        v=[r for r in a if r[2]==extra];print(extra,len(v),v[:4])
