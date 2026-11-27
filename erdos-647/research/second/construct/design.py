"""Rank prime-admissible residue vectors by a rough-cofactor survival likelihood."""
import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
K = (1,2,3,4,5,6,8,9,10,12,16,18,20,24)
BASE = ((2,6,0),(3,3,0),(5,2,0),(7,2,0),(11,1,0),(13,1,0))
WHEEL = (17,19,23,29,31,37)
ALLOWED = tuple(tuple(r for r in range(p) if all(r != k%p for k in K)) for p in WHEEL)
SHAPE = tuple(len(a) for a in ALLOWED)
MODULUS = math.prod(p**e for p,e,r in BASE)*math.prod(WHEEL)


def residues(index):
    a = np.unravel_index(index,SHAPE)
    return tuple(allowed[i] for allowed,i in zip(ALLOWED,a))


def crt_residue(index):
    rs = residues(index)
    parts = [(r,p**e) for p,e,r in BASE]+list(zip(rs,WHEEL))
    return sum(r*(MODULUS//p)*pow(MODULUS//p,-1,p) for r,p in parts)%MODULUS


def rough_model():
    # Generalized Buchstab recursion at mesh width 1/128.
    step=128
    u=np.arange(0,32*step+1,dtype=float)/step
    w=np.zeros((33,len(u)))
    w[1,step:]=1/u[step:]
    for j in range(2,32):
        left=j*step
        f=w[j-1,(j-1)*step:-step]
        w[j,left+1:]=np.cumsum((f[1:]+f[:-1])/(2*step))/u[left+1:]
    cdf=np.cumsum(w,axis=0)
    cdf[:,step:]/=cdf[-1,step:].copy()
    return cdf,step


def scores(window,magnitude,base=BASE,shifts_in=K):
    dist,resolution=rough_model()
    shifts=set(shifts_in)
    allowed=tuple(tuple(r for r in range(p) if all(r!=k%p for k in shifts)) for p in WHEEL)
    shape=tuple(map(len,allowed))
    dims=len(shape)
    table=np.zeros(shape,dtype=float)
    base_sum=0.
    maxlog=math.log(magnitude)
    lp=math.log(WHEEL[-1])
    for k in range(1,window+1):
        if k in shifts:
            continue
        d=t=1
        for p,e,r in base:
            x=(k-r)%p**e
            a=0
            while a<e and x%p==0:
                x//=p
                a+=1
            d*=p**a
            t*=a+1
        matches=[(i,rs.index(k%p)) for i,(p,rs) in enumerate(zip(WHEEL,allowed)) if k%p in rs]
        size=1<<len(matches)
        costs=[]
        for m in range(size):
            aprime=math.prod(WHEEL[i] for j,(i,_) in enumerate(matches) if m>>j&1)
            h=((k+2)//(t*(1<<m.bit_count()))).bit_length()-1
            u=(maxlog-math.log(d*aprime))/lp
            ix=max(resolution,min(dist.shape[1]-1,round(u*resolution)))
            pr=dist[h,ix] if h>=1 else 0.
            costs.append(-math.log(max(pr,1e-15)))
        # Mobius expansion applies every interaction to precisely its matching slice.
        for j in range(len(matches)):
            for m in range(size):
                if m>>j&1:
                    costs[m]-=costs[m^(1<<j)]
        base_sum+=costs[0]
        for m in range(1,size):
            if abs(costs[m])<1e-10:
                continue
            slicer=[slice(None)]*dims
            for j,(i,r) in enumerate(matches):
                if m>>j&1: slicer[i]=r
            table[tuple(slicer)]+=costs[m]
    return table+base_sum


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--window',type=int,default=1024)
    ap.add_argument('--magnitude',type=float,default=2e23)
    ap.add_argument('--output',type=Path,default=ROOT/'scores.npy')
    args=ap.parse_args()
    a=scores(args.window,args.magnitude)
    np.save(args.output,a)
    zero=tuple(x.index(0) for x in ALLOWED)
    print(json.dumps({'window':args.window,'magnitude':args.magnitude,'modulus':MODULUS,'classes':a.size,
          'min':a.min(),'quantiles':np.quantile(a,[.001,.01,.05,.25,.5,.9,.99]).tolist(),
          'aligned_score':a[zero], 'aligned_rank':int(np.sum(a<a[zero]))+1,
          'best_residues':residues(int(a.argmin()))},default=int))


if __name__=='__main__':
    main()
