"""Rank all six wheel axes for broad low-modulus rays, marginalizing the best p-adic lifts."""
import argparse
import json
import math
import numpy as np
from aligned import ROOT,Q,PSM,W,DIST,RES,CORE
from variants import allowed,bestidx

def cr(qs,rr):
    m=math.prod(qs);return sum(r*(m//q)*pow(m//q,-1,q) for q,r in zip(qs,rr))%m
def construct(ex,size,fraction,slot,x,H):
    data=[row for row in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()) if row[2]==ex]
    data.sort(key=lambda v:(v[0],v[3]))
    fine=np.array([v[-1] for v in data[:math.ceil(fraction*len(data))]],dtype=int)
    qs=(16 if ex==16 else 128,9,5,7,11,13);rr=(0 if ex==16 else ex,0,0,0,0,0)
    base=cr(qs,rr);qsmall=math.prod(qs);ratio=math.prod(Q+(11,13))//qsmall
    zlist=sorted((cr(Q+(11,13),tuple(map(int,rs))+(0,0))-base)//qsmall%ratio for rs in fine)
    assert len(zlist)==len(set(zlist))
    path=ROOT/'adic';path.mkdir(exist_ok=True)
    (path/f'{slot}-{ex}.txt').write_text(f'{qsmall} {base} {ratio} {len(zlist)}\n'+' '.join(map(str,zlist))+'\n')
    shifts=sorted(CORE+(ex,));opts=[allowed(p,shifts) for p in W];shape=tuple(map(len,opts))
    maps=[]
    for p,v in zip(W,opts):
        a=np.full(p,-1,dtype=int);a[v]=np.arange(len(v));maps.append(a)
    wlog=np.array([sum(math.log(p) for i,p in enumerate(W) if m>>i&1) for m in range(64)])
    tm=np.array([1<<m.bit_count() for m in range(64)])
    table=np.zeros(shape);add=0
    for k in range(1,H+1):
        if k in shifts:continue
        dd=math.prod(p for p in (11,13) if k%p==0);tt=2**sum(k%p==0 for p in (11,13))
        d=np.full(len(fine),dd,dtype=int);t=np.full(len(fine),tt,dtype=int)
        for j,(q,p) in enumerate(zip(Q,PSM)):
            v=np.gcd(np.abs(fine[:,j]-k),q);d*=v;t*=1+np.rint(np.log(v)/math.log(p)).astype(int)
        val,idx,num=np.unique(d,return_index=True,return_counts=True)
        h=np.floor(np.log2(np.maximum((k+2)//(t[idx,None]*tm),1))).astype(int)
        ix=np.rint((math.log(x)-np.log(val)[:,None]-wlog)*(RES/math.log(37))).astype(int)
        cost=-np.log(np.maximum((num[:,None]*DIST[h,ix]).sum(axis=0)/len(fine),1e-15))
        hits=[(i,int(maps[i][k%p])) for i,p in enumerate(W) if maps[i][k%p]>=0]
        indices=[sum((1<<i) for j,(i,v) in enumerate(hits) if mask>>j&1) for mask in range(1<<len(hits))]
        delta=cost[indices]
        for j in range(len(hits)):
            for s in range(len(delta)):
                if s>>j&1:delta[s]-=delta[s^(1<<j)]
        add+=delta[0]
        for s in range(1,len(delta)):
            if abs(delta[s])<1e-10:continue
            sl=[slice(None)]*6
            for j,(i,v) in enumerate(hits):
                if s>>j&1:sl[i]=v
            table[tuple(sl)]+=delta[s]
    rank=bestidx(table.ravel(),size);coord=np.unravel_index(rank,shape);M=math.prod(qs+W)
    r0=sum(v*(M//q)*pow(M//q,-1,q) for v,q in zip(rr,qs))%M
    residues=np.full(len(rank),r0,dtype=np.uint64)
    for j,(p,vv) in enumerate(zip(W,opts)):
        lut=np.array([v*(M//p)*pow(M//p,-1,p)%M for v in map(int,vv)],dtype=np.uint64)
        residues=(residues+lut[coord[j]])%M
    score=table.ravel()[rank]+add
    dst=ROOT/'variants'/f'{ex}-{slot}.npz'
    np.savez(dst,residues=residues,scores=score.astype(np.float32),modulus=np.array([M],dtype=np.uint64))
    print(ex,slot,M,ratio,len(fine),len(data),table.size,len(rank),float(score[0]),float(score[-1]),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--keep',type=int,default=262144);a.add_argument('--fraction',type=float,default=.4);a.add_argument('--slot',type=int,default=61)
    z=a.parse_args()
    for ex in (56,120,16):construct(ex,z.keep,z.fraction,z.slot,3e22,768)
