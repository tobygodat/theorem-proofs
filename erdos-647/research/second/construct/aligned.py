"""Marginalize small-adic lifts while keeping the most selective wheel primes aligned."""
import itertools
import json
import math
import numpy as np
from variants import ROOT,CORE,PSM,DIST,RES,allowed
from lift_design import Q

W=(17,19,23,29,31,37)
def masked(k,rr):
    a=np.zeros((len(rr),len(k)),dtype=np.uint8)
    for j,p in enumerate(W):a|=(k%p==rr[:,j,None]).astype(np.uint8)<<j
    return a
def construct(ex,slot,prefix=3,x=3e23,H=768):
    # All representatives use the same fine modulus, so averaging their
    # valuations corresponds to uniform choice among distinct admissible lifts.
    fine=np.array([v[-1] for v in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()) if v[2]==ex],dtype=int)
    qs=(16 if ex==16 else 128,9,5,7,11,13)
    rr=(0 if ex==16 else ex,0,0,0,0,0)
    k=np.arange(H+1);dbase=np.ones(len(k),dtype=int);tbase=np.ones(len(k),dtype=int)
    for p in (11,13):
        hits=k%p==0;dbase[hits]*=p;tbase[hits]*=2
    tval=np.array([1<<int(i).bit_count() for i in range(64)])
    wlog=np.array([sum(math.log(p) for j,p in enumerate(W) if i>>j&1) for i in range(64)])
    c=np.zeros((len(k),64))
    compulsory=set(CORE+(ex,))
    lp=math.log(37)
    for shift in range(1,H+1):
        if shift in compulsory:continue
        d=np.full(len(fine),dbase[shift],dtype=int);t=np.full(len(fine),tbase[shift],dtype=int)
        for j,(q,p) in enumerate(zip(Q,PSM)):
            v=np.gcd(abs(fine[:,j]-shift),q)
            d*=v;t*=1+np.rint(np.log(v)/math.log(p)).astype(int)
        # Distinct d determine t. A histogram avoids expanding all lifts against 64 masks.
        values,idx,num=np.unique(d,return_index=True,return_counts=True)
        budget=(shift+2)//(t[idx,None]*tval)
        h=np.floor(np.log2(np.maximum(budget,1))).astype(int)
        ix=np.rint((math.log(x)-np.log(values)[:,None]-wlog)*(RES/lp)).astype(int)
        prob=(num[:,None]*DIST[h,ix]).sum(axis=0)/len(fine)
        c[shift]=-np.log(np.maximum(prob,1e-15))
    choices=[(0,) if j<prefix else tuple(allowed(p,compulsory)) for j,p in enumerate(W)]
    coord=np.array(list(itertools.product(*choices)),dtype=np.uint8)
    scores=np.empty(len(coord))
    for j in range(0,len(coord),512):scores[j:j+512]=c[k,masked(k,coord[j:j+512])].sum(axis=1)
    order=np.argsort(scores,kind='stable');coord=coord[order];scores=scores[order]
    m=math.prod(qs+W)
    base=sum(b*(m//q)*pow(m//q,-1,q) for b,q in zip(rr,qs))%m
    residues=np.full(len(scores),base,dtype=np.uint64)
    for j,p in enumerate(W):
        lut=np.array([b*(m//p)*pow(m//p,-1,p)%m for b in range(p)],dtype=np.uint64)
        residues=(residues+lut[coord[:,j]])%m
    dst=ROOT/'variants'/f'{ex}-{slot}.npz'
    np.savez(dst,residues=residues,scores=scores.astype(np.float32),modulus=np.array([m],dtype=np.uint64))
    print(ex,m,len(fine),len(scores),scores[0],scores[len(scores)//4],scores[-1],flush=True)
if __name__=='__main__':
    for ex in (56,120,16):construct(ex,60)
