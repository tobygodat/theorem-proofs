"""Joint CRT optimization over 41, 43 and 47 conditional on the six earlier wheel residues."""
import argparse
import json
import math
import numpy as np
from design import ROOT,rough_model
from lift_design import Q,CORE
from aligned import PSM,W
from variants import allowed,bestidx

HIG=(41,43,47)
P=math.prod(HIG)
DIST,RES=rough_model()

def table(ex,H,x):
    full=W+HIG
    fine=np.array([v[-1] for v in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()) if v[2]==ex],dtype=int)
    k=np.arange(H+1);dbase=np.ones(H+1,dtype=int);tbase=np.ones(H+1,dtype=int)
    for p in (11,13):
        hit=k%p==0;dbase[hit]*=p;tbase[hit]*=2
    tval=np.array([1<<i.bit_count() for i in range(512)])
    wlog=np.array([sum(math.log(p) for j,p in enumerate(full) if i>>j&1) for i in range(512)])
    costs=np.zeros((H+1,512));comp=set(CORE+(ex,))
    for h in range(1,H+1):
        if h in comp:continue
        d=np.full(len(fine),dbase[h],dtype=int);t=np.full(len(fine),tbase[h],dtype=int)
        for j,(q,p) in enumerate(zip(Q,PSM)):
            v=np.gcd(np.abs(fine[:,j]-h),q)
            d*=v;t*=1+np.rint(np.log(v)/math.log(p)).astype(int)
        values,idx,weights=np.unique(d,return_index=True,return_counts=True)
        budget=(h+2)//(t[idx,None]*tval)
        hcap=np.floor(np.log2(np.maximum(budget,1))).astype(int)
        ix=np.rint((math.log(x)-np.log(values)[:,None]-wlog)*(RES/math.log(47))).astype(int)
        prob=(weights[:,None]*DIST[hcap,ix]).sum(axis=0)/len(fine)
        costs[h]=-np.log(np.maximum(prob,1e-15))
    return costs

def plan(ex,bases,keep,H,x):
    source=ROOT/'variants'/f'{ex}-60.npz'
    with np.load(source) as a:rlo=a['residues'][:bases];m=int(a['modulus'][0])
    k=np.arange(H+1)
    costs=table(ex,H,x)
    opts=[allowed(p,CORE+(ex,)) for p in HIG]
    shape=tuple(len(rr) for rr in opts)
    index=[]
    for p,rs in zip(HIG,opts):
        lu=np.full(p,-1,dtype=int);lu[rs]=np.arange(len(rs));index.append(lu[k%p])
    # For each subset of newly assigned primes, the finite difference changes
    # only the shifts in its matching residue slices.
    dims={}
    for j in range(1,8):
        use=[i for i in range(3) if j>>i&1]
        ok=np.logical_and.reduce([index[i]>=0 for i in use])
        sub=tuple(shape[i] for i in use)
        ids=np.ravel_multi_index(tuple(index[i][ok] for i in use),sub)
        view=tuple(shape[i] if i in use else 1 for i in range(3))
        dims[j]=(ok,ids,math.prod(sub),view)
    mat=np.meshgrid(*opts,indexing='ij')
    hi_crt=sum(a*(P//p)*pow(P//p,-1,p) for a,p in zip(mat,HIG)).ravel()%P
    high=np.empty((len(rlo),keep),dtype=np.uint32)
    summary=[]
    for j,rv in enumerate(rlo):
        r=int(rv);basebits=np.zeros(len(k),dtype=np.uint16)
        for i,p in enumerate(W):basebits|=(k%p==r%p).astype(np.uint16)<<i
        local=np.stack([costs[k,basebits|(idx<<6)] for idx in range(8)])
        for b in range(3):
            for idx in range(8):
                if idx>>b&1:local[idx]-=local[idx^(1<<b)]
        scores=np.full(shape,local[0].sum())
        for idx,(ok,ids,n,view) in dims.items():
            scores+=np.bincount(ids,weights=local[idx,ok],minlength=n).reshape(view)
        flat=scores.ravel();best=bestidx(flat,keep)
        high[j]=hi_crt[best]
        summary.append((float(flat[best[0]]),float(flat[best[-1]]),float(flat.mean())))
    dest=ROOT/'extended'/f'{ex}.npz';tmp=dest.with_suffix('.part.npz')
    np.savez(tmp,base=rlo,high=high,base_modulus=np.array([m],dtype=np.uint64),summary=summary);tmp.replace(dest)
    print(ex,'base_classes',len(rlo),'locally_admissible_triples',math.prod(shape),'selected',keep,'modulus',m*P,
          'mean_best_cutoff_uniform',np.mean(summary,axis=0),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--bases',type=int,default=2000);a.add_argument('--keep',type=int,default=768)
    args=a.parse_args();(ROOT/'extended').mkdir(exist_ok=True)
    for ex in (56,120,16):plan(ex,args.bases,args.keep,768,1e26)
