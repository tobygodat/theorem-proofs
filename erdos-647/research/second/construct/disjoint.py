"""Assign one optimized wheel to each disjoint small-prime CRT class."""
import argparse
from collections import defaultdict
import json
import math
import numpy as np
from variants import ROOT,BASE3,CORE,allowed,score_tables,variant
from prepare import shortlist,BASEMOD
from lift_design import Q
P=(2,3,5,7)
TRIAL=((29,31,37),(29,31,41),(29,31,43),(29,37,41),(31,37,43),(29,31,53),(29,37,47))
def refine(coarse,fine,K):
    qs=[];rr=[]
    for p,q,upper,r in zip(P,BASEMOD,Q,fine):
        while any((r-k)%q==0 for k in K):q*=p
        assert q<=upper
        qs.append(q);rr.append(r%q)
    return tuple(qs)+(11,13),tuple(rr)+(0,0)
def choose(ex,qs,rr,window=512):
    K=CORE+(ex,);k=np.arange(window+1)
    cand=[]
    for tri in TRIAL:
        W=BASE3+tri
        model=score_tables(W,ex,window,3e23,97,False,qs,rr)
        opts=[allowed(p,K) for p in W]
        m=sum(((k%p==0).astype(np.uint8)<<j) for j,p in enumerate(W))
        for _ in range(3):
            old=m.copy()
            for j,(p,rs) in enumerate(zip(W,opts)):
                m &= np.uint8(63^(1<<j))
                delta=np.bincount(k%p,weights=model[k,m|(1<<j)]-model[k,m],minlength=p)
                r=rs[np.argmin(delta[rs])];m|=(k%p==r).astype(np.uint8)<<j
            if np.array_equal(m,old):break
        loss=float(model[k,m].sum())
        gain=sum(math.log(p/len(rs)) for p,rs in zip(W,opts))
        cand.append((loss-gain,tri,loss))
    return sorted(cand)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('begin',type=int);ap.add_argument('end',type=int)
    ap.add_argument('--keep',type=int,default=65536);ap.add_argument('--branches',nargs='+',type=int,default=[56,120,16])
    args=ap.parse_args()
    catalog=shortlist();bestfine={}
    for loss,bad,ex,f in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()):
        co=tuple(r%q for r,q in zip(f,BASEMOD));bestfine.setdefault((ex,co),f)
    manifest=ROOT/f'disjoint-{args.begin}-{args.end}.jsonl'
    with manifest.open('w') as records:
        for i in range(args.begin,args.end):
            for ex in args.branches:
                if i>=len(catalog[ex]):continue
                coarse=catalog[ex][i][1];f=bestfine[ex,coarse];K=tuple(sorted(CORE+(ex,)))
                qs,rr=refine(coarse,f,K)
                cs=choose(ex,qs,rr)
                # Within one tenth of a log-score unit, allocate different close
                # alternatives to different coarse classes; every class is used once.
                close=[v for v in cs if v[0]<=cs[0][0]+.10]
                choice=close[(i+ex)%len(close)]
                idx=100+i
                d=dict(index=idx,branch=ex,coarse=coarse,small_moduli=qs,small_residues=rr,support=choice[1],proxy=choice[0],best_proxy=cs[0][0])
                print(json.dumps(d,separators=(',',':')),file=records,flush=True)
                if not (ROOT/'variants'/f'{ex}-{idx}.npz').exists():
                    variant(ex,idx,4096,args.keep,768,3e23,triple=choice[1],y=97,smallqs=qs,smallrr=rr)
if __name__=='__main__':main()
