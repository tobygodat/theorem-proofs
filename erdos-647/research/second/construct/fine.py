"""Jointly rank small-adic lifts and already ranked 17--37 vectors on their interacting shifts."""
import argparse
from collections import defaultdict
import json
import math
import numpy as np
from design import ROOT,WHEEL,rough_model
from prepare import MODULUS,BASEMOD,filename
from lift_design import Q,CORE

FINE=MODULUS*60
PM=(2,3,5,7,11,13)
DIST,RES=rough_model()
BITS=np.arange(64)
WMULT=np.array([2**i.bit_count() for i in range(64)])
WLOG=np.array([sum(math.log(p) for j,p in enumerate(WHEEL) if i>>j&1) for i in range(64)])
def templates():
    out=defaultdict(set)
    for v in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()):
        loss,_,extra,r=v
        out[extra,tuple(a%m for a,m in zip(r,BASEMOD))].add(tuple(r))
    return out
def cost(k,exponents,ld,x):
    t=np.prod(exponents+1,axis=1)
    h=np.maximum((k+2)//(t[:,None]*WMULT),1)
    j=np.floor(np.log2(h)).astype(int)
    index=np.rint((math.log(x)-ld[:,None]-WLOG)*(RES/math.log(37))).astype(int)
    return -np.log(np.maximum(DIST[j,index],1e-15))
def calc(extra,i,allowed,count,window=1024,x=2e23,seed_count=65536):
    with np.load(filename(extra,i)) as data:
        rs=data['residues'][:seed_count];coarse=data['scores'][:seed_count];small=tuple(map(int,data['small']))
    fine=np.array(sorted(allowed[extra,small]),dtype=int)
    allr=np.vstack((np.array(small),fine))
    qs=np.vstack((np.array(BASEMOD),np.broadcast_to(Q,fine.shape)))
    logs=np.log([2,3,5,7])
    shifts=set(CORE+(extra,))
    # Starting with the coarse score lets only the k at which a lift can change
    # the smooth part enter these per-vector corrections.
    ranked=np.broadcast_to(coarse,(len(fine),len(rs))).copy()
    for k in range(1,window+1):
        if k in shifts or not any((k-sm)%q==0 for sm,q in zip(small,BASEMOD[:3])):continue
        d=np.gcd(np.abs(allr-k),qs)
        ex=np.rint(np.log(d)/logs).astype(int)
        ex=np.column_stack((ex,np.full(len(ex),int(k%11==0)),np.full(len(ex),int(k%13==0))))
        if np.all(ex==ex[0]):continue
        ld=ex@np.log(PM)
        costs=cost(k,ex,ld,x)
        w=np.zeros(len(rs),dtype=np.uint8)
        for j,p in enumerate(WHEEL):w|=((rs%p==k%p).astype(np.uint8)<<j)
        ranked+=(costs[1:,w]-costs[:1,w]).astype(np.float32)
    flat=ranked.ravel()
    count=min(len(flat),count)
    cutoff=np.partition(flat,count-1)[count-1]
    below=np.flatnonzero(flat<cutoff);ties=np.flatnonzero(flat==cutoff)
    best=np.concatenate((below,ties[:count-len(below)]))
    best=best[np.lexsort((best,flat[best]))]
    li,wi=np.unravel_index(best,ranked.shape)
    targets=fine[li];base=rs[wi]
    t=np.zeros(len(best),dtype=np.int64)
    for j,(lo,hi) in enumerate(zip(BASEMOD[:3],Q[:3])):
        ratio=hi//lo
        diff=(targets[:,j]-(base%hi).astype(np.int64))%hi
        assert not np.any(diff%lo)
        h=diff//lo*pow(MODULUS//lo,-1,ratio)%ratio
        t+=h*(60//ratio)*pow(60//ratio,-1,ratio)
    t%=60
    residues=base+np.uint64(MODULUS)*t.astype(np.uint64)
    assert FINE<=2**64 and np.all(residues<FINE)
    for j,q in enumerate(Q):assert np.all(residues%q==targets[:,j])
    dst=ROOT/'fine'/f'{extra}-{i}.npz';tmp=dst.with_suffix('.part.npz')
    np.savez(tmp,residues=residues,scores=flat[best]);tmp.replace(dst)
    print(extra,i,len(fine),len(base),round(float(flat[best[0]]),4),round(float(flat[best[-1]]),4),flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('begin',type=int);ap.add_argument('end',type=int)
    ap.add_argument('--keep',type=int,default=131072);ap.add_argument('--seeds',type=int,default=65536);ap.add_argument('--force',action='store_true')
    args=ap.parse_args();(ROOT/'fine').mkdir(exist_ok=True);all_lifts=templates()
    for i in range(args.begin,args.end):
        for ex in (120,56,16):
            if (ROOT/'fine'/f'{ex}-{i}.npz').exists() and not args.force:continue
            calc(ex,i,all_lifts,args.keep,seed_count=args.seeds)
if __name__=='__main__':main()
