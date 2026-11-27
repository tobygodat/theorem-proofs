"""Jointly score the best small-prime lifts and the 17-through-37 wheel."""
import argparse
from collections import defaultdict
import json,math
from pathlib import Path
import numpy as np
from design import ROOT,WHEEL,scores
from lift_design import CORE

BASEMOD=(128,27,25,49)
SMALL=(128,27,25,49,11,13)
MODULUS=math.prod(SMALL+WHEEL)

def shortlist():
    by=defaultdict(list)
    for loss,bad,extra,rr in map(json.loads,(ROOT/'lifts.jsonl').read_text().splitlines()):
        r=tuple(v%q for v,q in zip(rr,BASEMOD))
        by[extra,r].append(loss)
    out=defaultdict(list)
    for (ex,r),a in by.items():
        m=min(a)
        eff=m-math.log(sum(math.exp(m-v) for v in a)/60)
        out[ex].append((eff,r))
    return {key:sorted(vals) for key,vals in out.items()}

def choices(extra):
    K=sorted(CORE+(extra,))
    return [tuple(r for r in range(p) if all(r!=k%p for k in K)) for p in WHEEL]

def filename(extra,i): return ROOT/'grids'/f'{extra}-{i}.npz'

def compute(extra,i,entry,keep,window,x):
    loss,r=entry
    base=tuple(zip((2,3,5,7,11,13),(7,3,2,2,1,1),r+(0,0)))
    k=tuple(sorted(CORE+(extra,)))
    a=scores(window,x,base=base,shifts_in=k).ravel()
    # The lexicographic class index resolves the rare score ties.
    selection=np.argsort(a,kind='stable')[:keep]
    options=choices(extra)
    shape=tuple(map(len,options))
    indices=np.unravel_index(selection,shape)
    # Integer CRT sums are evaluated without uint64 overflow.
    base_r=0
    for q,s in zip(SMALL,r+(0,0)):
        base_r=(base_r+s*(MODULUS//q)*pow(MODULUS//q,-1,q))%MODULUS
    residues=np.full(len(selection),base_r,dtype=np.uint64)
    for j,(p,opts) in enumerate(zip(WHEEL,options)):
        vals=np.array([v*(MODULUS//p)*pow(MODULUS//p,-1,p)%MODULUS for v in opts],dtype=np.uint64)
        residues=(residues+vals[indices[j]])%MODULUS
    np.savez(filename(extra,i),residues=residues,scores=a[selection].astype(np.float32),small=np.array(r))
    print(extra,i,r,round(loss,3),len(a),round(a[selection[0]],3),round(a[selection[-1]],3),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('begin',type=int)
    ap.add_argument('end',type=int)
    ap.add_argument('--branches',type=int,nargs='+',default=[16,56,120])
    ap.add_argument('--keep',type=int,default=65536)
    ap.add_argument('--window',type=int,default=1024)
    ap.add_argument('--x',type=float,default=2e23)
    args=ap.parse_args()
    (ROOT/'grids').mkdir(exist_ok=True)
    order=shortlist()
    for j in range(args.begin,args.end):
        for extra in args.branches:
            if j>=len(order[extra]) or filename(extra,j).exists():continue
            compute(extra,j,order[extra][j],args.keep,args.window,args.x)
