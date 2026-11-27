"""Choose CRT vectors on alternative prime supports using conditional omitted-prime probabilities."""
import argparse
import math
from pathlib import Path
import numpy as np
from design import ROOT,rough_model
from lift_design import CORE

QSM=(256,27,25,49,11,13)
PSM=(2,3,5,7,11,13)
BASE3=(17,19,23)
TRIPLES=((29,31,41),(29,31,43),(29,37,47),(29,41,53),(31,37,59),(31,43,61),(37,41,67),(41,47,71),
         (29,31,47),(29,37,43),(31,37,41),(29,43,59),(31,41,47),(37,43,53),(29,47,61),(31,47,67))
ALLP=(17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97)
DIST,RES=rough_model()
def small(extra):
    return ({16:0,56:184,120:248}[extra],0,0,0,0,0)
def allowed(p,shifts):
    bad={int(k%p) for k in shifts}
    return np.array([i for i in range(p) if i not in bad],dtype=int)
def probs(k,p,shifts):
    opts=allowed(p,shifts)
    return np.isin(k%p,opts)/len(opts)
def score_tables(wheel,extra,window,x,y=None,partial=True,smallqs=None,smallrr=None):
    y=wheel[-1] if y is None else y
    assert wheel[-1]<=y<=ALLP[-1]
    shifts=sorted(CORE+(extra,))
    k=np.arange(window+1)
    e=np.ones(len(k),dtype=int);ld=np.zeros(len(k))
    for q,p,r in zip(QSM if smallqs is None else smallqs,PSM,small(extra) if smallrr is None else smallrr):
        g=np.gcd(np.abs(k-r),q)
        e*=1+np.rint(np.log(g)/math.log(p)).astype(int)
        ld+=np.log(g)
    # Given the compulsory prime constellation, each remaining prime chooses
    # uniformly among residues outside its roots in the comparison model.
    omitted=[p for p in ALLP if p<=y and p not in wheel]
    a=np.ones((1,len(k)));aw=np.zeros_like(a)
    for p in omitted:
        hit=probs(k,p,shifts)
        b=np.zeros((len(a)+1,len(k)));bw=np.zeros_like(b)
        b[:-1]+=a*(1-hit); b[1:]+=a*hit
        bw[:-1]+=aw*(1-hit); bw[1:]+=(aw+math.log(p)*a)*hit
        a,aw=b,bw
    meanlog=np.divide(aw,a,out=np.zeros_like(aw),where=a>0)
    masks=np.arange(64)
    t=np.array([2**int(m).bit_count() for m in masks])
    wd=np.array([sum(math.log(p) for j,p in enumerate(wheel) if int(m)>>j&1) for m in masks])
    table=np.zeros((len(k),64))
    for s,(weight,mlog) in enumerate(zip(a,meanlog)):
        ratio=(k[:,None]+2)//((e[:,None]*t)<<s)
        h=np.floor(np.log2(np.maximum(ratio,1))).astype(int)
        index=np.rint((math.log(x)-ld[:,None]-mlog[:,None]-wd)*(RES/math.log(y))).astype(int)
        table+=weight[:,None]*DIST[h,index]
    table[[0]+shifts]=1.
    if not partial:return -np.log(np.maximum(table,1e-15))
    levels=[table]
    for i in range(5,-1,-1):
        hit=probs(k,wheel[i],shifts)[:,None]
        rhs=levels[-1]
        levels.append((1-hit)*rhs+hit*rhs[:,masks|(1<<i)])
    return [-np.log(np.maximum(v,1e-15)) for v in levels[::-1]]
def bestidx(flat,num):
    if len(flat)<=num:sel=np.arange(len(flat))
    else:
        v=np.partition(flat,num-1)[num-1]
        left=np.flatnonzero(flat<v);eq=np.flatnonzero(flat==v)
        sel=np.concatenate((left,eq[:num-len(left)]))
    return sel[np.lexsort((sel,flat[sel]))]
def variant(ex,index,beam,size,window,x,triple=None,y=None,smallqs=None,smallrr=None):
    wheel=BASE3+(TRIPLES[index] if triple is None else tuple(triple))
    shifts=sorted(CORE+(ex,))
    k=np.arange(window+1)
    qs=QSM if smallqs is None else tuple(smallqs);rr=small(ex) if smallrr is None else tuple(smallrr)
    levels=score_tables(wheel,ex,window,x,y,smallqs=qs,smallrr=rr)
    wm=np.zeros((1,len(k)),dtype=np.uint8);coords=np.empty((1,0),dtype=np.uint8)
    for i,p in enumerate(wheel):
        opts=allowed(p,shifts)
        nxt=levels[i+1]
        # Each prospective residue changes one column of every block of p shifts.
        plain=nxt[k,wm];base=plain.sum(axis=1)
        delta=nxt[k,wm|(1<<i)]-plain
        pad=(-len(k))%p
        if pad:delta=np.pad(delta,((0,0),(0,pad)))
        by=delta.reshape(len(wm),-1,p).sum(axis=1)
        totals=base[:,None]+by[:,opts]
        keep=size if i==5 else beam
        sel=bestidx(totals.ravel(),keep)
        parent,j=np.unravel_index(sel,totals.shape);r=opts[j]
        coords=np.column_stack((coords[parent],r)).astype(np.uint8)
        if i<5:wm=wm[parent]+((k%p)==r[:,None]).astype(np.uint8)*(1<<i)
        else:score=totals.ravel()[sel]
    M=math.prod(qs+wheel);assert M<2**64
    start=sum(r*(M//q)*pow(M//q,-1,q) for r,q in zip(rr,qs))%M
    residues=np.full(len(coords),start,dtype=np.uint64)
    for j,p in enumerate(wheel):
        lut=np.array([v*(M//p)*pow(M//p,-1,p)%M for v in range(p)],dtype=np.uint64)
        value=lut[coords[:,j]];gap=np.uint64(M)-value
        residues=np.where(residues>=gap,residues-gap,residues+value)
    assert np.all(residues%360360==0)
    dest=ROOT/'variants'/f'{ex}-{index}.npz';tmp=dest.with_suffix('.part.npz')
    np.savez(tmp,residues=residues,scores=score.astype(np.float32),modulus=np.array([M],dtype=np.uint64));tmp.replace(dest)
    print(ex,index,wheel,M,len(coords),round(score[0],3),round(score[-1],3),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--beam',type=int,default=4096);ap.add_argument('--keep',type=int,default=65536)
    ap.add_argument('--begin',type=int,default=0);ap.add_argument('--end',type=int,default=len(TRIPLES));ap.add_argument('--window',type=int,default=768)
    a=ap.parse_args();(ROOT/'variants').mkdir(exist_ok=True)
    for i in range(a.begin,a.end):
        for ex in (56,120,16):
            if not (ROOT/'variants'/f'{ex}-{i}.npz').exists():variant(ex,i,a.beam,a.keep,a.window,3e23)
