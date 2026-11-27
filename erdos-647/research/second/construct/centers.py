"""Find translated smooth alignments that automatically protect all fourteen obligatory shifts."""
import argparse
import json
import math
import numpy as np
from design import ROOT,rough_model
from smooth_subsets import POOL,START,ranked
from lift_design import CORE

DIST,RES=rough_model()
def smooth_centers(ex,L):
    K=CORE+(ex,);bound=L+max(K)
    v=np.array([1],dtype=int)
    for p in (2,3,5,7,11,13,17,19,23):
        chunks=[v];power=p
        while power<=bound:
            chunks.append(power*v[v<=bound//power]);power*=p
        v=np.concatenate(chunks)
    ok=np.zeros(bound+1,dtype=bool);ok[v]=True
    c=np.arange(-L,L+1)
    for k in K:c=c[ok[np.abs(k-c)]]
    return c
def scores(ex,centers,B,H=768,X=1e26):
    K=CORE+(ex,);k=np.arange(1,H+1)
    qs=(256,27,25,49,11,13)+START
    rs=({16:0,56:184,120:248}[ex],)+(0,)*(len(qs)-1)
    D=np.ones(len(k),dtype=int);T=np.ones(len(k),dtype=int)
    for q,p,r in zip(qs,(2,3,5,7,11,13)+START,rs):
        v=np.gcd(np.abs(k-r),q);D*=v;T*=1+np.rint(np.log(v)/math.log(p)).astype(int)
    ld=np.broadcast_to(np.log(D),(len(centers),len(k))).copy();t=np.broadcast_to(T,ld.shape).copy()
    for p in B:
        hit=(centers%p)[:,None]==k%p;ld+=hit*math.log(p);t*=1+hit
    # Integrate the other medium primes in the finite local model. Omitted
    # primes smaller than the fourth selected factor cannot divide n-center.
    y=127;maxj=8
    w=np.zeros((maxj+1,len(centers),len(k)));l=np.zeros_like(w);w[0]=1.
    for p in POOL:
        if p in B:continue
        bad={kk%p for kk in K}
        eligible=~np.isin(k%p,list(bad));width=p-len(bad)
        if p<B[-1]:
            prob=(eligible[None,:] & ((centers%p)[:,None]!=k%p))/(width-1)
        else:prob=eligible[None,:]/width
        nw=w*(1-prob);nl=l*(1-prob)
        nw[1:]+=w[:-1]*prob;nl[1:]+=(l[:-1]+math.log(p)*w[:-1])*prob
        w,l=nw,nl
    pr=np.zeros_like(ld)
    for j,(wt,ls) in enumerate(zip(w,l)):
        ml=np.divide(ls,wt,out=np.zeros_like(ls),where=wt>0)
        h=np.floor(np.log2(np.maximum((k+2)//(t<<j),1))).astype(int)
        ix=np.rint((math.log(X)-ld-ml)*(RES/math.log(y))).astype(int)
        pr+=wt*DIST[h,ix]
    pr[:,np.array(K)-1]=1.
    return -np.log(np.maximum(pr,1e-15)).sum(axis=1),(1-pr).sum(axis=1)
def main():
    a=argparse.ArgumentParser();a.add_argument('--limit',type=int,default=10**6);a.add_argument('--subsets',type=int,default=180);args=a.parse_args();out={}
    for ex in (16,56,120):
        C=smooth_centers(ex,args.limit)
        family=ranked(ex)[:1000]
        picks=np.linspace(0,len(family)-1,args.subsets,dtype=int)
        losses=[];means=[]
        for j in picks:
            u,v=scores(ex,C,family[int(j)]);losses.append(u);means.append(v)
        u=np.mean(losses,axis=0);v=np.mean(means,axis=0)
        order=np.argsort(u)
        rows=[{'center':int(C[i]),'loss':float(u[i]),'mean_failures':float(v[i])} for i in order]
        out[ex]=rows
        print(ex,'23-smooth centers',len(C),'best',rows[:8],flush=True)
    (ROOT/'centers.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
