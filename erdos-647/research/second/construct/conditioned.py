"""Later-shift risk conditional on avoiding every compulsory root at the remaining small primes."""
from functools import lru_cache
import math
import numpy as np
from design import ROOT,rough_model
from lift_design import CORE
from score_real import primes_to

DIST,RES=rough_model()
@lru_cache(maxsize=24)
def background(ex,window=768,y=4001,wheel_max=37):
    k=np.arange(window+1);shifts=CORE+(ex,)
    # More than log2(window+2) additional distinct prime factors cannot pass.
    maxj=(window+2).bit_length()-1
    weight=np.zeros((maxj+1,len(k)));weight[0]=1.
    logsum=np.zeros_like(weight)
    for p in primes_to(y):
        if p<=wheel_max:continue
        bad={z%p for z in shifts}
        can=~np.isin(k%p,list(bad))
        hit=can/(p-len(bad))
        nxt=weight*(1-hit);newlog=logsum*(1-hit)
        nxt[1:]+=weight[:-1]*hit
        newlog[1:]+=(logsum[:-1]+math.log(p)*weight[:-1])*hit
        weight,logsum=nxt,newlog
    meanlog=np.divide(logsum,weight,out=np.zeros_like(logsum),where=weight>0)
    return weight,meanlog

def corrected(ex,k,logsize,logd,t,window=768,y=4001,wheel_max=37):
    # logd and t may have any shape. k indexes the marginal for the given shift.
    w,l=background(ex,window,y,wheel_max);prob=np.zeros_like(logd,dtype=float)
    for j in range(len(w)):
        budget=(k+2)//(t<<j)
        h=np.floor(np.log2(np.maximum(budget,1))).astype(int)
        ix=np.clip(np.rint((logsize-logd-l[j,k])*(RES/math.log(y))).astype(int),RES,DIST.shape[1]-1)
        prob+=w[j,k]*DIST[h,ix]
    return prob

def evaluate(n,H=768,y=4001):
    k=np.arange(H+1);t=np.ones(H+1,dtype=int);ld=np.zeros(H+1)
    ex=16 if n%16==0 else n%128
    for p in primes_to(37):
        power=p
        while power<=n:
            rem=n%power
            mask=(k%power==rem) if power<2**63 else np.array([int(v)%power==rem for v in k])
            if not np.any(mask):break
            if power==p:
                e=mask.astype(int)
            else:e+=mask
            if power>n//p:break
            power*=p
        if n%p<=H:t*=1+e;ld+=math.log(p)*e
    base=(k+2)//t
    h=np.floor(np.log2(np.maximum(base,1))).astype(int)
    ix=np.clip(np.rint((math.log(n)-ld)*(RES/math.log(37))).astype(int),RES,DIST.shape[1]-1)
    old=DIST[h,ix]
    new=corrected(ex,k,math.log(n),ld,t,H,y)
    excluded=np.array((0,)+CORE+(ex,),dtype=int)
    old[excluded]=1;new[excluded]=1
    return (float((1-old).sum()),float((1-new).sum()),
            float(-np.log(np.maximum(old,1e-15)).sum()),float(-np.log(np.maximum(new,1e-15)).sum()))
