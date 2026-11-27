"""Matched full checks after optimizing actual residues at every prime from 41 through 251."""
import argparse
import gzip
import json
import math
from pathlib import Path
import random
from statistics import mean
import sys
import numpy as np
from design import ROOT,rough_model
from prepare import MODULUS,SMALL,WHEEL,filename
from lift_design import CORE
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
from certify import primes_to
import whole

HIGH=[p for p in primes_to(251) if p>37]
DIST,RES=rough_model()
WINDOW=768
K=np.arange(1,WINDOW+1)
def costs(t,ld,X):
    j=np.floor(np.log2(np.maximum((K+2)//t,1))).astype(int)
    u=(math.log(X)-ld)/math.log(251)
    ix=np.rint(u*RES).astype(int)
    return -np.log(np.maximum(1e-15,DIST[j,ix]))
def base_parts(r):
    t=np.ones(WINDOW,dtype=int);ld=np.zeros(WINDOW)
    for q,p in zip(SMALL+WHEEL,(2,3,5,7,11,13)+WHEEL):
        rx=r%q
        power=np.gcd(np.abs(K-rx),q)
        t*=np.rint(np.log(power)/math.log(p)).astype(int)+1
        ld+=np.log(power)
    return t,ld
def highrank(r,center,span,extra):
    mandatory=sorted(CORE+(extra,))
    base=MODULUS*center+r
    w=bytearray(span)
    for p in HIGH:
        inv=pow(MODULUS,-1,p)
        for k in mandatory:
            a=(k-base)*inv%p
            w[a::p]=b'\1'*len(w[a::p])
    tt=np.flatnonzero(np.frombuffer(w,dtype=np.uint8)==0)
    T,LD=base_parts(r)
    init=costs(T,LD,base)
    # A one-prime perturbation to the loss supplies a cheap first-stage rank.
    # Recalculate interactions exactly for the shortlist.
    basecost=init.copy()
    exclusion=np.array(mandatory)-1
    basecost[exclusion]=0.
    basecost=basecost.sum()
    approximate=np.zeros(len(tt))+basecost
    mods=[]
    for p in HIGH:
        rr=((base%p)+(MODULUS%p)*(tt%p))%p
        mods.append(rr)
        delta=costs(2*T,LD+math.log(p),base)-init
        delta[exclusion]=0.
        marginal=np.bincount(K%p,weights=delta,minlength=p)
        approximate+=marginal[rr]
    def precise(js):
        ts=np.broadcast_to(T,(len(js),WINDOW)).copy();ld=np.broadcast_to(LD,ts.shape).copy()
        for p,mm in zip(HIGH,mods):
            hit=mm[js,None]==(K%p)
            ts*=1+hit
            ld+=math.log(p)*hit
        v=costs(ts,ld,base)
        v[:,exclusion]=0.
        return v.sum(axis=1)
    shortlist=np.argsort(approximate)[:150]
    full=precise(shortlist)
    return tt,shortlist[int(full.argmin())],float(full.min()),precise
def main():
    a=argparse.ArgumentParser();a.add_argument('--pairs',type=int,default=36)
    a.add_argument('--span',type=int,default=1_000_000)
    a.add_argument('--seed',type=int,default=6477647)
    a=a.parse_args();rng=random.Random(a.seed)
    totals=[[],[]]
    with (ROOT/'high-control.jsonl').open('w') as log,gzip.open(ROOT/'high-control-certificates.jsonl.gz','wt') as cert:
        for pi in range(a.pairs):
            extra=(16,56,120)[pi%3]
            # Select genuinely different but comparably high-quality CRT classes.
            depth=rng.randrange(10)
            with np.load(filename(extra,depth)) as g: r=int(g['residues'][rng.randrange(4096)])
            center=rng.randrange((10**22+10**18)//MODULUS+1,4*10**23//MODULUS-a.span)
            tt,best,risk,precise=highrank(r,center,a.span,extra)
            ref=rng.randrange(len(tt))
            for j,ind,pred in [(0,best,risk),(1,ref,float(precise(np.array([ref]))[0]))]:
                n=(center+int(tt[ind]))*MODULUS+r
                d=whole.make(n);v=whole.replay(d)
                ks={k for k,t in v['violations_k_and_tau']};mand=set(CORE+(extra,))
                row={'pair':pi,'arm':('best','uniform')[j],'n':n,'branch':extra,'screened':len(tt),'score':pred,'outside14':len(ks-mand),'violations':len(ks),'excess':v['max_tau_minus_k_among_violations']}
                totals[j].append(row['outside14'])
                print(json.dumps(row,separators=(',',':')),file=log,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            print(pi,len(tt),totals[0][-1],totals[1][-1],round(mean(totals[0]),2),round(mean(totals[1]),2),flush=True)
if __name__=='__main__': main()
