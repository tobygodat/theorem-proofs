"""Target the two uncovered early shifts 15 and 36 on the minimal-budget 3-adic family."""
import argparse
import itertools
import json
import math
import os
from averaged import cr
from design import ROOT
from lift_design import CORE
from multi_hunt import batchrun
from score_real import primes_to
from smooth_subsets import POOL
from tradeoff36 import base

def rays(ex,fine,aligned,low,high):
    # The allotted prime is larger than the other shift differences and the
    # aligned primes. Each successful semiprime has one possible allotted factor.
    pool=[p for p in primes_to(high) if p>=low]
    for B in itertools.combinations([p for p in POOL if p<=79],aligned):
        qs,rr=base(ex,fine,B);m=math.prod(qs);r=cr(qs,rr)
        for p in pool:
            M=m*p;y=r+m*((15-r)*pow(m,-1,p)%p)
            yield M,y,p

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int)
    ap.add_argument('--low-prime',type=int,default=257);ap.add_argument('--high-prime',type=int,default=32749)
    ap.add_argument('--aligned',type=int,default=1);ap.add_argument('--fine',action='store_true');a=ap.parse_args()
    assert a.low_prime>120
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen'];out=ROOT/'runs'/a.tag;out.mkdir(exist_ok=True,parents=True)
    os.environ['SIEVE_BINARY']='planted';os.environ['PLANT_SHIFTS']='36,15'
    for ex in (56,120):
        data=[]
        for M,r,p in rays(ex,a.fine,a.aligned,a.low_prime,a.high_prime):
            s=(a.lo-r+M-1)//M;c=(a.hi-r)//M-s+1
            if c>0:data.append((c,M,r,s,p))
        data.sort(reverse=True);b=[];points=0;j=0
        for c,M,r,s,p in data:
            if b and (points+c>200_000_000_000 or len(b)>=30000):
                batchrun(out/f'{ex}-{j}',b,ex,cfg['early'],cfg['late'],14);b=[];points=0;j+=1
            b.append(f'{M} {r} {s} {c} 79 1 {p}\n');points+=c
        if b:batchrun(out/f'{ex}-{j}',b,ex,cfg['early'],cfg['late'],14)
    (out/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
