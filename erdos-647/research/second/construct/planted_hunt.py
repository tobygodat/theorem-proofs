"""Plant explicitly allocated semiprime factors at secondary early shifts while sieving the fourteen primes."""
import argparse
import itertools
import json
import math
import os
from averaged import cr
from design import ROOT
from lift_design import CORE
from multi_hunt import batchrun
from smooth_subsets import shape,POOL
from score_real import primes_to

def allocations(ex,heads,aligned,bound):
    allowed=[p for p in primes_to(bound) if p>=41]
    K=CORE+(ex,)
    choices=[[p for p in allowed if all((h-v)%p for v in K+tuple(x for x in heads if x!=h))] for h in heads]
    for B in itertools.combinations((p for p in POOL if p<=79),aligned):
        qs,rs=shape(ex,B);small=math.prod(qs);rbase=cr(qs,rs)
        for alloc in itertools.product(*choices):
            if len(set(B+alloc))!=len(B)+len(alloc):continue
            M=small;r=rbase
            for h,p in zip(heads,alloc):
                r+=M*((h-r)*pow(M,-1,p)%p);M*=p
            yield M,r,alloc

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int)
    ap.add_argument('--heads',type=int,nargs='+',required=True);ap.add_argument('--aligned',type=int,default=1)
    ap.add_argument('--bound',type=int,default=251);ap.add_argument('--batch',type=int,default=200_000_000_000)
    ap.add_argument('--branches',type=int,nargs='+',default=[16,56,120]);a=ap.parse_args()
    os.environ['SIEVE_BINARY']='planted';os.environ['PLANT_SHIFTS']=','.join(map(str,a.heads))
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen'];dest=ROOT/'runs'/a.tag;dest.mkdir(exist_ok=True,parents=True)
    for ex in a.branches:
        data=[]
        for M,r,alloc in allocations(ex,tuple(a.heads),a.aligned,a.bound):
            t=(a.lo-r+M-1)//M;c=(a.hi-r)//M-t+1
            if c>0:data.append((c,M,r,t,alloc))
        data.sort(reverse=True);batch=[];points=0;which=0
        for c,M,r,t,alloc in data:
            if batch and (points+c>a.batch or len(batch)>=30000):
                batchrun(dest/f'{which}-{ex}',batch,ex,cfg['early'],cfg['late'],14)
                which+=1;batch=[];points=0
            batch.append(' '.join(map(str,(M,r,t,c,79,*alloc)))+'\n');points+=c
        if batch:batchrun(dest/f'{which}-{ex}',batch,ex,cfg['early'],cfg['late'],14)
    (dest/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
