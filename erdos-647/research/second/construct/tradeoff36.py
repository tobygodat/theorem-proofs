"""Search families derived from the globally minimal number of supplementary almost-prime budgets."""
import argparse
import itertools
import json
import math
import os
from averaged import cr
from design import ROOT
from multi_hunt import batchrun
from smooth_subsets import POOL,START

def base(ex,fine,B):
    qs=(64 if ex==16 else 128,27,25 if fine else 5,49 if fine else 7,11,13)+START+B
    ss=(0 if ex==16 else ex,18 if ex==16 else 9)+(0,)*(len(qs)-2)
    return qs,ss

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int)
    ap.add_argument('--aligned',type=int,nargs='+',default=[2,1]);ap.add_argument('--fine',action='store_true')
    ap.add_argument('--branches',type=int,nargs='+',default=[56,120,16]);a=ap.parse_args()
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen'];out=ROOT/'runs'/a.tag;out.mkdir(exist_ok=True,parents=True)
    for h in a.aligned:
        for ex in a.branches:
            os.environ['SIEVE_BINARY']='mixed' if ex==16 else 'planted';os.environ['PLANT_SHIFTS']='36'
            rows=[]
            for B in itertools.combinations([p for p in POOL if p<=79],h):
                qs,ss=base(ex,a.fine,B);M=math.prod(qs);r=cr(qs,ss);start=(a.lo-r+M-1)//M;c=(a.hi-r)//M-start+1
                if c>0:rows.append((c,M,r,start))
            rows.sort(reverse=True);batch=[];points=0;idx=0
            for c,M,r,s in rows:
                if batch and points+c>200_000_000_000:
                    batchrun(out/f'{h}-{ex}-{idx}',batch,ex,cfg['early'],cfg['late'],14)
                    idx+=1;batch=[];points=0
                batch.append(' '.join(map(str,(M,r,s,c,79)+(() if ex==16 else (1,))))+'\n');points+=c
            if batch:batchrun(out/f'{h}-{ex}-{idx}',batch,ex,cfg['early'],cfg['late'],14)
    (out/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
