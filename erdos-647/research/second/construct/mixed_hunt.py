"""Search all multipliers with exactly h distinct medium prime factors, grouped across moduli."""
import argparse
import itertools
import json
import math
import os
from design import ROOT
from multi_hunt import batchrun
from smooth_subsets import POOL,START

def rows(ex,h,lo,hi,limit=None):
    two=16 if ex==16 else 128
    odd=9*5*7*11*13*math.prod(START)
    partial=itertools.islice(itertools.combinations(POOL,h),limit)
    for B in partial:
        part=odd*math.prod(B);M=two*part
        r=0 if ex==16 else part*((ex*pow(part,-1,two))%two)
        start=(lo-r+M-1)//M;count=(hi-r)//M-start+1
        if count>0:yield M,r,start,count

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int)
    ap.add_argument('--factors',nargs='+',type=int,default=[7,6,5]);ap.add_argument('--branches',nargs='+',type=int,default=[16,56,120])
    ap.add_argument('--batch',type=int,default=200_000_000_000);ap.add_argument('--limit',type=int)
    args=ap.parse_args();out=ROOT/'runs'/args.tag;out.mkdir(exist_ok=True,parents=True)
    os.environ['SIEVE_BINARY']='mixed';cfg=json.loads((ROOT/'tuning.json').read_text())['chosen']
    for h in args.factors:
        for ex in args.branches:
            data=sorted(rows(ex,h,args.lo,args.hi,args.limit),key=lambda v:v[3],reverse=True)
            batch=[];points=0;b=0
            for M,r,t,c in data:
                if batch and (points+c>args.batch or len(batch)>=30000):
                    batchrun(out/f'{h}-{ex}-{b}',batch,ex,cfg['early'],cfg['late'],14)
                    b+=1;batch=[];points=0
                batch.append(f'{M} {r} {t} {c} 127\n');points+=c
            if batch:batchrun(out/f'{h}-{ex}-{b}',batch,ex,cfg['early'],cfg['late'],14)
    (out/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
