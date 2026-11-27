"""Sieve every selected CRT class with precisely fourteen low budgets at the chosen larger modulus."""
import argparse
import json
import math
import os
import numpy as np
from design import ROOT
from extra_wheel import P,MODULUS
from extended_exact_check import grid
from multi_hunt import batchrun
def project(r,c,m0,high,inv):return r+m0*((c-r)*inv%high)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('axes',type=int,choices=(1,2,3));ap.add_argument('lo',type=int);ap.add_argument('hi',type=int);a=ap.parse_args()
    dest=ROOT/'runs'/a.tag;dest.mkdir(exist_ok=True,parents=True)
    high=math.prod(P[:a.axes]);M=MODULUS*high;inv=pow(MODULUS,-1,high)
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen'];os.environ['PACK_THROUGH']=str(cfg['pack']);os.environ['SIEVE_BINARY']='wide'
    for ex in (16,56,120):
        batch=[];count=0;position=0
        with np.load(grid(ex,a.axes)) as g:
            bases=g['base'];off=g['offset'];codes=g['high']
            for j,rv in enumerate(bases):
                r=int(rv)
                for v in codes[off[j]:off[j+1]]:
                    rr=project(r,int(v),MODULUS,high,inv)
                    start=(a.lo-rr+M-1)//M;c=(a.hi-rr)//M-start+1
                    if c<1:continue
                    if batch and count+c>40_000_000_000:
                        batchrun(dest/f'{a.axes}-{ex}-{position}',batch,ex,cfg['early'],cfg['late'],14)
                        position+=len(batch);batch=[];count=0
                    batch.append(f'{M} {rr} {start} {c}\n');count+=c
        if batch:batchrun(dest/f'{a.axes}-{ex}-{position}',batch,ex,cfg['early'],cfg['late'],14)
    (dest/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
