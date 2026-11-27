"""Partition smooth candidates by a specified number of initial medium prime factors."""
import argparse
import itertools
import json
import math
import os
import numpy as np
from averaged import cr
from design import ROOT
from lift_design import CORE
from variants import allowed
from multi_hunt import batchrun
from score_real import primes_to

START=(17,19,23)
POOL=tuple(p for p in primes_to(127) if p>=29)
def shape(ex,subset):
    qs=(16 if ex==16 else 128,9,5,7,11,13)+START+tuple(subset)
    rr=(0 if ex==16 else ex,)+(0,)*(len(qs)-1)
    return qs,rr
def ranked(ex,weight=1.,factors=4):
    # The number of opportunities per modulus and the probability of all
    # compulsory prime forms both favor earlier primes. Rotate among similar
    # scores so all strata do not have effectively the same prime support.
    K=CORE+(ex,)
    sizes={p:len(allowed(p,K)) for p in POOL}
    gains={p:math.log(p/sizes[p]) for p in POOL};losses={p:math.log(1-1/sizes[p]) for p in POOL}
    before={p:sum(losses[q] for q in POOL if q<p) for p in POOL}
    groups={}
    for B in itertools.combinations(POOL,factors):
        gain=sum(gains[p] for p in B)
        # The canonical first-four rule removes residue zero for skipped primes.
        canon=before[B[-1]]-sum(losses[p] for p in B[:-1])
        m=math.prod(B)
        utility=gain+canon-weight*math.log(m)
        groups.setdefault(B[-1],[]).append((utility,B))
    for hi in groups:groups[hi].sort(reverse=True)
    result=[]
    for i in range(max(map(len,groups.values()))):
        for hi in sorted(groups):
            if i<len(groups[hi]):result.append(groups[hi][i][1])
    return result
def write_bans(dest,ex,B):
    K=CORE+(ex,);lines=[]
    for p in POOL:
        if p>=B[-1] or p in B:continue
        rs=[v for v in allowed(p,K) if v!=0]
        lines.append(f'{p} {len(rs)} '+' '.join(map(str,rs))+'\n')
    dest.write_text(''.join(lines))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int)
    ap.add_argument('--begin',type=int,default=0);ap.add_argument('--end',type=int,default=400)
    ap.add_argument('--factors',type=int,choices=range(3,8),default=4)
    ap.add_argument('--branches',type=int,nargs='+',default=[56,120,16])
    a=ap.parse_args();out=ROOT/'runs'/a.tag;out.mkdir(exist_ok=True,parents=True)
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen']
    os.environ['PACK_THROUGH']=str(cfg['pack']);os.environ['SIEVE_BINARY']='wide'
    families={ex:ranked(ex,factors=a.factors) for ex in a.branches}
    for i in range(a.begin,a.end):
        for ex in a.branches:
            B=families[ex][i];qs,rr=shape(ex,B);M=math.prod(qs);r=cr(qs,rr)
            t=(a.lo-r+M-1)//M;c=(a.hi-r)//M-t+1
            base=out/f'{i}-{ex}';loc=base.with_suffix('.profile')
            write_bans(loc,ex,B)
            if not base.with_suffix('.recipe').exists():
                base.with_suffix('.recipe').write_text(json.dumps({'branch':ex,'medium_primes':B,'modulus':M,'r':r,'start':t,'count':c})+'\n')
            if c>0:batchrun(base,[f'{M} {r} {t} {c}\n'],ex,cfg['early'],cfg['late'],14,loc)
    (out/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
