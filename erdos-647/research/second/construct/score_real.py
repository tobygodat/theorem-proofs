"""Rank screened integers with exact small prime powers and a cofactor likelihood."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import sys
import numpy as np
from design import K,ROOT,rough_model
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
from certify import primes_to
import whole

Y=4001
PS=primes_to(Y)
DIST,RES=rough_model()
def required(n):
    extra=16 if n%16==0 else n%128
    assert extra in (16,56,120)
    return (set(K)-{16})|{extra}

def assess(n,window=1536):
    KS=required(n)
    cof=list(range(n,n-window-1,-1))
    have=[1]*(window+1)
    for p in PS:
        for k in range(n%p or p,window+1,p):
            x=cof[k];e=0
            while x%p==0:
                x//=p;e+=1
            cof[k]=x;have[k]*=1+e
    predicted,certain,first=0.,0,None
    for k in range(1,window+1):
        if k in KS: continue
        x,t=cof[k],have[k]
        hprime=(k+2)//t
        if x==1:
            risk=float(hprime<1)
        elif hprime<2:
            risk=1.
        else:
            qmax=0;v=x
            while v>=Y+1: v//=Y+1;qmax+=1
            if (1<<qmax)<=hprime: continue
            if pow(2,x-1,x)==1: continue
            if math.isqrt(x)**2==x:
                risk=.5
            elif hprime<4:
                risk=1.
            elif qmax<=2:
                continue
            else:
                j=hprime.bit_length()-1
                ix=round(math.log(x, Y)*RES)
                probprime=DIST[1,ix]
                risk=max(0.,min(1.,(1.-DIST[j,ix])/(1.-probprime)))
        predicted+=risk
        if risk==1.:
            certain+=1
            if first is None: first=k
    return predicted,certain,first


def certify(n):
    path=ROOT/'evidence'/f'{n}.json'
    result=path.with_suffix('.result')
    if not result.exists():
        d=whole.make(n);r=whole.replay(d)
        path.write_text(json.dumps(d,separators=(',',':'))+'\n')
        result.write_text(json.dumps(r)+'\n')
    return json.loads(result.read_text())


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--top',type=int,default=8)
    p.add_argument('--min',type=int,default=13)
    args=p.parse_args()
    cases={}
    for f in (ROOT/'runs').glob('*/*.hits'):
        for line in f.read_text().splitlines():
            n,mask=map(int,line.split())
            cases[n]=mask
    cache=ROOT/'score-cache.jsonl'
    history={}
    if cache.exists():
        history={d['n']:d for d in map(json.loads,cache.read_text().splitlines())}
    with cache.open('a') as stream:
        for n,mask in cases.items():
            if n not in history:
                pred,floor,first=assess(n)
                d={'n':n,'mask':mask,'primes':mask.bit_count(),'nonK_est':pred,'nonK_floor':floor,'first_floor':first}
                print(json.dumps(d),file=stream,flush=True);history[n]=d
    selected={n for n in cases if cases[n].bit_count()>=args.min}
    for q in (12,13):
        bucket=sorted((v for n,v in history.items() if n in cases and v['primes']==q),key=lambda v:(v['nonK_est'],v['n']))
        selected.update(v['n'] for v in bucket[:args.top])
    for n in sorted(selected):
        d=certify(n)
        ks={k for k,t in d['violations_k_and_tau']}
        KS=required(n)
        count=14-len(KS&ks)
        assert count==cases[n].bit_count()
        print(n,count,len(ks-KS),len(ks),d['max_tau_minus_k_among_violations'],flush=True)
        if len(ks)==0: raise SystemExit(f'VERIFIED WITNESS {n}')
if __name__=='__main__': main()
