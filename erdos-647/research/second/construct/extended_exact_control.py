"""Compare a zero-extra three-prime extension with a uniformly chosen primary-root-admissible extension."""
import gzip
import json
import math
import random
from statistics import mean,stdev
import numpy as np
from design import ROOT
from extended_exact_check import grid
from extended_exact_hunt import project
from extra_wheel import P,HIGH,MODULUS
from lift_design import CORE
from score_real import required
import whole

def main():
    rng=random.Random(647172847);values=[[],[]];pr={}
    for ex in (16,56,120):
        K=CORE+(ex,)
        pr[ex]=sorted(set(v for v in range(HIGH) if all(v%p not in {k%p for k in K} for p in P)))
    inv=pow(MODULUS,-1,HIGH);M=MODULUS*HIGH
    with (ROOT/'extended-exact-control.jsonl').open('w') as out,gzip.open(ROOT/'extended-exact-control-certificates.jsonl.gz','wt') as cert:
        for i in range(36):
            ex=(16,56,120)[i%3]
            with np.load(grid(ex,3)) as g:
                j=rng.randrange(len(g['base']));r=int(g['base'][j]);s,e=map(int,g['offset'][j:j+2]);sel=int(g['high'][rng.randrange(s,e)])
            c=rng.randrange((10**27+M-1)//M,9*10**27//M)
            for group,code in enumerate((sel,rng.choice(pr[ex]))):
                n=M*c+project(r,code,MODULUS,HIGH,inv);d=whole.make(n);v=whole.replay(d)
                out14=len({k for k,_ in v['violations_k_and_tau']}-required(n));values[group].append(out14)
                print(json.dumps(dict(pair=i,branch=ex,arm=group,n=n,code=code,base=r,outside14=out14,violations=v['count_of_violations'])),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            print(i,values[0][-1],values[1][-1],flush=True)
    dif=[x-y for x,y in zip(values[1],values[0])]
    print('means',*[mean(v) for v in values],'improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(v>0 for v in dif),sum(v==0 for v in dif),sum(v<0 for v in dif),flush=True)
if __name__=='__main__':main()
