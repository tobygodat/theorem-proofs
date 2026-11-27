"""Match the small-adic profile and size while varying the three new CRT residues."""
import gzip
import json
import math
import random
from statistics import mean,stdev
import numpy as np
from design import ROOT
from extended import CORE,HIG,P
from variants import allowed
from extended_hunt import expanded
from score_real import required
import whole

def get_target(ex):
    q=(256,27,25,49,11,13);r=({16:0,56:184,120:248}[ex],0,0,0,0,0)
    m=math.prod(q)
    return m,sum(v*(m//p)*pow(m//p,-1,p) for v,p in zip(r,q))%m
def main():
    rng=random.Random(6474703);tot=[[],[]];dif=[]
    with (ROOT/'extended-control.jsonl').open('w') as out,gzip.open(ROOT/'extended-control-certificates.jsonl.gz','wt') as cert:
        for pair in range(24):
            ex=(16,56,120)[pair%3]
            with np.load(ROOT/'extended'/f'{ex}.npz') as z:
                j=rng.randrange(len(z['base']));r0=int(z['base'][j]);m=int(z['base_modulus'][0])
                selected=int(z['high'][j,rng.randrange(z['high'].shape[1])])
            opts=[allowed(p,CORE+(ex,)) for p in HIG]
            vals=[int(rr[rng.randrange(len(rr))]) for rr in opts]
            uniform=sum(a*(P//p)*pow(P//p,-1,p) for a,p in zip(vals,HIG))%P
            M=m*P;F,rr=get_target(ex);g=math.gcd(M,F);H=F//g
            center=rng.randrange(10**24,5*10**24)
            u=center//(M*H)
            for arm,h in enumerate((selected,uniform)):
                R=expanded(r0,np.array([h],dtype=np.uint32),m)[0]
                assert (rr-R)%g==0
                ii=(rr-R)//g*pow(M//g,-1,H)%H
                n=R+M*(u*H+ii)
                assert n%F==rr
                d=whole.make(n);v=whole.replay(d)
                fail={k for k,t in v['violations_k_and_tau']};outside=len(fail-required(n));tot[arm].append(outside)
                print(json.dumps(dict(pair=pair,arm=('selected','uniform')[arm],n=n,branch=ex,base_class=j,high_residue=h,
                       outside14=outside,violations=len(fail),excess=v['max_tau_minus_k_among_violations'])),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            dif.append(tot[1][-1]-tot[0][-1])
            print(pair,*[a[-1] for a in tot],round(mean(dif),2),flush=True)
    print('means',*(mean(s) for s in tot),'mean improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(v>0 for v in dif),sum(v==0 for v in dif),sum(v<0 for v in dif),flush=True)
if __name__=='__main__':main()
