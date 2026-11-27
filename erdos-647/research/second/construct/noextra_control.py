"""Compare classes with no further compelled rough cofactor to matched high-scoring classes."""
import gzip
import json
import math
import random
from statistics import mean,stdev
import numpy as np
from design import ROOT
from prepare import MODULUS,SMALL,filename,shortlist
from score_real import required
import whole
def main():
    rng=random.Random(6471467);order=shortlist();maps={ex:{r:i for i,(s,r) in enumerate(rows)} for ex,rows in order.items()}
    tot=[[],[]];dif=[];q=math.prod(SMALL)
    with (ROOT/'noextra-control.jsonl').open('w') as out,gzip.open(ROOT/'noextra-control-certificates.jsonl.gz','wt') as cert:
        for i in range(36):
            ex=(16,56,120)[i%3]
            with np.load(ROOT/'variants'/f'{ex}-62.npz') as z:a=z['residues'];r1=int(a[rng.randrange(len(a))])
            core=tuple(r1%m for m in SMALL[:4]);idx=maps[ex][core]
            with np.load(filename(ex,idx)) as z:a=z['residues'];r2=int(a[rng.randrange(len(a))])
            assert (r1-r2)%q==0
            t=rng.randrange(10**23//MODULUS,10**24//MODULUS)
            step=(r1-r2)//q*pow(MODULUS//q,-1,60)%60
            ns=(MODULUS*t+r1,MODULUS*(t+step)+r2)
            assert (ns[0]-ns[1])%(q*60)==0
            for j,n in enumerate(ns):
                d=whole.make(n);res=whole.replay(d);outk=len({k for k,tau in res['violations_k_and_tau']}-required(n));tot[j].append(outk)
                print(json.dumps(dict(pair=i,arm=('zero_extra','ranked_control')[j],n=n,branch=ex,outside14=outk,violations=res['count_of_violations'])),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            dif.append(tot[1][-1]-tot[0][-1]);print(i,*[a[-1] for a in tot],round(mean(dif),2),flush=True)
    print('means',*(mean(v) for v in tot),'improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
