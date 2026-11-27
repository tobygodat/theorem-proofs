"""Match a candidate on a fixed subset at all four medium-prime coordinates."""
import gzip
import json
import math
import random
from statistics import mean,stdev
from averaged import cr
from design import ROOT
from smooth_subsets import CORE,POOL,START,ranked
from variants import allowed
from score_real import required
import whole

def main():
    rng=random.Random(6471274);families={e:ranked(e)[:1000] for e in (16,56,120)}
    dif=[];tot=[[],[]]
    with (ROOT/'smooth-control.jsonl').open('w') as out,gzip.open(ROOT/'smooth-control-certificates.jsonl.gz','wt') as cert:
        for i in range(30):
            ex=(16,56,120)[i%3];B=rng.choice(families[ex])
            # Both arms share the exact small-prime configuration of the
            # compulsory cofactors as well as their three aligned wheel primes.
            qs=(256,27,25,49,11,13)+START+tuple(B)
            rsmall=({16:0,56:184,120:248}[ex],)+(0,)*8
            M=math.prod(qs);j=rng.randrange((10**24+M-1)//M,2*10**25//M)
            refs=tuple(rng.choice(tuple(int(v) for v in allowed(p,CORE+(ex,)) if v)) for p in B)
            for arm,ww in enumerate(((0,0,0,0),refs)):
                n=M*j+cr(qs,rsmall+ww)
                d=whole.make(n);res=whole.replay(d);outside=len({k for k,_ in res['violations_k_and_tau']}-required(n));tot[arm].append(outside)
                print(json.dumps(dict(pair=i,arm=('aligned','nonzero')[arm],subset=B,n=n,branch=ex,outside14=outside,violations=res['count_of_violations'])),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            dif.append(tot[1][-1]-tot[0][-1])
            print(i,*[a[-1] for a in tot],round(mean(dif),2),flush=True)
    print('means',*(mean(v) for v in tot),'improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
