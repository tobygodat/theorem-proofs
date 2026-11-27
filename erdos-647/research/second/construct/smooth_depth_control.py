"""Compare three, five and seven aligned medium primes at common CRT modulus and magnitude."""
import gzip
import json
import math
import random
from statistics import mean, stdev
from averaged import cr
from design import ROOT
from smooth_subsets import CORE,POOL,START
from variants import allowed
from score_real import required
import whole

def main():
    rng=random.Random(647357);sample={h:[] for h in (3,5,7)}
    with (ROOT/'smooth-depth-control.jsonl').open('w') as out,gzip.open(ROOT/'smooth-depth-control-certificates.jsonl.gz','wt') as cert:
        for i in range(36):
            ex=(16,56,120)[i%3]
            # Randomize which two primes are newly aligned at each step.
            B=tuple(rng.sample([p for p in POOL if p<=83],7))
            qs=(256,27,25,49,11,13)+START+B
            small=({16:0,56:184,120:248}[ex],)+(0,)*8
            M=math.prod(qs);j=rng.randrange((2*10**26+M-1)//M,8*10**26//M)
            nonzero=tuple(rng.choice([int(v) for v in allowed(p,CORE+(ex,)) if v]) for p in B)
            for h in sample:
                n=M*j+cr(qs,small+(0,)*h+nonzero[h:])
                d=whole.make(n);res=whole.replay(d)
                count=len({k for k,_ in res['violations_k_and_tau']}-required(n));sample[h].append(count)
                print(json.dumps(dict(triple=i,aligned=h,subset=B,n=n,branch=ex,outside14=count,violations=res['count_of_violations'])),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            print(i,*[v[-1] for v in sample.values()],flush=True)
    print('means',{h:mean(vals) for h,vals in sample.items()},flush=True)
    for a,b in ((3,5),(5,7),(3,7)):
        dif=[x-y for x,y in zip(sample[a],sample[b])]
        print(a,b,mean(dif),stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
