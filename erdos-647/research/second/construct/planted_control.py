"""Match prime planted cofactors to uniform rough-cofactor controls in the same local progression."""
from collections import defaultdict
import gzip
import itertools
import json
import math
import random
from statistics import mean
from design import ROOT
from lift_design import CORE
from planted_hunt import allocations
from score_real import required,primes_to
from supplement_check import check_form
import whole
P=tuple(primes_to(37));PS=primes_to(251)
def draw(ex,heads,rng,rows):
    for attempt in range(200):
        M,r,factors=rng.choice(rows)
        t=rng.randrange((2*10**24+M-1)//M,3*10**24//M);base=r+M*t
        size=150000;mask=bytearray(size);K=CORE+(ex,)
        for p in PS:
            if not M%p:continue
            inv=pow(M,-1,p);roots={v%p for v in K+heads}
            if 29<=p<=79:roots.add(0)
            for v in roots:
                a=(v-base)*inv%p;mask[a::p]=b'\1'*len(mask[a::p])
        rough=[j for j,b in enumerate(mask) if not b]
        rng.shuffle(rough)
        if not rough:continue
        control=base+M*rough[0]
        for j in rough:
            n=base+M*j
            if all(check_form(n,h,P+(p,)) for h,p in zip(heads,factors)):
                return n,control,factors,len(rough),M
    raise RuntimeError('no certified planted sample in bounded blocks')

def main():
    rng=random.Random(647071113);data=defaultdict(dict);obs=[];cache={}
    with (ROOT/'planted-control.jsonl').open('w') as out,gzip.open(ROOT/'planted-control-certificates.jsonl.gz','wt') as cert:
        for i in range(36):
            ex=(16,56,120)[i%3];heads=((7,),(7,11),(7,11,13))[(i//3)%3]
            if (ex,heads) not in cache:cache[ex,heads]=list(allocations(ex,heads,1,97))
            n,baseline,ps,num,M=draw(ex,heads,rng,cache[ex,heads]);pair=[]
            for label,v in (('prime',n),('uniform',baseline)):
                d=whole.make(v);res=whole.replay(d);bad={k for k,t in res['violations_k_and_tau']}-required(v)
                if label=='prime':assert not bad.intersection(heads)
                pair.append((len(bad),len(bad-set(heads))))
                print(json.dumps(dict(i=i,ex=ex,heads=heads,allocated=ps,rough_pool=num,M=M,arm=label,n=v,other14=len(bad),other_all_heads=len(bad-set(heads)))),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            obs.append((len(heads),pair));print(i,heads,pair,flush=True)
    for h in (1,2,3):
        sub=[row for c,row in obs if c==h]
        print(h,'after14',*[mean(s[j][0] for s in sub) for j in (0,1)],'after all heads',*[mean(s[j][1] for s in sub) for j in (0,1)],flush=True)
if __name__=='__main__':main()
