"""Compare simultaneous secondary-prime success at 15/36 with a matched uniformly rough point."""
import gzip
import json
import math
import random
from statistics import mean,stdev
from design import ROOT
from lift_design import CORE
from score_real import primes_to,required
from supplement_check import check_form
from trade1536 import rays
import whole
P=tuple(primes_to(37));PS=primes_to(251)
def choose(ex,rs,rng):
    for _ in range(300):
        M,r,p=rng.choice(rs);start=rng.randrange((10**24+M-1)//M,7*10**24//M)
        n0=r+M*start;size=180000;mask=bytearray(size)
        for q in PS:
            if M%q==0:continue
            hs={h%q for h in CORE+(ex,15,36)}
            if 29<=q<=79:hs.add(0)
            for h in hs:
                s=(h-n0)*pow(M,-1,q)%q;mask[s::q]=b'\1'*len(mask[s::q])
        ix=[i for i,v in enumerate(mask) if not v];rng.shuffle(ix)
        if not ix:continue
        for i in ix:
            n=n0+M*i
            if check_form(n,36,P) and check_form(n,15,P+(p,)):return n,n0+M*ix[0],p,len(ix)
    raise RuntimeError('bounded sample exhausted')
def main():
    rng=random.Random(6471536);outcomes=[[],[]];families={e:list(rays(e,False,1,257,2003)) for e in (56,120)}
    with (ROOT/'trade1536-control.jsonl').open('w') as out,gzip.open(ROOT/'trade1536-control-certificates.jsonl.gz','wt') as cert:
        for j in range(30):
            ex=(56,120)[j%2];n,c,p,size=choose(ex,families[ex],rng)
            for i,v in enumerate((n,c)):
                d=whole.make(v);res=whole.replay(d);hs={h for h,t in res['violations_k_and_tau']}-required(v)
                if not i:assert not hs.intersection({15,36})
                outcomes[i].append(len(hs))
                print(json.dumps(dict(pair=j,arm=i,n=v,ex=ex,allocated=p,rough_pool=size,outside14=len(hs),outside16=len(hs-{15,36}))),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            print(j,outcomes[0][-1],outcomes[1][-1],flush=True)
    diff=[b-a for a,b in zip(*outcomes)]
    print('means',*[mean(q) for q in outcomes],'delta',mean(diff),'sd',stdev(diff),'wins/ties/losses',sum(v>0 for v in diff),sum(v==0 for v in diff),sum(v<0 for v in diff),flush=True)
if __name__=='__main__':main()
