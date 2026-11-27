"""Hold all six wheel residues and the multiplier fixed while changing small-adic lifts."""
import gzip
import json
import math
import random
from statistics import mean,stdev
import numpy as np
from averaged import cr
from design import ROOT
from lift_design import Q
from score_real import required
import whole

def main():
    rng=random.Random(6476300)
    allrows=[json.loads(l) for l in (ROOT/'lifts.jsonl').read_text().splitlines()]
    bank={}
    for ex in (16,56,120):
        rows=sorted((v for v in allrows if v[2]==ex),key=lambda v:(v[0],v[3]))
        with np.load(ROOT/'variants'/f'{ex}-61.npz') as z:
            m=int(z['modulus'][0]);rr=z['residues']
        d=list(map(int,(ROOT/'adic'/f'61-{ex}.txt').read_text().split()))
        q,s,ratio,num=d[:4];pref=d[4:]
        good=[(cr(Q+(11,13),tuple(v[-1])+(0,0))-s)//q%ratio for v in rows]
        assert pref==sorted(good[:num])
        bank[ex]=(m,rr,q,s,ratio,pref,good)
    outval=[[],[]];dif=[]
    with (ROOT/'adic-control.jsonl').open('w') as out,gzip.open(ROOT/'adic-control-certificates.jsonl.gz','wt') as cert:
        for pair in range(48):
            ex=(16,56,120)[pair%3];m,rr,q,s,ratio,pref,good=bank[ex]
            r=int(rr[rng.randrange(len(rr))]);w=m//q;a=(r-s)//q;M=ratio*m
            t=rng.randrange((10**22+10**18+M-1)//M,6*10**22//M)
            for arm,choices in enumerate((pref,good)):
                z=rng.choice(choices);idx=(z-a)*pow(w,-1,ratio)%ratio;n=m*idx+r+M*t
                d=whole.make(n);v=whole.replay(d);fail={k for k,_ in v['violations_k_and_tau']};late=len(fail-required(n))
                outval[arm].append(late)
                print(json.dumps(dict(pair=pair,arm=('ranked','uniform')[arm],n=n,branch=ex,lift=z,outside14=late,violations=len(fail))),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            dif.append(outval[1][-1]-outval[0][-1])
            print(pair,*[s[-1] for s in outval],round(mean(dif),2),flush=True)
    print('means',*(mean(v) for v in outval),'mean improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(v>0 for v in dif),sum(v==0 for v in dif),sum(v<0 for v in dif),flush=True)
if __name__=='__main__':main()
