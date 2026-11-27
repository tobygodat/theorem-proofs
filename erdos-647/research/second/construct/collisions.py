"""Certify lower bounds on violations from collisions at small primes outside a CRT modulus."""
import argparse
import json
import math
from pathlib import Path
from statistics import mean,median
import sys
import numpy as np
from design import ROOT
from prepare import MODULUS,SMALL,WHEEL
from lift_design import CORE
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
from certify import primes_to
P0=(2,3,5,7,11,13)+WHEEL
Q0=SMALL+WHEEL
def analyze(n,window,bounds=(127,251,503,1009,4001)):
    extra=16 if n%16==0 else n%128
    K=set(CORE+(extra,))
    certsets={y:set() for y in bounds}
    primes=[p for p in primes_to(max(bounds)) if MODULUS%p]
    # For each k, keep the first few distinct primes at which the shifted integer vanishes.
    factors=[[] for _ in range(window+1)]
    for p in primes:
        for k in range(n%p or p,window+1,p): factors[k].append(p)
    for k in range(1,window+1):
        if k in K:continue
        d=math.gcd(n-k,MODULUS);dt=1
        for p,q in zip(P0,Q0):
            v=math.gcd(n-k,q);e=0
            while v%p==0:v//=p;e+=1
            dt*=e+1
        for j,p in enumerate(factors[k],1):
            if (dt<<(j+1))<=k+2:continue
            # p is the last of j distinct, independently located factors.
            # A passing cofactor supported on these j primes can have at
            # most one squared prime; its exact upper bound is p*product.
            upper=d*d*p*math.prod(factors[k][:j])
            if upper<n-k:
                for b in bounds:
                    if b>=p:certsets[b].add(k)
                break
            # A further certified distinct prime certifies at least 2^(j+1)
            # divisors directly even if the sharp-size inequality failed.
            if (dt<<j)>k+2:
                for b in bounds:
                    if b>=p:certsets[b].add(k)
                break
    return certsets
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--window',type=int,default=512)
    args=ap.parse_args(); bounds=(127,251,503,1009,4001)
    examples={}
    for f in (ROOT/'runs').glob('*/fourteen-*.result'):
        d=json.loads(f.read_text());examples[d['n']]=('fourteen',d)
    for f in (ROOT/'evidence').glob('*.result'):
        d=json.loads(f.read_text())
        if d['n'] not in examples:examples[d['n']]=('twelve-or-thirteen',d)
    rows=[]
    for n,(group,d) in sorted(examples.items()):
        cert=analyze(n,args.window,bounds)
        failures={k for k,_ in d['violations_k_and_tau']}
        assert all(s<=failures for s in cert.values()),(n,cert,failures)
        K=set(CORE+(16 if n%16==0 else n%128,))
        row={'n':n,'group':group,'actual_outside14':len(failures-K),'lower_bounds':{b:len(v) for b,v in cert.items()}}
        rows.append(row)
        if group=='fourteen':print(n,row['actual_outside14'],*[len(cert[b]) for b in bounds],flush=True)
    (ROOT/'collision-controls.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
    for b in bounds:
        ref=sorted(rows,key=lambda r:r['lower_bounds'][b])
        print(b,len(ref),round(mean(r['actual_outside14'] for r in ref),2),round(mean(r['actual_outside14'] for r in ref[:len(ref)//4]),2),round(mean(r['actual_outside14'] for r in ref[-len(ref)//4:]),2),flush=True)
if __name__=='__main__':main()
