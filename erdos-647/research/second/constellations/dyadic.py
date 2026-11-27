"""Prove an unbounded exclusion on rays n=c*2^a by periodic covering."""
import argparse
from collections import Counter
import gzip
from math import isqrt
import json
from transfer import K

def primes(limit):
    return [p for p in range(17,limit+1) if all(p%d for d in range(2,isqrt(p)+1))]


def tables(period,bound):
    full=(1<<period)-1
    rows=[]
    # Starting with 31 exposes the two full doubling cosets immediately.
    for p in [31]+[p for p in primes(bound) if p!=31]:
        if p>bound or pow(2,period,p)!=1:continue
        inv=pow(2,-1,p)
        walk=1
        b=[0]*p
        for j in range(period):
            flag=1<<j
            for k in K+(16,):
                b[k*walk%p]|=flag
            walk=walk*inv%p
            if walk==1:break
        d=j+1
        assert period%d==0
        repeats=full//((1<<d)-1)
        rows.append((p,[full^(word*repeats) for word in b]))
    return full,rows


def small_exponent_excluded(c):
    # Powers 0,1,2 cannot give 8 | n. At a=3 an invalid early valuation
    # or one Fermat witness suffices. There is no assumption that c is prime.
    n=8*c
    if n%64!=56:return True
    for k in K+((56 if n%128==56 else 120),):
        x=n-k;st=1
        for p in (2,3,5,7,11,13):
            e=0
            while x%p==0:x//=p;e+=1
            st*=e+1
        if 2*st>k+2 or x<2 or pow(2,x-1,x)!=1:return True
    return False


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('columns')
    ap.add_argument('--period',type=int,default=2520)
    ap.add_argument('--bound',type=int,default=1999)
    ap.add_argument('--sample',type=int)
    ap.add_argument('--survivors')
    a=ap.parse_args()
    full,rows=tables(a.period,a.bound)
    histogram=Counter();hit=Counter();entire=0;count=0;examples=[];max_live=0
    fsave=gzip.open(a.survivors,'wt') if a.survivors else None
    try:
        with gzip.open(a.columns,'rt') as f:
            for line in f:
                c=int(line.split()[0]);count+=1
                assert c%45045==0 and c%2 and c>245760*a.bound+120
                live=full
                for p,table in rows:
                    live&=table[c%p]
                    if not live:
                        hit[p]+=1
                        if len(examples)<3:examples.append([c,p])
                        break
                s=live.bit_count();max_live=max(max_live,s)
                histogram[s]+=1
                if not live and small_exponent_excluded(c):entire+=1
                if live and fsave:fsave.write(f'{c} {live:x}\n')
                if a.sample and count>=a.sample:break
    finally:
        if fsave:fsave.close()
    print(json.dumps({'odd_parts':count,'period':a.period,'prime_bound':a.bound,
                      'period_primes':[p for p,t in rows],'unbounded_a_ge_4_exclusions':histogram[0],
                      'entire_ray_exclusions':entire,'surviving_rays':count-histogram[0],
                      'median_or_fewer_residues':next(v for v in sorted(histogram) if
                            sum(ct for k,ct in histogram.items() if k<=v)*2>=count),
                      'total_surviving_exponent_residues':sum(k*v for k,v in histogram.items()),
                      'max_surviving_residues':max_live,
                      'last_needed_prime':dict(hit),'examples':examples},indent=2))

if __name__=='__main__':main()
