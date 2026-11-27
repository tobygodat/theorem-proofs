"""Both selected 7-adic lifts, every protected wheel residue, no beam pruning."""
import argparse
from itertools import product
from math import prod
from design import BASE_CLASSES, K, EXTRA, crt


def rows(low,high,r7,r5=70):
    # Both 5-adic lifts give the same fourteen denominators.
    base=tuple((r5,125) if m==125 else (r7,49) if m==7 else (r,m) for r,m in BASE_CLASSES)
    r0,m0=crt(base)
    primes=(17,19,23,29,31)
    m=m0*prod(primes)
    term0=r0*(m//m0)*pow(m//m0,-1,m0)%m
    roots=[set(k%p for k in K+(EXTRA,)) for p in primes]
    parts=[[r*(m//p)*pow(m//p,-1,p)%m for r in range(p) if r not in bad]
           for p,bad in zip(primes,roots)]
    for ts in product(*parts):
        r=(term0+sum(ts))%m
        t=max(0,-((r-low)//m))
        count=(high-r)//m-t+1
        if count>0:
            yield m,r,t,count


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('low',type=int)
    ap.add_argument('high',type=int)
    ap.add_argument('r7',type=int,choices=(0,35))
    ap.add_argument('--r5',type=int,choices=(70,95),default=70)
    a=ap.parse_args()
    for row in rows(a.low,a.high,a.r7,a.r5):
        print(*row)
