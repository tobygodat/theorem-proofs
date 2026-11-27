"""Stream a Cartesian product of ranked roots, excluding already tested rays."""
import argparse
from itertools import product
from math import prod
from design import BASE_CLASSES, EXTRA, K, PRIMES, crt, forced_tau


def roots(p):
    ks = [k for k in range(1, 241) if k not in K+(EXTRA,)]
    floors = {k:forced_tau(k,BASE_CLASSES) for k in ks}
    def cost(r):
        return sum((floors[k]/(k+2))**1.4/(1+k/180) for k in ks if k%p==r)
    bad = {k%p for k in K+(EXTRA,)}
    return sorted(set(range(p))-bad,key=lambda r:(cost(r),r))


def rows(ranks,low,high,exclude):
    base_r,base=crt(BASE_CLASSES)
    primes=PRIMES[:len(ranks)]
    m=base*prod(primes)
    base_term=base_r*(m//base)*pow(m//base,-1,base)%m
    choices=[[r*(m//p)*pow(m//p,-1,p)%m for r in roots(p)[:w]] for p,w in zip(primes,ranks)]
    for choice in product(*choices):
        r=(base_term+sum(choice))%m
        if exclude and r%exclude[0] in exclude[1]:
            continue
        t=max(0,-((r-low)//m))
        length=(high-r)//m+1-t
        if length>0:
            yield m,r,t,length


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ranks',help='comma-separated numbers of residues per wheel prime starting with 17')
    ap.add_argument('low',type=int)
    ap.add_argument('high',type=int)
    ap.add_argument('--exclude',help='rows whose residues modulo their common modulus are omitted')
    a=ap.parse_args()
    ranks=tuple(map(int,a.ranks.split(',')))
    if not (0<len(ranks)<=len(PRIMES)) or any(w<1 for w in ranks):
        ap.error('invalid rank counts')
    exclude=None
    if a.exclude:
        data=[list(map(int,s.split())) for s in open(a.exclude)]
        old=data[0][0]
        if any(row[0]!=old for row in data):
            ap.error('mixed exclusion moduli')
        if crt(BASE_CLASSES)[1]*prod(PRIMES[:len(ranks)])%old:
            ap.error('exclusion modulus does not divide new modulus')
        exclude=old,{r[1] for r in data}
    for row in rows(ranks,a.low,a.high,exclude):
        print(*row)
