"""Verify all 55,440-period leaf certificates using the exact simultaneous modulus."""
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path
from collections import Counter
import sys

ROOT=Path(__file__).resolve().parent

def prime_table(bound):
    sieve=bytearray([1])*(bound+1)
    sieve[:2]=b'\x00\x00'
    for p in range(2,isqrt(bound)+1):
        if sieve[p]: sieve[p*p::p]=bytes((bound-p*p)//p+1)
    return [i for i in range(2,bound+1) if sieve[i]]

@cache
def divisors(d):
    return sorted(set(f for j in range(1,isqrt(d)+1) if not d%j for f in (j,d//j)))

def v(n,p):
    e=0
    while n%p==0: n//=p; e+=1
    return e

def split(d,m):
    if m==1: return len(divisors(2*d))-len(divisors(d))
    modulus, residue={2:(8,4),3:(12,6),6:(24,12)}[m]
    return sum(h%modulus==residue for h in divisors(d))

def main():
    period=55440
    G=gcd((1<<period)-1,3**period-1)
    rest=G; factors=[]
    for p in prime_table(400000):
        if rest%p==0:
            while rest%p==0: rest//=p
            factors.append(p)
    assert rest==1 and len(factors)==55 and max(factors)==332641
    def tau(n):
        out=1
        for p in (2,3,*factors):
            e=v(n,p); n//=p**e; out*=e+1
        assert n==1
        return out
    def points(filename): return {tuple(map(int,line.split())) for line in (ROOT/filename).read_text().splitlines()}
    inputs=points('cells.txt'); live=points('aurif.live'); seen=set(); kinds=Counter(); gain=Counter(); example=None
    for line in (ROOT/'aurif.leaves').read_text().splitlines():
        ar,br,kind,*fields=line.split(); a,b=int(ar),int(br); A,B=a+3,b+2
        assert (a,b) in inputs and (a,b) not in seen|live
        seen.add((a,b)); minA=A+(period if a<9 else 0); minB=B+(period if b<6 else 0)
        if kind=='O':
            k,=map(int,fields); M=5005*G
            odd=gcd(5005*pow(2,A,M)*pow(3,B,M)-k,M)
            D=odd*(2**min(minA,v(k,2)))*(3**min(minB,v(k,3)))
            assert D*D+k<1<<1000000 and 2*tau(D)>k+2
        else:
            r,s,d=map(int,fields); assert period%d==(A-r)%d==(B-s)%d==0 and r<=minA and s<=minB
            k=5005*2**r*3**s
            D=gcd(pow(2,A-r,G)*pow(3,B-s,G)-1,G); q=k*D*D
            t=len(divisors(d)); mset=(1,2,3,6) if period//d%2 else (2**(((A-r)//d)%2)*3**(((B-s)//d)%2),)
            extra=0
            if kind=='A':
                extra=min(split(d,m) for m in mset); threshold=16*(q+1)**2
            else:
                assert kind=='C'; threshold=2*q+1
            assert 1000000-max(r,s)>=d*threshold.bit_length()
            assert tau(k*D) << (t+extra)>k+2
            if (tau(k*D)<<t)<=k+2:
                gain[kind]+=1
                if kind=='A' and d%12==0 and extra and (example is None or k<example[0]):
                    example=k,(a,b),r,s,d,D,t,extra,tau(k*D),mset
        kinds[kind]+=1
    assert len(inputs)==4362 and seen|live==inputs
    print('complete simultaneous modulus',G,'primes',len(factors),'largest',max(factors))
    print('verified leaves',dict(kinds),'live',len(live),'leaves using extra factors at their displayed degree',dict(gain))
    print('example',example)

if __name__=='__main__': main()
