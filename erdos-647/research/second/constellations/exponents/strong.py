"""Count fixed primitive orders and independent fresh orders on any power ray."""
from functools import cache
from math import gcd,prod,isqrt
from rays import PRIMES,order_table,order_parts,divisors,v

@cache
def totient(n):
    y=n
    for p in PRIMES:
        if p>n//p:break
        if n%p==0:
            y-=y//p
            while n%p==0:n//=p
    if n>1:y-=y//n
    return y

@cache
def valuation(w,g,p):
    m=p;e=0
    while pow(w,g,m)==1:e+=1;m*=p
    return e

@cache
def fixed_orders(w,g):
    known={};extras=1
    for h in divisors(g):
        at=order_table(w).get(h,())
        for p in at:known[p]=valuation(w,g,p)
        if h<=700:
            extras*=order_parts(w,h)[1];continue
        product=prod(p**valuation(w,h,p) for p in at)
        # h bounds its possible single imprimitive prime. The primitive part must
        # exceed the product of all trial factors if the degree bound beats it.
        if totient(h)-2>=(h*product).bit_length():extras*=2
    return known,extras

@cache
def score(m,w,g,j):
    known,extras=fixed_orders(w,g)
    f=dict(known)
    for p in (2,3,5,7,11,13): f[p]=f.get(p,0)+v(m,p)+j*v(w,p)
    return extras*prod(e+1 for e in f.values())

def switch(m,w,t,r,cutoff=900000):
    emin=r+t*max(0,(cutoff-r+t-1)//t)
    for j in range(128):
        g=gcd(t,r-j); k=m*w**j
        fixed=score(m,w,g,j)
        if fixed>k+2:return j,g,0
        for d in divisors(g):
            if d*max(g,12)>=emin-j:break
            if fixed<<len(divisors(d))>k+2:return j,g,d
    return None
