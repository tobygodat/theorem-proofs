"""Exact rational norm factors and small prime factors at the fixed ternary orders."""
from functools import cache
from math import gcd,isqrt,prod
from pathlib import Path
from verify_rays import polys
from verify import prime_table,divisors,v
import json

@cache
def mobius(n):
    out=1;p=2
    while p*p<=n:
        if n%p==0:
            n//=p;out=-out
            if n%p==0:return 0
        p+=1
    return -out if n>1 else out

def character(m,j):
    if m==2:return {1:1,3:-1,5:-1,7:1}.get(j%8,0)
    if m==3:return {1:1,5:-1,7:-1,11:1}.get(j%12,0)
    return character(2,j)*character(3,j)

@cache
def ramanujan(h,n):return sum(d*mobius(h//d) for d in divisors(gcd(h,n)))

def norms(m,h):
    D={2:8,3:12,6:24}[m];N=2*h;phi=ramanujan(h,h)
    U=[(N//(D*d),mobius(d)*character(m,d)) for d in divisors(N//D) if gcd(d,D)==1]
    traces=[0]
    for n in range(1,phi+1):
        if n%2==0:traces.append(m**(n//2)*ramanujan(h,n//2))
        else:traces.append(m**((n+1)//2)*sum(j*c*character(m,n//j) for j,c in U if n%j==0))
    co=[1]
    for i in range(1,phi+1):
        val=-sum(co[i-j]*traces[j] for j in range(1,i+1));assert val%i==0;co.append(val//i)
    fm=abs(sum(co));fp=abs(sum(x*(-1)**i for i,x in enumerate(co)))
    assert fm*fp==polys(m,h) and gcd(fm,fp)==1
    return fm,fp

def build():
    w=3;G=(2268,1440,720,1170);Z=[w**g-1 for g in G];small=[]
    for p in prime_table(10000000):
        if any(z%p==0 for z in Z):small.append(p)
    data=[]
    for h in sorted(set(h for g in G for h in divisors(g))):
        parts=norms(w,h) if h%12==6 else (polys(w,h),)
        for i,n in enumerate(parts):
            known={}
            for p in small:
                if n%p==0:
                    e=v(n,p);n//=p**e;known[p]=e
            data.append(dict(h=h,index=i,known=known,residual=str(n)))
    Path('fixed-parts.json').write_text(json.dumps(data,indent=1))
    with open('factor-input.txt','w') as f:
        for d in data:
            n=int(d['residual'])
            if n>1 and (pow(2,n-1,n)!=1 or isqrt(n)**2==n):f.write(f'{d["h"]} {d["index"]} {n}\n')
    print('order parts',len(data),'primes through 10 million dividing any fixed power',len(small),'unresolved composite pieces',len(Path('factor-input.txt').read_text().splitlines()))

if __name__=='__main__':build()
