"""Verify deep cyclotomic certificates and cover their finite threshold exceptions."""
from math import gcd,prod
from pathlib import Path
from hashlib import sha256
from collections import Counter
from verify import split,divisors,v,prime_table
from complete import T,G,kt

ROOT=Path(__file__).resolve().parent
P=prime_table(200000);K=(1,2,3,4,5,6,8,9,10,12,16,18,20,24)

def point(a,b):
    for p in P:
        if p<17:continue
        n=5005*pow(2,a+3,p)*pow(3,b+2,p)%p
        for k in K:
            if k%p==n:
                D=k*p;assert (2*prod(1+v(D,q) for q in (2,3,5,p)))>k+2
                return k,D
    ds=[1]*401;ts=[1]*401
    for p in P:
        q=p
        while q*p<2000000:q*=p
        n=5005*pow(2,a+3,q)*pow(3,b+2,q)%q
        for k in range(n%p or p,401,p):
            e=v((n-k)%q or q,p);ds[k]*=p**e;ts[k]*=e+1
            if 2*ts[k]>k+2:
                assert (ds[k]**2+k).bit_length()<1000000
                return k,ds[k]
    raise ValueError((a,b))

def main():
    total=0;digest=sha256();nleaf=Counter();big=0
    for line in (ROOT/'complete.leaves').read_text().splitlines():
        a,b,limit,r,s,d,use=map(int,line.split());A=a+3;B=b+2
        assert min(A-r,B-s)>=0 and (A-r)%d==(B-s)%d==T%d==0
        D=gcd(pow(2,A-r,G)*pow(3,B-s,G)-1,G);k=5005*2**r*3**s
        kernels=(1,2,3,6) if T//d%2 else (2**(((A-r)//d)%2)*3**(((B-s)//d)%2),)
        extra=min(split(d,m) for m in kernels) if use else 0
        assert (kt(D)*(r+1)*(s+1)<<(len(divisors(d))+extra))>k+2
        q=k*D*D;threshold=16*(q+1)**2 if use else 2*q+1
        assert limit>=threshold.bit_length()*d+max(r,s)
        for x in range(a,limit+1,T):
            for y in range(b,limit+1,T):
                if max(x,y)<=1000000:continue
                h,E=point(x,y);assert (5005*pow(2,x+3,E)*pow(3,y+2,E)-h)%E==0
                digest.update(f'{x} {y} {h} {E}\n'.encode());total+=1;big=max(big,h)
        nleaf[use]+=1
    print('verified additional classes',dict(nleaf),'finite points',total,'largest finite shift',big,'sha256',digest.hexdigest())

if __name__=='__main__':main()
