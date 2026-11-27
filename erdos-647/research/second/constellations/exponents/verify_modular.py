"""Independent direct residue checks for empty modular cells and bounded centers."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd,prod
from pathlib import Path
from verify import prime_table,divisors,split,v
from complete import T,G,kt

ROOT=Path(__file__).resolve().parent
PS=prime_table(200000)
ST=(3,2,13,5,2,3)

@cache
def known_tau(k,D):
    return prod(v(k*D,p)+1 for p in (2,3,*(x for x in prime_table_cached() if G%x==0)))

@cache
def prime_table_cached():return tuple(p for p in prime_table(400000) if G%p==0)

def verify_shifts(a,b,ks):
    A,B=a+3,b+2;minA=A+(T if a<9 else 0);minB=B+(T if b<6 else 0);N=5005*pow(2,A,5005*G)*pow(3,B,5005*G)%(5005*G)
    for k in ks:
        if k<=4000:
            D=gcd(N-k,5005*G)*2**min(v(k,2),minA)*3**min(v(k,3),minB)
            assert 4*known_tau(1,D)>k+2 and (200000*D)**2+k<1<<1000000
            continue
        r,s=v(k,2),v(k,3);assert k==5005*2**r*3**s and r<=minA and s<=minB
        D=gcd(pow(2,A-r,G)*pow(3,B-s,G)-1,G);count=kt(D)*(r+1)*(s+1)
        works=False
        for d in divisors(gcd(gcd(A-r,B-s),T)):
            ms=(1,2,3,6) if (T//d)%2 else (2**(((A-r)//d)%2)*3**(((B-s)//d)%2),)
            for use in (False,True):
                extra=min(split(d,m) for m in ms) if use else 0
                q=k*(D*200000)**2; th=16*(q+1)**2 if use else 2*q+1
                if count<<(1+len(divisors(d))+extra)>k+2 and th.bit_length()*d+max(r,s)<=1000000:works=True
        assert works,(a,b,k)

@cache
def stage_primes():
    out=[[] for q in ST];M=prod(ST)
    for p in PS:
        if p<17 or G%p==0:continue
        u,v0=pow(2,T,p),pow(3,T,p)
        if pow(u,M,p)!=1 or pow(v0,M,p)!=1:continue
        t=1
        for i,q in enumerate(ST):
            t*=q
            if pow(u,t,p)==pow(v0,t,p)==1:
                out[i].append((p,u,v0));break
    return out

def empty(a,b,ks,depth):
    alive=[(0,0)];t=1
    for q,pr in zip(ST[:depth],stage_primes()):
        L=t*q;pairs=[(i+t*x,j+t*y) for i,j in alive for x in range(q) for y in range(q)]
        for p,u,w in pr:
            target={k%p for k in ks};n=5005*pow(2,a+3,p)*pow(3,b+2,p)%p
            pairs=[(i,j) for i,j in pairs if n*pow(u,i,p)*pow(w,j,p)%p not in target]
            if not pairs:break
        alive=pairs;t=L
        if not alive:return True
    return False

def bounded(ks_by):
    cells=[tuple(map(int,l.split())) for l in (ROOT/'aurif.live').read_text().splitlines()]
    allowed=[(x,y) for x in range(-3,4) for y in range(-3,4) if min(x,y)<0]
    old=(16,9,5,7,11)
    candidates=[]
    for a,b in cells:
        options=[[(x,y) for x,y in allowed if (x-a-3)%q==(y-b-2)%q==0] for q in old]
        if all(options):candidates.append((a,b,options))
    states=0
    for a,b,options in candidates:
        ks=ks_by[(a,b)];verify_shifts(a,b,ks)
        # Full 2- and 3-primary parts, with other exponent components at the old period.
        for l2,l3 in product(options[0],options[1]):
            fail=False
            for p in PS:
                if p<17 or G%p==0:continue
                m=p-1;h=1
                for q in (2,3):
                    u=q**v(m,q);m//=u;h*=u
                if T%m:continue
                pair=[]
                for idx,e0 in enumerate((a+3,b+2)):
                    e=e0
                    for q,state in ((2,l2),(3,l3)):
                        qq=q**v(p-1,q)
                        if qq>1:
                            rest=(p-1)//qq
                            e+=(state[idx]-e0)*rest*pow(rest,-1,qq)
                    pair.append(e%(p-1))
                n=5005*pow(2,pair[0],p)*pow(3,pair[1],p)%p
                if any(k%p==n for k in ks):fail=True;break
            assert fail,(a,b,l2,l3);states+=1
    return len(candidates),states

def main():
    ks_by={}
    for line in (ROOT/'vulnerable.txt').read_text().splitlines():
        a,b,*ks=map(int,line.split());ks_by[(a,b)]=ks
    closed={}
    for line in (ROOT/'modular.tsv').read_text().splitlines():
        a,b,status,depth,*_=map(int,line.split())
        if status:continue
        ks=ks_by[(a,b)];verify_shifts(a,b,ks);assert empty(a,b,ks,depth);closed[(a,b)]=depth
    print('independently rederived empty cells',len(closed),'depths',dict(Counter(closed.values())))
    others={tuple(map(int,l.split()[:2])) for l in (ROOT/'complete.leaves').read_text().splitlines()}
    print('overlap with extra eight',len(set(closed)&others),'combined residual count',2205-len(set(closed)|others))
    print('bounded-center preliminary and exact states',bounded(ks_by))

if __name__=='__main__':main()
