"""Cover subfamilies n=m*w**e beyond the known two-exponent box."""
from functools import cache
from math import gcd,prod,isqrt
from collections import Counter
from pathlib import Path
import sys
from verify import prime_table,divisors,split,v

H=400
CUTOFF=900000
PERIODS=(120,720,5040,55440,720720,1441440,4324320,21621600,43243200,86486400,259459200,4410806400)
PRIMES=prime_table(50000)
PRIME_SET=set(PRIMES)
ROOT=Path(__file__).resolve().parent

@cache
def table(w,t):
    out=[]
    for p in PRIMES:
        if w%p==0:continue
        q=1
        while q*p<=2000000 and pow(w,t,q*p)==1:q*=p
        if q>1 or p in (2,3,5,7,11,13):out.append((p,q))
    return tuple(out)

@cache
def initial(w):
    support=[p for p in (2,3) if w%p==0]
    return ([prod(v(k,p)+1 for p in support) for k in range(1,H+1)],
            [prod(p**v(k,p) for p in support) for k in range(1,H+1)])

@cache
def order_table(w):
    out={}
    for p in PRIMES:
        if not w%p:continue
        for d in divisors(p-1):
            if pow(w,d,p)==1:
                out.setdefault(d,[]).append(p);break
    return out

@cache
def moduli(m,w,t):
    out=[]
    for p,q in table(w,t):
        mod=q
        for _ in range(v(m,p)):
            if mod*p>20000000:break
            mod*=p
        if mod>1:out.append((p,mod))
    return out

def ordinary(m,w,t,r):
    counts,divs=(a.copy() for a in initial(w))
    for p,mod in moduli(m,w,t):
        x=m*pow(w,r,mod)%mod
        for k in range(x%p or p,H+1,p):
            dif=(x-k)%mod
            e=v(dif if dif else mod,p)
            counts[k-1]*=e+1;divs[k-1]*=p**e
            if 2*counts[k-1]>k+2:
                D=divs[k-1];assert (D*D+k).bit_length()<=CUTOFF
                return k,D
    return None

@cache
def cyclotomic(w,h):
    return (w**h-1)//prod(cyclotomic(w,f) for f in divisors(h) if f<h)

@cache
def order_parts(w,h):
    z=cyclotomic(w,h);known=[]
    # Every imprimitive prime divides h; all other small prime divisors have order h.
    for p in set(order_table(w).get(h,()))|{p for p in (2,3,5,7,11,13,17,19,23) if h%p==0}|{p for p in divisors(h) if p in PRIME_SET}:
        e=v(z,p)
        if e: known.append((p,e));z//=p**e
    score=1
    if z>1:
        # Remaining factors from distinct indices have disjoint prime support.
        score=2
        if any(pow(b,z-1,z)!=1 for b in (2,3,5)):
            score=3 if isqrt(z)**2==z else 4
    return known,score

@cache
def fixed(m,w,d,j):
    K=m*w**j;D=w**d-1
    factors={p:v(K,p) for p in (2,3,5,7,11,13)};score=1
    for h in divisors(d):
        known,bound=order_parts(w,h);score*=bound
        for p,e in known:factors[p]=factors.get(p,0)+e
    return score*prod(e+1 for e in factors.values()),D,K

def switch(m,w,t,r):
    for j in range(85):
        for d in divisors(gcd(t,r-j)):
            if d>480:break
            count,D,K=fixed(m,w,d,j)
            td=len(divisors(d))
            parities=(0,1) if t//d%2 else (((r-j)//d)%2,)
            m0=prod(p for p in (2,3) if v(w,p)%2)
            extra=min(split(d,m0 if u else 1) for u in parities)
            for use in (False,True):
                L=td+(extra if use else 0)
                if count<<L<=K+2:continue
                bound=16*(K*D*D+1)**2 if use else 2*K*D*D+1
                if (CUTOFF-j)//d>=bound.bit_length():return j,d,int(use)
    return None

def run(m,w,writer,tag):
    prev,alive=1,[0]; sizes=Counter()
    for t in PERIODS:
        if len(alive)*(t//prev)>30000:break
        nxt=[]
        for rep in alive:
            for r in range(rep,t,prev):
                o=ordinary(m,w,t,r)
                if o:
                    writer.write(f'{tag} {m} {w} {t} {r} O {o[0]} {o[1]}\n');sizes['O']+=1;continue
                s=switch(m,w,t,r)
                if s:
                    writer.write(f'{tag} {m} {w} {t} {r} C {s[0]} {s[1]} {s[2]}\n');sizes['C']+=1;continue
                nxt.append(r)
        prev,alive=t,nxt
        if not alive:break
    fixed.cache_clear();moduli.cache_clear()
    return prev,alive,sizes

def params(direction,i):
    if direction=='a':return 5005*2**(i+3),3
    if direction=='b':return 5005*3**(i+2),2
    if direction=='diag':return 5005*2**max(i,0)*3**max(-i,0),6
    raise ValueError(direction)

def main():
    direction=sys.argv[1]; first,last=map(int,sys.argv[2:4]);assert max(abs(first),abs(last))<=10000
    with (ROOT/f'rays-{direction}-{first}-{last}.leaves').open('w') as f:
        for i in range(first,last+1):
            m,w=params(direction,i);t,alive,sizes=run(m,w,f,i)
            print(direction,i,'period',t,'live',len(alive),'leaves',dict(sizes),'first',alive[:6],flush=True)

if __name__=='__main__':main()
