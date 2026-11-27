"""Use all fixed prime factors together for a bounded exponent assignment."""
from collections import Counter,defaultdict
from itertools import product
from functools import cache
from math import gcd,prod
from pathlib import Path
from verify import prime_table,v,split,divisors

T=55440
P=prime_table(400000)
BASE=(2,3,5,7,11)
ROOT=Path(__file__).resolve().parent
HORIZON=4000
INITIAL=[0]+[(v(k,2)+1)*(v(k,3)+1) for k in range(1,HORIZON+1)]

def pf(n,p):
    out=1
    while n%p==0:n//=p;out*=p
    return out

@cache
def table(S,H):
    rows=[]
    for p in P:
        if p<5:continue
        n=p-1
        for q in S:n//=pf(n,q)
        if n>1:continue
        m=p
        if p in S:
            while m*p<=20000000:m*=p
        phi=m-m//p; traces=[]
        for i,q in enumerate(S):
            part=pf(phi,q)
            if part==1:continue
            inv=(phi//part)*pow(phi//part,-1,part);u=pow(2,inv,m);w=pow(3,inv,m)
            traces.append((i,[pow(u,x,m) for x in range(-H,H+1)],[pow(w,y,m) for y in range(-H,H+1)]))
        rows.append((p,m,traces))
    return rows

def values(S,H,state):
    data=[]
    for p,m,traces in table(S,H):
        y=1
        for i,twos,threes in traces:
            x,z=state[i];y=y*twos[x+H]*threes[z+H]%m
        data.append((p,m,y))
    return data

@cache
def triples(H):
    R=35;S=24;lst=[(r,s,2**r*3**s) for r in range(R+1) for s in range(S+1)]
    return lst

@cache
def targets(p,m,H):
    out=defaultdict(list)
    for i,(_,_,u) in enumerate(triples(H)):out[u%p].append((i,u%m))
    return out

def qualifies(S,H,state):
    table0=values(S,H,state);counts=INITIAL.copy();Ds=[1]*(HORIZON+1)
    for p,m,y in table0:
        q=m*(p if 5005%p==0 else 1);n=5005*y%q
        for k in range(n%p or p,HORIZON+1,p):
            e=v((n-k)%q or q,p);counts[k]*=e+1;Ds[k]*=p**e
            if 2*counts[k]>k+2:return ('O',k,Ds[k]*(2**v(k,2))*(3**v(k,3)))
    shifts=triples(H);D=[1]*len(shifts);tv=[16*(r+1)*(s+1) for r,s,_ in shifts]
    for p,m,y in table0:
        for z,u in targets(p,m,H).get(y%p,()):
            e=v((y-u)%m or m,p);D[z]*=p**e;b=int(5005%p==0);tv[z]=tv[z]//(b+1)*(b+e+1)
    for i,(r,s,u) in enumerate(shifts):
        k=5005*u;g=1
        for q,(x,y) in zip(S,state):
            diff=gcd(x-r,y-s)
            assert diff>0
            g*=pf(diff,q)
        for d in divisors(g):
            # Division by the odd part of d is a 2-adic unit and preserves parity.
            d2=pf(d,2);m=2**(((state[0][0]-r)//d2)%2)*3**(((state[0][1]-s)//d2)%2)
            extra=split(d,m)
            if tv[i]<<(len(divisors(d))+extra)>k+2:return ('C',r,s,d,D[i],m)
    return None

def main():
    for h,neg,filename in [(4,False,'shadow-4-mix.tsv'),(7,True,'shadow-7-neg.tsv'),(8,True,'shadow-8-neg.tsv')]:
        pts=[(x,y) for x in range(-h,0 if neg else h+1) for y in range(-h,0 if neg else h+1) if min(x,y)<0]
        cells=[tuple(map(int,row.split()[:2])) for row in (ROOT/filename).read_text().splitlines() if row.split()[2]=='1']
        st=Counter();remaining=[]
        for a,b in cells:
            dom=[[xy for xy in pts if (xy[0]-a-3)%pf(T,q)==(xy[1]-b-2)%pf(T,q)==0] for q in BASE]
            for z in product(*dom):
                killed=qualifies(BASE,h,z)
                if killed:st[killed[0]]+=1
                else:remaining.append((a,b,z))
        import json
        (ROOT/f'direct-{h}-{neg}.json').write_text(json.dumps(remaining))
        print(h,neg,'old prime states killed',st,'left',len(remaining),flush=True)
        table.cache_clear();targets.cache_clear()

if __name__=='__main__':main()
