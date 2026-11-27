from collections import Counter,defaultdict
from fractions import Fraction
from math import gcd,isqrt,prod
from pathlib import Path
from verify_rays import check,polys,P
from verify import divisors,v

ROOT=Path(__file__).resolve().parent

def main():
    stages=defaultdict(set);counts=Counter()
    for name in ('rays-hard-18.leaves','slice-18.leaves','lift-18.leaves'):
        for line in (ROOT/name).read_text().splitlines():
            i,t,r,kind=check(line,'a');assert i==18 and r not in stages[t];stages[t].add(r);counts[kind]+=1
    g=16830;j=79;w=3;m=5005*2**21;k=m*3**j;fact=Counter();pieces=[];strong=(90,110,198,170)
    for h in divisors(g):
        z=polys(3,h)
        for p in P:
            if z%p==0:
                e=v(z,p);z//=p**e;fact[p]+=e
            if z==1:break
        if z>1:
            assert all(gcd(z,x)==1 for x in pieces);pieces.append(z)
        if h in strong:assert z>1 and pow(2,z-1,z)!=1 and isqrt(z)**2!=z
    assert prod(p**e for p,e in fact.items())*prod(pieces)==w**g-1
    for p in (2,3,5,7,11,13):fact[p]+=v(k,p)
    score=prod(e+1 for e in fact.values())<<(len(pieces)+len(strong))
    assert score==54401661882658312861777920000 and len(divisors(g))==48
    for line in (ROOT/'double-18.leaves').read_text().splitlines():
        tag,mm,ww,t,r,*_=map(int,line.split());assert (tag,mm,ww)==(18,m,w) and r not in stages[t]
        assert t%(12*g)==0 and (r-j)%g==0 and ((r-j)//g)%12==1 and (r-j)//g>g>4096
        fresh=sum(h%12==6 for h in divisors(g));assert fresh==16 and score<<(48+fresh)>k+2
        stages[t].add(r);counts['split orders']+=1
    prev={}
    for t,classes in sorted(stages.items()):
        assert all(t%u==0 for u in prev) and all(all(r%u not in rows for u,rows in prev.items()) for r in classes)
        prev[t]=classes
    assert sum(Fraction(len(rows),t) for t,rows in prev.items())==1
    print('a=18 complete for every b; certificates',dict(counts),'common shift',k,'certified divisor lower bound',score<<64)

if __name__=='__main__':main()
