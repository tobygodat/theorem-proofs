from functools import cache
from fractions import Fraction
from collections import defaultdict
from math import gcd,isqrt,prod
from pathlib import Path
from verify_rays import check,polys
from verify import divisors

ROOT=Path(__file__).resolve().parent;T=55440

def main():
    live={tuple(map(int,l.split())) for l in (ROOT/'complete.live').read_text().splitlines()}
    for l in (ROOT/'modular.tsv').read_text().splitlines():
        a,b,code,*rest=map(int,l.split())
        if code==0:live.discard((a,b))
    assert len(live)==1852
    maxw=16*5006**2;dirs=set();matching=[]
    for u in range(1,maxw.bit_length()+1):
        for v in range(1,maxw.bit_length()+1):
            w=2**u*3**v
            if w>maxw or gcd(u,v)>1:continue
            dirs.add((u,v))
            for a,b in live:
                if (u*(b+2)-v*(a+3))%T==0:matching.append((u,v,a,b))
    assert len(dirs)==156 and matching==[(8,1,14453,43385)]
    assert T%196 and pow(768,T,197)==1 and 5005*pow(768,43387,197)%197==24
    assert 4728==24*197 and 2*16>24+2
    exception=defaultdict(set);J={1,2,3,4,5,6,10,12}
    for u in range(1,16):
        for v in range(1,12):
            w=2**u*3**v
            if w>16000 or gcd(u,v)>1:continue
            m=2**(u%2)*3**(v%2);y=isqrt(w//m)
            for h in J:
                N=polys(w,h);f=None
                if m==2 and h==4:f=1-2*y+2*y*y
                if m==2 and h==12:f=1-2*y+2*y*y-4*y**3+4*y**4
                if m==3 and h==6:f=1-3*y+3*y*y
                if m==6 and h==12:f=1-6*y+18*y*y-36*y**3+36*y**4
                if f is not None:assert N%f==0 and gcd(f,N//f)==1
                for x in ([N] if f is None else [f,N//f]):
                    if h>2:x//=gcd(h,x)
                    assert x>1
                    if x in (5,7,11,13):exception[w].add((h,x))
    assert exception=={6:{(1,5),(2,7),(12,13)},12:{(1,11),(2,13),(6,7)},18:{(4,13)}}
    eligible=set()
    for u,v in ((1,1),(2,1),(1,2)):
        at={(u*(b+2)-v*(a+3))%T for a,b in live}
        eligible.update((u,v,u*s-v*r) for r in range(30) for s in range(30) if (u*s-v*r)%T in at)
    assert eligible=={(2,1,8),(2,1,35),(1,2,-5)}
    lines={};groups=defaultdict(lambda:defaultdict(set))
    for row in (ROOT/'normalized-29.lines').read_text().splitlines():
        i,u,v,c,r,s,top,remaining=map(int,row.split());assert r>=0 and s>=0 and (r<u or s<v) and u*s-v*r==c and remaining==0
        lines[i]=(u,v,c,5005*2**r*3**s,2**u*3**v,(1000000-max(r,s))//max(u,v)-2)
    assert set(t[:3] for t in lines.values())==eligible
    for row in (ROOT/'normalized-29.leaves').read_text().splitlines():
        i=int(row.split()[0]);tag,t,r,_=check(row,lines[i][3:]);assert i==tag and r not in groups[i][t];groups[i][t].add(r)
    for i,stages in groups.items():
        prior={}
        for t,rows in sorted(stages.items()):
            assert all(t%s==0 for s in prior) and all(all(r%s not in x for s,x in prior.items()) for r in rows)
            prior[t]=rows
        assert sum(Fraction(len(rows),t) for t,rows in stages.items())==1
    assert set(groups)==set(lines)
    print('normalized bases through',maxw,'excluded',len(dirs),'exceptional primitive directions',dict(exception))
    print('all 900 offsets through 29 certified; exceptional lines',sorted(eligible),'ray certificates',sum(len(s) for group in groups.values() for s in group.values()))

if __name__=='__main__':main()
