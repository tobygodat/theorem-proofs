"""Certify divisor-count inequalities on the exponent gcd itself."""
from collections import defaultdict,Counter
from functools import cache
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import rays
from directions import input_cells,T

ROOT=Path(__file__).resolve().parent
J=(1,2,3,4,5,6,10,12)
POLY={(2,4):(1,-2,2),(2,12):(1,-2,2,-4,4),(3,6):(1,-3,3),(6,12):(1,-6,18,-36,36)}
EXCEPTIONAL={6:(1,1),12:(2,1),18:(1,2)}

def small_bases():
    bad=defaultdict(list)
    for u in range(1,15):
        for v in range(1,10):
            w=2**u*3**v
            if w>16000 or gcd(u,v)>1:continue
            m=2**(u%2)*3**(v%2);y=isqrt(w//m);assert w==m*y*y
            for h in J:
                cs=POLY.get((m,h));parts=[rays.cyclotomic(w,h)] if cs is None else [sum(c*(sign*y)**i for i,c in enumerate(cs)) for sign in (-1,1)]
                assert prod(parts)==rays.cyclotomic(w,h)
                for z in parts:
                    if h>2:z//=gcd(z,h)
                    assert z>1
                    if 5005%z==0 and z in (5,7,11,13):bad[w].append((h,z))
    assert dict(bad)=={6:[(1,5),(2,7),(12,13)],18:[(4,13)],12:[(1,11),(2,13),(6,7)]}
    return dict(bad)

def relevant(H):
    cells=input_cells();out=[]
    for w,(u,v) in EXCEPTIONAL.items():
        offsets={(u*(b+2)-v*(a+3))%T for a,b in cells};seen=set()
        for r in range(H+1):
            for s in range(H+1):
                c=u*s-v*r
                if c in seen or c%T not in offsets:continue
                seen.add(c);e=min(r//u,s//v);rr,ss=r-e*u,s-e*v
                out.append((u,v,c,rr,ss))
    return sorted(out)

def main():
    from sys import argv
    H=int(argv[1]);print('exceptional bases',small_bases());print('half width',H,flush=True);unresolved=[]
    with open(ROOT/f'normalized-{H}.leaves','w') as f,open(ROOT/f'normalized-{H}.lines','w') as t:
        for i,(u,v,c,r,s) in enumerate(relevant(H)):
            m=5005*2**r*3**s;w=2**u*3**v;rays.CUTOFF=(1000000-max(r,s))//max(u,v)-2
            Tlast,live,counts=rays.run(m,w,f,i)
            t.write(' '.join(map(str,(i,u,v,c,r,s,Tlast,len(live),*live)))+'\n')
            if live:unresolved.append((u,v,c,len(live)))
            print('line',i,(u,v,c),'end',Tlast,'open',len(live),'leaves',dict(counts),flush=True)
    print('unresolved',unresolved)

if __name__=='__main__':main()
