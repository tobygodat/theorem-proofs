"""Remove all small normalized bases on exponent gcds near the actual pair."""
from collections import Counter,defaultdict
from functools import cache
from math import gcd
from pathlib import Path
from sys import argv
import rays

T=55440
ROOT=Path(__file__).resolve().parent

def input_cells():
    live={tuple(map(int,l.split())) for l in (ROOT/'complete.live').read_text().splitlines()}
    for l in (ROOT/'modular.tsv').read_text().splitlines():
        a,b,status,*_=map(int,l.split())
        if status==0:live.discard((a,b))
    assert len(live)==1852
    return sorted(live)

def direction_queries(R,S):
    queries=defaultdict(list)
    for r in range(R+1):
        for s in range(S+1):
            k=5005*2**r*3**s;bound=16*(k+1)**2
            for u in range(1,bound.bit_length()):
                w=2**u*3;v=1
                while w<=bound:
                    if gcd(u,v)==1:queries[u,v].append((r,s))
                    v+=1;w*=3
    return queries

def projected(R,S):
    live=input_cells();queries=direction_queries(R,S);hit={};num=0
    for (u,v),pairs in queries.items():
        targets=defaultdict(list);num+=len(pairs)
        for r,s in pairs:targets[(u*s-v*r)%T].append((r,s))
        cu=pow(u,-1,v) if v>1 else 0;cv=(1-cu*u)//v
        for a,b in live:
            A,B=a+3,b+2
            for r,s in targets.get((u*B-v*A)%T,()):
                e=(cu*(A-r)+cv*(B-s))%T
                assert (r+u*e-A)%T==(s+v*e-B)%T==0
                hit[r,s,u,v,e]=a,b
    return num,hit

def solve(r,s,u,v,e,out):
    m=5005*2**r*3**s;w=2**u*3**v
    for f in (1,2,3,5,7,11,13,17,19,23):
        cert=[]
        for x in range(e,T*f,T):
            o=rays.ordinary(m,w,T*f,x)
            if not o:break
            cert.append((T*f,x,*o))
        if len(cert)==f:
            for x in cert:out.write(' '.join(map(str,(r,s,u,v,e,*x)))+'\n')
            return True
    return False

def main():
    R,S=map(int,argv[1:3]);base=f'directions-{R}-{S}';n,hit=projected(R,S);print('small primitive directions',n,'nonempty projected classes',len(hit),flush=True)
    left=[]
    with open(base+'.leaves','w') as out:
        for key in hit:
            if not solve(*key,out):left.append(key)
    Path(base+'.live').write_text(''.join(' '.join(map(str,k))+'\n' for k in left));print('closed',len(hit)-len(left),'remaining',len(left),Counter((k[0],k[1]) for k in left),flush=True)

if __name__=='__main__':main()
