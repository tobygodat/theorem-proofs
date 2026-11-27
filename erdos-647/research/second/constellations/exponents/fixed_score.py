from collections import Counter
from math import prod,gcd,isqrt
from pathlib import Path
import json
from verify import v,divisors

def score(g,k,source="factor-output.txt"):
    ds=json.loads(Path('fixed-parts.json').read_text())
    supplied={}
    if Path(source).exists():
        for row in Path(source).read_text().splitlines():
            h,i,*f=map(int,row.split());supplied[h,i]=f
    known=Counter();residues=[];mul=1
    for z in ds:
        if g%z['h']:continue
        for p,e in z['known'].items():known[int(p)]+=e
        n=int(z['residual']);fs=supplied.get((z['h'],z['index']),[n]);assert prod(fs)==n
        for u in fs:
            if u==1:continue
            assert all(gcd(u,b)==1 for b in residues);residues.append(u)
            bound=2
            if any(pow(b,u-1,u)!=1 for b in (2,3,5)):bound=3 if isqrt(u)**2==u else 4
            mul*=bound
    for p in (2,3,5,7,11,13):known[p]+=v(k,p)
    return mul*prod(e+1 for e in known.values())

if __name__=='__main__':
    for a,j,g,nextra in [(66,23,2268,8),(78,11,720,4),(78,11,1440,4)]:
        k=5005*2**(a+3)*3**j;c=score(g,k);L=len(divisors(g))+nextra;print(a,j,g,c,L,(c<<L)/(k+2))
