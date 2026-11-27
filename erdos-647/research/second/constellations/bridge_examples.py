"""Recover actual primes on translated two-leg paths through an arbitrary intermediate integer."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import gcd,isqrt
from pathlib import Path
import json,sys
from sandwich import branch
from transfer import K,M

SMALL=[p for p in range(17,252) if all(p%d for d in range(2,isqrt(p)+1))]

@lru_cache(maxsize=100000)
def possible(q):
    return q>251 and gcd(q,M)==1 and all(q%p for p in SMALL) and pow(2,q-1,q)==1

def slot(k,d,b):
    return bool(b and k in K+(b,) and (k not in (8,24) or (d==k)==(b==16)))

def main():
    patterns=defaultdict(list)
    for row in Path('two-leg-patterns.txt').read_text().splitlines():
        a,b,c,*p=map(int,row.split())
        patterns[a,b,c].append(p)
    by_mod=defaultdict(lambda:defaultdict(list))
    for (a,b,c),ps in patterns.items():
        residue=(-(c//M)*pow(a,-1,b))%b if b>1 else 0
        by_mod[b][residue].append((a,c,ps))
    seeds=sorted(set(map(int,Path(sys.argv[1]).read_text().split())))
    counts=Counter()
    for n in seeds:
        src=branch(n)
        if not src:continue
        t=n//M
        for b,groups in by_mod.items():
            for a,c,ps in groups.get(t%b,()):
                x=(a*n+c)//b
                if x<=10**22:continue
                dest=branch(x)
                if not dest:continue
                for k,d,j,e,l,f,s,g in ps:
                    if not slot(k,d,src) or not slot(s,g,dest):continue
                    counts['candidate_patterns']+=1
                    q,r=divmod(n-k,d)
                    if r or not possible(q):continue
                    y=e*q+j
                    p,r=divmod(y-l,f)
                    if r or not possible(p):continue
                    assert x==g*p+s and q!=p
                    counts['two_primes_screened']+=1
                    print(n,x,y,k,d,j,e,l,f,s,g,q,p,a,b,c)
    print(json.dumps({'seeds':len(seeds),'counts':counts},indent=2),file=sys.stderr)

if __name__=='__main__':main()
