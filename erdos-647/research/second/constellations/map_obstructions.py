"""Uniform divisor obstructions on every output of a two-leg affine substitution."""
from collections import Counter
from functools import cache
from math import gcd,prod
from pathlib import Path
import json
from transfer import M

SMALL=(2,3,5,7,11,13)

@cache
def stats(d):
    ps=[]
    es=[]
    x=d
    for p in SMALL:
        e=0
        while x%p==0:x//=p;e+=1
        if e:ps.append(p);es.append(e)
    if x!=1:raise ValueError('unexpected prime')
    return prod(e+1 for e in es),max(es,default=0),max(ps,default=1)

def impossible(a,b,c):
    modulus=M*a
    residue=M*(((c//M)*pow(b,-1,a))%a) if a>1 else 0
    for k in range(1,2001):
        d=gcd(residue-k,modulus)
        tau,e,p=stats(d)
        if 2*tau<=k+2:continue
        if tau>k+2:return (k,d,tau,0)
        w=(k+2)*(e+1)//tau-(e+1)
        size=d*p**w
        if size<10**22-k:return (k,d,tau,size)
    return None

def main():
    maps=[tuple(map(int,row.split())) for row in Path('two-leg-maps.txt').read_text().splitlines()]
    dead={}
    live_polynomials=[]
    for a,b,c in maps:
        if not c:continue
        obstruction=impossible(a,b,c)
        if obstruction:dead[' '.join(map(str,(a,b,c)))]=obstruction
        elif b==1:live_polynomials.append((a,c))
    return {'tested_target_shifts':2000,'unconditionally_impossible_maps':len(dead),
            'first_known_obstruction_by_shift':dict(Counter(v[0] for v in dead.values())),
            'integer_maps_left':live_polynomials,'certificates_k_d_tau_max_possible_value':dead}

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
