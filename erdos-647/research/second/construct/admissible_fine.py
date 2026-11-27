"""Check simultaneous attainability of all compulsory divisor budgets at primes in the wheel."""
from functools import lru_cache
from itertools import product
import math
from supplementary import P,Q

@lru_cache(maxsize=32768)
def p_profiles(p,q,r,shifts):
    ev=[];active=[]
    for j,h in enumerate(shifts):
        # The capped valuation is determined by this residue modulo q.
        dif=math.gcd(r-h,q);e=0
        while dif%p==0:e+=1;dif//=p
        ev.append(e)
        if (r-h)%q==0:active.append(j)
    def descend(cap,a,indices,vals):
        if not indices:return [tuple(v+1 for v in vals)]
        groups=[[] for _ in range(p)]
        for j in indices:groups[((shifts[j]-a)//cap)%p].append(j)
        # Any unused child retains all current minima at once.
        if any(not g for g in groups):return [tuple(v+1 for v in vals)]
        profiles=[]
        for digit,g in enumerate(groups):
            nxt=vals.copy()
            for j in g:nxt[j]+=1
            profiles.extend(descend(cap*p,a+cap*digit,g,nxt))
        return profiles
    return descend(q,r,active,ev)

@lru_cache(maxsize=65536)
def possible(r,shifts):
    rows=[p_profiles(p,q,r%q,shifts) for p,q in zip(P,Q)]
    def visit(j,td):
        if j==len(rows):return True
        for profile in rows[j]:
            nxt=tuple(a*b for a,b in zip(td,profile))
            if all(2*a<=h+2 for a,h in zip(nxt,shifts)) and visit(j+1,nxt):return True
        return False
    return visit(0,(1,)*len(shifts))

if __name__=='__main__':
    from collections import Counter
    import json
    from design import ROOT
    from lift_design import CORE
    stats=Counter()
    with (ROOT/'supplement-viable.tsv').open('w') as out:
        for line in (ROOT/'supplementary.jsonl').read_text().splitlines():
            v=json.loads(line);ex=v['ex'];h=v['k'];r=v['r'];shifts=tuple(sorted(CORE+(ex,h)))
            ok=possible(r,shifts)
            stats[ex,ok]+=1
            if ok:print(ex,r,h,v['d'],file=out)
    print(dict(sorted(stats.items())),flush=True)
