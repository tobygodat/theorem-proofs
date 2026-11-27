"""Enumerate zero- and one-extra-budget CRT classes across the entire admissible wheel."""
import argparse
import itertools
import json
import math
import subprocess
from collections import Counter
import numpy as np
from averaged import cr
from design import ROOT, WHEEL
from lift_design import CORE
from prepare import MODULUS, SMALL, choices

P=(2,3,5,7,11,13)
S=math.prod(SMALL)
def coarse(ex):
    twos=range(0,128,16) if ex==16 else (ex,)
    return itertools.product(twos,range(0,27,9),range(0,25,5),range(0,49,7))

def prime_domains(ex,small,k):
    divisor_counts=np.ones(len(k),dtype=int)
    for p,q,r in zip(P,SMALL,small+(0,0)):
        divisor_counts*=np.rint(np.log(np.gcd(k-r,q))/math.log(p)).astype(int)+1
    early=k[4*divisor_counts>k+2]
    if len(early)>1:return (),()
    sensitive=k[(4*divisor_counts<=k+2)&(8*divisor_counts>k+2)]
    domains=[]
    for p,allowed in zip(WHEEL,choices(ex)):
        values=[]
        for r in allowed:
            forced=sensitive[sensitive%p==r]
            if len(forced)+len(early)<=1:
                label=int(forced[0]) if len(forced) else 0
                values.append((r,label))
        if not values:return (),()
        domains.append(values)
    return domains,tuple(map(int,early))

def combinations(domains,initial):
    def visit(index,label,roots):
        if index==len(domains):
            yield tuple(roots);return
        for r,forced in domains[index]:
            if label and forced and forced!=label:continue
            roots.append(r)
            yield from visit(index+1,label or forced,roots)
            roots.pop()
    yield from visit(0,initial[0] if initial else 0,[])

def enumerate_branch(ex,H):
    K=set(CORE+(ex,))
    k=np.array([j for j in range(1,H+1) if j not in K])
    stats=Counter();samples={0:[],1:[]};candidates=[]
    for small in coarse(ex):
        stats['coarse_profiles']+=1
        ds,forced=prime_domains(ex,small,k)
        if not ds:continue
        stats['nonempty_domains']+=1
        # Precompute separable, fixed-modulus CRT basis values.
        base=cr(SMALL+WHEEL,small+(0,0)+(0,)*len(WHEEL))
        add=[{r:(r*(MODULUS//p)*pow(MODULUS//p,-1,p))%MODULUS for r,_ in choices_p} for p,choices_p in zip(WHEEL,ds)]
        for rr in combinations(ds,forced):
            candidates.append((base+sum(a[v] for a,v in zip(add,rr)))%MODULUS)
    assert len(candidates)==len(set(candidates))
    stats['all_wheel_classes']=stats['coarse_profiles']*math.prod(map(len,choices(ex)))
    stats['single_coordinate_candidates']=len(candidates)
    # The divisor union is exact for all k, including every wheel interaction.
    for begin in range(0,len(candidates),12000):
        rows=candidates[begin:begin+12000]
        req=''.join(f'{MODULUS} {r} {ex} 1\n' for r in rows)
        out=subprocess.run([str(ROOT/'check_classes')],input=req,text=True,capture_output=True,check=True)
        for line in out.stdout.splitlines():
            r,nb,*bad=map(int,line.split());assert len(bad)==nb<=1
            samples[nb].append((r,bad[0] if bad else 0))
    for nb in (0,1):
        with np.load(ROOT/'variants'/f'{ex}-{62+nb}.npz') as old:
            existing=set(map(int,old['residues']))
        actual={r for r,_ in samples[nb]}
        assert len(actual)==len(samples[nb]) and existing<=actual
        for r in actual:
            # Ensure every compulsory shift is indeed in S_M(r).
            for h in K:
                g=math.gcd(r-h,MODULUS);td=1
                for p in P+WHEEL:
                    a=0
                    while g%p==0:g//=p;a+=1
                    td*=a+1
                assert 4*td>h+2
        fresh=sorted((r,b) for r,b in samples[nb] if r not in existing)
        stats[f'exact_{nb}_all']=len(actual)
        stats[f'exact_{nb}_new']=len(fresh)
        np.savez(ROOT/'variants'/f'{ex}-{64+nb}.npz',
                 residues=np.array([r for r,_ in fresh],dtype=np.uint64),
                 extra_shift=np.array([b for _,b in fresh],dtype=np.uint32),
                 modulus=np.array([MODULUS],dtype=np.uint64))
    print(ex,dict(stats),flush=True)
    return dict(stats)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--prefix',type=int,default=4096);a=ap.parse_args()
    result={e:enumerate_branch(e,a.prefix) for e in (16,56,120)}
    (ROOT/'class-domains.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
