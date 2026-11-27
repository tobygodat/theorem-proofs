"""Certify that full CRT subtrees force an extra prime at a particular shift."""
import argparse
from collections import Counter
import gzip
import json
import math
import numpy as np
from averaged import cr
from class_domains import coarse
from design import ROOT,WHEEL
from lift_design import CORE
from prepare import SMALL,MODULUS,choices
from supplementary import classify,P

def solve(ex,prefix,lower,cert):
    shifts=CORE+(ex,)
    domain=choices(ex)
    k=np.array([v for v in range(1,prefix+1) if v not in shifts])
    matching=[{r:np.flatnonzero(k%p==r) for r in available} for p,available in zip(WHEEL,domain)]
    suffix=[math.prod(map(len,domain[i:])) for i in range(7)]
    seen=Counter();forced=Counter();unresolved=[]
    def visit(i,M,r,td):
        seen[i]+=1
        for idx in np.flatnonzero(4*td>k+2):
            h=int(k[idx]);d,units,squares=classify(r,h,M)
            if any(n>lower for n in units) or squares:continue
            # The new prime exceeds every prime of the final modulus and every
            # difference to a compulsory shift, so it survives every refinement.
            if lower-h<=d*d*max(37,max(abs(h-a) for a in shifts)):continue
            forced[i]+=1
            cert.write(f'{ex} {i} {r} {h}\n')
            return
        if i==len(WHEEL):
            unresolved.append(r);return
        p=WHEEL[i];inv=pow(M,-1,p)
        for a in domain[i]:
            nr=r+M*((a-r)*inv%p);ids=matching[i][a]
            td[ids]*=2
            visit(i+1,M*p,nr,td)
            td[ids]//=2
    M=math.prod(SMALL)
    for sm in coarse(ex):
        roots=sm+(0,0);r=cr(SMALL,roots)
        td=np.ones(len(k),dtype=int)
        for p,q,v in zip(P,SMALL,roots):
            td*=np.rint(np.log(np.gcd(k-v,q))/math.log(p)).astype(int)+1
        visit(0,M,r,td)
    assert set(seen)<=set(range(7))
    total=seen[0]*suffix[0]
    covered=sum(forced[i]*suffix[i] for i in forced)
    assert covered+len(unresolved)==total
    zero=set()
    for slot in (62,64):
        with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as z:zero.update(map(int,z['residues']))
    assert zero<=set(unresolved)
    outside=sorted(set(unresolved)-zero)
    (ROOT/f'force-tree-unresolved-{ex}.json').write_text(json.dumps(outside)+'\n')
    result=dict(branch=ex,total=total,covered=covered,zero=len(zero),open_outside_zero=len(outside),
                nodes_by_depth=sorted(seen.items()),certified_by_depth=sorted(forced.items()))
    print(json.dumps(result),flush=True)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--prefix',type=int,default=512);ap.add_argument('--lower',type=int,default=10**22);a=ap.parse_args()
    with gzip.open(ROOT/'force-tree-certificates.txt.gz','wt') as f:
        result=[solve(ex,a.prefix,a.lower,f) for ex in (16,56,120)]
    (ROOT/'force-tree.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
