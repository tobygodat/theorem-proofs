"""Disjointly classify CRT subtrees as impossible, forcing several additional primes, or exceptional."""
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
from prepare import SMALL,choices
from supplementary import classify,P

def solve(ex,target,H,lower,out):
    K=CORE+(ex,);Kset=set(K);dopts=choices(ex);k=np.arange(1,H+1)
    ids=[{r:np.flatnonzero(k%p==r) for r in it} for p,it in zip(WHEEL,dopts)]
    suffix=[math.prod(map(len,dopts[j:])) for j in range(7)];seen=Counter();rules=Counter();live=[]
    def visit(j,M,r,td):
        seen[j]+=1
        for i in np.flatnonzero(2*td>k+2):
            h=int(k[i]);d=math.gcd(r-h,M)
            if lower-h>d*d:
                rules['X',j]+=1;out.write(f'X {ex} {j} {r} {h}\n');return
        forced=[]
        for i in np.flatnonzero(4*td>k+2):
            h=int(k[i])
            if h in Kset:continue
            d,units,square=classify(r,h,M)
            if square or any(n>lower for n in units) or lower-h<=d*d*max(H,37):continue
            forced.append(h)
            if len(forced)==target:
                rules['P',j]+=1;out.write(' '.join(map(str,('P',ex,j,r,*forced)))+'\n');return
        if j==len(WHEEL):
            live.append((r,forced));return
        p=WHEEL[j];inv=pow(M,-1,p)
        for a in dopts[j]:
            un=ids[j][a];td[un]*=2
            visit(j+1,p*M,r+M*((a-r)*inv%p),td)
            td[un]//=2
    sm=math.prod(SMALL)
    for v in coarse(ex):
        rr=v+(0,0);r=cr(SMALL,rr);td=np.ones(H,dtype=int)
        for p,q,a in zip(P,SMALL,rr):td*=1+np.rint(np.log(np.gcd(k-a,q))/math.log(p)).astype(int)
        visit(0,sm,r,td)
    nx=sum(rules['X',j]*suffix[j] for j in range(7))
    npf=sum(rules['P',j]*suffix[j] for j in range(7))
    total=seen[0]*suffix[0];assert nx+npf+len(live)==total
    with gzip.open(ROOT/f'force{target}-live-{ex}.tsv.gz','wt') as f:
        for r,hs in live:f.write(' '.join(map(str,(r,*hs)))+'\n')
    stats=dict(ex=ex,total=total,impossible=nx,force_additional=npf,live_by_prime_count=dict(sorted(Counter(len(h) for r,h in live).items())),
               certificate_counts={key:[rules[key,j] for j in range(7)] for key in ('X','P')})
    print(json.dumps(stats),flush=True);return stats
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--target',type=int,default=2);ap.add_argument('--prefix',type=int,default=512);a=ap.parse_args()
    with gzip.open(ROOT/f'force{a.target}-certificates.tsv.gz','wt') as f:
        rows=[solve(e,a.target,a.prefix,10**22,f) for e in (16,56,120)]
    (ROOT/f'force{a.target}.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
