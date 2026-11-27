"""Find the global minimum number of supplementary shifts which require at most two rough prime divisors."""
from collections import Counter
import gzip
import json
import math
import subprocess
import numpy as np
from averaged import cr
from class_domains import coarse
from design import ROOT,WHEEL
from lift_design import CORE
from prepare import SMALL,MODULUS,choices
from supplementary import P

def generate(ex,cap,prefix,certificate):
    K=CORE+(ex,);ks=np.array([v for v in range(1,prefix+1) if v not in K])
    opts=choices(ex);suffix=[math.prod(map(len,opts[j:])) for j in range(7)]
    ix=[{a:np.flatnonzero(ks%p==a) for a in rs} for p,rs in zip(WHEEL,opts)]
    pruned=Counter();leaves=[];base=math.prod(SMALL)
    def visit(j,m,r,td):
        hits=np.flatnonzero(8*td>ks+2)
        if len(hits)>cap:
            pruned[j]+=1;print(ex,j,r,*map(int,ks[hits[:cap+1]]),file=certificate);return
        if j==6:leaves.append(r);return
        p=WHEEL[j];inv=pow(m,-1,p)
        for a in opts[j]:
            v=ix[j][a];td[v]*=2
            visit(j+1,p*m,r+m*((a-r)*inv%p),td)
            td[v]//=2
    for sm in coarse(ex):
        bs=sm+(0,0);td=np.ones(len(ks),dtype=int)
        for p,q,r in zip(P,SMALL,bs):td*=1+np.rint(np.log(np.gcd(ks-r,q))/math.log(p)).astype(int)
        visit(0,base,cr(SMALL,bs),td)
    req=''.join(f'{MODULUS} {r} {ex} {cap}\n' for r in leaves)
    out=subprocess.run([str(ROOT/'check_classes'),'8'],input=req,text=True,capture_output=True,check=True)
    actual={r:hs for r,n,*hs in (list(map(int,l.split())) for l in out.stdout.splitlines())}
    assert all(len(v)<=cap for v in actual.values())
    missing=set(leaves)-set(actual)
    if missing:
        q=''.join(f'{MODULUS} {r} {ex} 1000\n' for r in missing)
        add=subprocess.run([str(ROOT/'check_classes'),'8'],input=q,capture_output=True,text=True,check=True)
        for line in add.stdout.splitlines():
            r,count,*hs=map(int,line.split());assert count>cap;print(ex,6,r,*hs[:cap+1],file=certificate);pruned[6]+=1
    cnt=Counter(map(len,actual.values()));covered=sum(pruned[j]*suffix[j] for j in range(7))
    total=(840 if ex==16 else 105)*suffix[0];assert covered+len(actual)==total
    with (ROOT/f'almost-minima-{ex}.json').open('w') as f:json.dump(actual,f,separators=(',',':'))
    print(ex,'total',total,'larger',covered,'minima_distribution',dict(sorted(cnt.items())),'prefix_rays',sum(pruned.values()),flush=True)
    return dict(branch=ex,total=total,cap=cap,covered=covered,levels=dict(sorted(cnt.items())),prefixes=sorted(pruned.items()))
def main():
    with gzip.open(ROOT/'almost-certificates.tsv.gz','wt') as f:
        result=[generate(ex,cap,1024,f) for ex,cap in ((16,24),(56,25),(120,25))]
    (ROOT/'almost-tree.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
