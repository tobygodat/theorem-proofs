"""Check the joint scores against direct single-vector sums."""
import math
import numpy as np
from design import ROOT,WHEEL,rough_model
from lift_design import Q,CORE
from fine import FINE
DIST,RES=rough_model()
ps=(2,3,5,7,11,13)+WHEEL
qs=Q+(11,13)+WHEEL
def score(r,extra):
    total=0.;K=set(CORE+(extra,))
    for k in range(1,1025):
        d=1;t=1
        for p,q in zip(ps,qs):
            a=math.gcd(r-k,q);v=a;e=0
            while v%p==0:e+=1;v//=p
            d*=a;t*=e+1
        if k in K:
            assert 2*t<=k+2
            continue
        h=((k+2)//t).bit_length()-1
        ix=round(math.log(2e23/d,37)*RES)
        prob=DIST[h,ix] if h>=1 else 0
        total-=math.log(max(prob,1e-15))
    return total
if __name__=='__main__':
    largest=0
    for f in sorted((ROOT/'fine').glob('*.npz')):
        x=int(f.stem.split('-')[0])
        with np.load(f) as a:
            for i in [0,len(a['residues'])//2,-1]:
                r=int(a['residues'][i]);assert 0<=r<FINE
                delta=abs(score(r,x)-float(a['scores'][i]));largest=max(largest,delta)
                assert delta<2e-4,(f,i,delta)
    print('max_absolute_score_error',largest)
