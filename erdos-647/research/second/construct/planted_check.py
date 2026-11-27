"""Reproduce the complete planted-factor survivor sets, including certified fourteen-prime positives."""
import itertools
import math
import os
import subprocess
from averaged import cr
from design import ROOT
from lift_design import CORE
from planted_hunt import allocations
from smooth_subsets import POOL,shape
from score_real import primes_to
from supplement_check import check_form
P=tuple(primes_to(37))
def positive(ex,heads,n,allocated):
    B=tuple(p for p in POOL if p<=79 and n%p==0);qs,rr=shape(ex,B);qs+=allocated;rr+=heads
    m=math.prod(qs);r=cr(qs,rr);assert n%m==r
    return m,r,(n-r)//m,1,79,allocated

def run(ex,heads,known=None):
    vals=list(itertools.islice(allocations(ex,heads,1,89),0,35,5));rows=[]
    for j,(m,r,alloc) in enumerate(vals):rows.append((m,r,(3*10**24-r)//m+313*j,73443+j,79,alloc))
    if known:rows.append(positive(ex,heads,*known))
    text=''.join(' '.join(map(str,(m,r,t,c,cut,*pp)))+'\n' for m,r,t,c,cut,pp in rows)
    env=os.environ.copy();env['PLANT_SHIFTS']=','.join(map(str,heads))
    proc=subprocess.run([str(ROOT/'planted'),'193','503','0',str(ex)],input=text,text=True,capture_output=True,check=True,env=env)
    got={int(n):int(v) for n,v in map(str.split,proc.stdout.splitlines())};expect={}
    K=sorted(CORE+(ex,))
    for m,r,t,c,cut,ps in rows:
        n0=m*t+r;mask=bytearray(c)
        for p in primes_to(503):
            if m%p==0:continue
            roots={h%p for h in list(heads)+K}
            if 29<=p<=cut:roots.add(0)
            for h in roots:
                i=(h-n0)*pow(m,-1,p)%p;mask[i::p]=b'\1'*len(mask[i::p])
        for j,x in enumerate(mask):
            if x:continue
            n=n0+m*j
            if not all(check_form(n,h,P+(p,)) for h,p in zip(heads,ps)):continue
            expect[n]=sum(1<<i for i,h in enumerate(K) if check_form(n,h,(2,3,5,7)))
    assert got==expect,(ex,heads,len(got),len(expect),list(set(got)^set(expect))[:6])
    if known:assert got.get(known[0])==16383
    print(ex,heads,'indices',sum(v[3] for v in rows),'survivors',len(got),'true14',sum(v==16383 for v in got.values()),flush=True)
if __name__=='__main__':
    run(16,(7,21),(116268017489617052049550560,(419,263)))
    run(16,(11,30),(425295274613707751483149920,(103,53)))
    run(120,(11,),(152387672182163366284135800,(461,)))
    run(56,(7,11))
