"""Replay the new 3-adic construction with no planted factor at its forced fifteenth shift."""
from collections import Counter
import math
import os
import subprocess
from design import ROOT
from lift_design import CORE
from score_real import primes_to
from supplement_check import check_form
from tradeoff36 import base,cr
def run(ex):
    rs=[];K=sorted(CORE+(ex,));heads=() if ex==16 else (36,)
    for i,B in enumerate(((29,53),(41,71),(37,),(59,61))):
        qs,ss=base(ex,bool(i%2),B);m=math.prod(qs);r=cr(qs,ss);s=(10**25-r)//m+8903*i;rs.append((m,r,s,93711+i))
    text=''.join(' '.join(map(str,(m,r,s,c,79)+(() if ex==16 else (1,))))+'\n' for m,r,s,c in rs)
    env=os.environ.copy();env['PLANT_SHIFTS']='36';proc=subprocess.run([str(ROOT/('mixed' if ex==16 else 'planted')),'193','503','0',str(ex)],input=text,text=True,capture_output=True,env=env,check=True)
    got={int(n):int(m) for n,m in map(str.split,proc.stdout.splitlines())};want={}
    for m,r,s,c in rs:
        n0=m*s+r;mask=bytearray(c)
        for p in primes_to(503):
            if m%p==0:continue
            hh={k%p for k in K+list(heads)}
            if 29<=p<=79:hh.add(0)
            for a in hh:
                begin=(a-n0)*pow(m,-1,p)%p;mask[begin::p]=b'\1'*len(mask[begin::p])
        for j,v in enumerate(mask):
            if v:continue
            n=n0+m*j
            if heads and not check_form(n,36,primes_to(37)):continue
            want[n]=sum(1<<i for i,k in enumerate(K) if check_form(n,k,(2,3,5,7)))
    assert want==got
    print(ex,sum(c for m,r,s,c in rs),len(got),flush=True)
if __name__=='__main__':
    for e in (16,56,120):run(e)
