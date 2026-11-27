"""Replay heterogeneous progressions, including a chunk boundary and real fourteen-prime integers."""
import json
import math
import subprocess
from design import ROOT
from lift_design import CORE
from smooth_subsets import POOL,shape,START
from averaged import cr
from score_real import primes_to
from certify import probable_prime

def run(ex):
    cohorts=[(POOL[i:i+h],6453+379*i,(127,0,79)[i%3]) for i,h in ((0,5),(1,6),(3,7),(5,4),(9,5),(13,6))]
    cohorts.append((POOL[2:8],(1<<20)+9,127))
    rows=[]
    for j,(B,count,cut) in enumerate(cohorts):
        qs,rr=shape(ex,B);M=math.prod(qs);r=cr(qs,rr);start=(2*10**27-r)//M+133*j
        rows.append((M,r,start,count,cut))
    for n in {16:[116268017489617052049550560],120:[160534770496277774196600],56:[]}[ex]:
        B=tuple(p for p in POOL if n%p==0);qs,rr=shape(ex,B);M=math.prod(qs);r=cr(qs,rr)
        assert n%M==r
        rows.append((M,r,(n-r)//M,1,127))
    s=''.join(' '.join(map(str,row))+'\n' for row in rows)
    process=subprocess.run([str(ROOT/'mixed'),'193','503','0',str(ex)],input=s,cwd=ROOT,text=True,capture_output=True,check=True)
    got={int(n):int(v) for n,v in map(str.split,process.stdout.splitlines())};expect={}
    K=sorted(CORE+(ex,));primes=primes_to(503)
    for M,r,start,count,cut in rows:
        n0=r+M*start;mask=bytearray(count)
        for p in primes:
            if M%p==0:continue
            roots={k%p for k in K}
            if 29<=p<=cut:roots.add(0)
            iv=pow(M,-1,p)
            for h in roots:
                z=(h-n0)*iv%p;mask[z::p]=b'\1'*len(mask[z::p])
        for i,v in enumerate(mask):
            if v:continue
            n=n0+M*i;flag=0
            for j,k in enumerate(K):
                c=n-k;t=1
                for p in (2,3,5,7):
                    e=0
                    while c%p==0:c//=p;e+=1
                    t*=1+e
                if 2*t<=k+2 and probable_prime(c):flag|=1<<j
            expect[n]=flag
    assert got==expect,(len(expect),len(got),list(set(expect)^set(got))[:4])
    print(ex,'indices',sum(z[3] for z in rows),'distinct',len(got),'true14',sum(v==16383 for v in got.values()),'native',process.stderr.strip(),flush=True)
if __name__=='__main__':
    for ex in (16,56,120):run(ex)
