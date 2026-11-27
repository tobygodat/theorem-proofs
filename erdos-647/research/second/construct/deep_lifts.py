"""Rank high p-adic valuations at compulsory shifts, including previously capped cases."""
import argparse
import itertools
import json
import math
from collections import defaultdict
import numpy as np
from variants import ROOT,BASE3,CORE,PSM,DIST,RES,variant

W=(17,19,23,29,31,37)
def at(p,k,emin,emax,lower=1):
    out=[]
    for e in range(emin,emax+1):
        q=max(lower,p**(e+1))
        for r in range(k%p**e,q,p**e):
            if (r-k)%p**(e+1):out.append((q,r))
    return sorted(set(out))
def assess(ex,x=2e23,H=1024):
    k=np.arange(1,H+1);K=sorted(CORE+(ex,));mandatory=np.array(K)-1
    other=np.ones(H,dtype=bool);other[mandatory]=False
    st=np.ones(H,dtype=int);sl=np.zeros(H)
    for p in (11,13)+W:
        hits=k%p==0;st[hits]*=2;sl[hits]+=math.log(p)
    ph2=at(2,ex,4 if ex==16 else 7,8 if ex==16 else 13 if ex==56 else 14,256)
    if ex==16:ph2=[(q,r) for q,r in ph2 if r%16==0]
    ph3=[(27,0)]+at(3,9,3,4)+at(3,18,3,4)
    ph5=[(25,0)]+[(125,r) for r in range(125) if r%5==0 and r%25 in (5,10,15,20)]
    ph7=[(49,r) for r in range(0,49,7)]
    if ex==56:ph7+=at(7,56,2,2)
    else:ph7.append((7,0))
    arrays={}
    for p,items in zip(PSM,(ph2,ph3,ph5,ph7)):
        for q,r in items:
            d=np.gcd(np.abs(k-r),q)
            arrays[p,q,r]=(1+np.rint(np.log(d)/math.log(p)).astype(int),np.log(d))
    ret=[]
    for (q2,r2),(q3,r3),(q7,r7) in itertools.product(ph2,ph3,ph7):
        if not (q2>=1024 or q3>=243 or q7>=343):continue
        chunks=[]
        for q5,r5 in ph5:
            qs=(q2,q3,q5,q7,11,13);rr=(r2,r3,r5,r7,0,0)
            M=math.prod(qs+W)
            if M>=2**64:continue
            if any(any((r-kk)%q==0 for kk in K) for q,r in zip(qs[:4],rr)):continue
            chunks.append((qs,rr,M))
        if not chunks:continue
        t=(st*arrays[2,q2,r2][0]*arrays[3,q3,r3][0]*arrays[7,q7,r7][0])[None,:]*np.array([arrays[5,qs[2],rr[2]][0] for qs,rr,m in chunks])
        ld=(sl+arrays[2,q2,r2][1]+arrays[3,q3,r3][1]+arrays[7,q7,r7][1])[None,:]+np.array([arrays[5,qs[2],rr[2]][1] for qs,rr,m in chunks])
        ok=np.all(2*t[:,mandatory]<=k[mandatory]+2,axis=1)
        cap=np.floor(np.log2(np.maximum((k+2)//t,1))).astype(int)
        ix=np.rint((math.log(x)-ld)*(RES/math.log(37))).astype(int)
        pr=DIST[cap,ix]
        joint=-np.log(np.maximum(pr[:,other],1e-15)).sum(axis=1)+np.log(math.log(x)-ld[:,mandatory]).sum(axis=1)-len(K)*math.log(math.log(x))
        for i in np.flatnonzero(ok):
            qs,rr,M=chunks[i]
            ret.append(dict(branch=ex,qs=qs,rr=rr,modulus=M,joint=float(joint[i]),mean_later=float((1-pr[i,other]).sum())))
    return sorted(ret,key=lambda r:(r['joint'],r['modulus'],r['rr']))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--count',type=int,default=12);a=ap.parse_args();rows={}
    for ex in (16,56,120):
        ranked=assess(ex);rows[ex]=ranked
        print(ex,len(ranked),ranked[:2],flush=True)
    (ROOT/'deep-ranked.json').write_text(json.dumps({k:v[:a.count] for k,v in rows.items()},indent=2)+'\n')
    for j in range(a.count):
        for ex in (56,120,16):
            if j>=len(rows[ex]):continue
            r=rows[ex][j];i=40+j
            if (ROOT/'variants'/f'{ex}-{i}.npz').exists():continue
            variant(ex,i,4096,65536,1024,2e23,triple=(29,31,37),smallqs=r['qs'],smallrr=r['rr'])
if __name__=='__main__':main()
