"""Find CRT classes in which at most one additional offset satisfies 4*tau(gcd)>k+2, at every k."""
import argparse
import json
import math
import subprocess
import numpy as np
from design import ROOT,WHEEL
from prepare import MODULUS,SMALL,filename
from lift_design import CORE

def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
def preselect(ex,rs,small,H=1024):
    full=(1<<len(rs))-1;zero=full;one=0;K=set(CORE+(ex,))
    masks={}
    for p in WHEEL:
        residues=rs%p;masks[p]=[pack(residues==a) for a in range(p)]
    for k in range(1,H+1):
        if k in K:continue
        t=1
        for p,q,r in zip((2,3,5,7,11,13),SMALL,tuple(small)+(0,0)):
            d=math.gcd(k-r,q);e=0
            while d%p==0:e+=1;d//=p
            t*=e+1
        need=((k+2)//(4*t)).bit_length()
        if need==0:event=full
        elif need>6:continue
        else:
            relevant=[masks[p][k%p] for p in WHEEL if masks[p][k%p]]
            if len(relevant)<need:continue
            reach=[full]+[0]*need
            for j,b in enumerate(relevant):
                for i in range(min(j+1,need),0,-1):reach[i]|=reach[i-1]&b
            event=reach[need]
        one=(one&~event)|(zero&event);zero&=~event
        if not (zero|one):break
    packed=(zero|one).to_bytes((len(rs)+7)//8,'little')
    sel=np.flatnonzero(np.unpackbits(np.frombuffer(packed,dtype=np.uint8),bitorder='little')[:len(rs)])
    return sel,zero.bit_count(),one.bit_count()

def run(ex,depth):
    with np.load(filename(ex,depth)) as d:rs=d['residues'];scores=d['scores'];small=list(map(int,d['small']))
    sel,z,o=preselect(ex,rs,small)
    req=''.join(f'{MODULUS} {int(rs[j])} {ex} 1\n' for j in sel)
    check=subprocess.run([str(ROOT/'check_classes')],input=req,text=True,capture_output=True,check=True)
    kept={}
    for line in check.stdout.splitlines():
        r,n,*ks=map(int,line.split());assert len(ks)==n<=1;kept[r]=ks
    idx=np.array([i for i in sel if int(rs[i]) in kept],dtype=int)
    return rs[idx],scores[idx],np.array([kept[int(rs[i])][0] if kept[int(rs[i])] else 0 for i in idx],dtype=np.int32),z,o
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--end',type=int,default=65);args=ap.parse_args()
    for ex in (16,56,120):
        chunks=[];n0=n1=0
        for i in range(args.end):
            r,s,b,z,o=run(ex,i);chunks.append((r,s,b));n0+=z;n1+=o
        rr=np.concatenate([v[0] for v in chunks]);ss=np.concatenate([v[1] for v in chunks]);bad=np.concatenate([v[2] for v in chunks])
        # The input coarse small-prime classes are disjoint by construction.
        assert len(np.unique(rr))==len(rr)
        for sev,slot in [(0,62),(1,63)]:
            ix=np.flatnonzero((bad==0) if sev==0 else (bad>0));ix=ix[np.argsort(ss[ix],kind='stable')]
            dst=ROOT/'variants'/f'{ex}-{slot}.npz';np.savez(dst,residues=rr[ix],scores=ss[ix],extra_shift=bad[ix],modulus=np.array([MODULUS],dtype=np.uint64))
        print(ex,'prefix_zero_one',n0,n1,'all_k_zero_one',int((bad==0).sum()),int((bad>0).sum()),flush=True)
if __name__=='__main__':main()
