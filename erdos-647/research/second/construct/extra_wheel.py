"""Find all three-prime extensions that preserve precisely fourteen local cofactor budgets."""
import argparse
import math
import json
import subprocess
import numpy as np
from design import ROOT
from prepare import MODULUS
P=(41,43,47)
HIGH=41*43*47

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--axes",type=int,choices=(1,2,3),default=3);a=ap.parse_args()
    label="exact-" if a.axes==3 else f"exact-{a.axes}-"
    for ex in (16,56,120):
        originals=[]
        for slot in (62,64):
            with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as q:originals.extend(map(int,q['residues']))
        text=''.join(f'{ex} {r}\n' for r in originals)
        proc=subprocess.run([str(ROOT/'extra_wheel'),str(a.axes)],input=text,text=True,capture_output=True,check=True)
        offsets=[0];codes=[];bases=[]
        for line in proc.stdout.splitlines():
            e,r,n,*high=map(int,line.split());assert e==ex and n==len(high)
            codes.extend(high);bases.append(r);offsets.append(len(codes))
        assert bases==originals
        (ROOT/'extended').mkdir(exist_ok=True)
        np.savez_compressed(ROOT/'extended'/f'{label}{ex}.npz',base=np.array(bases,dtype=np.uint64),offset=np.array(offsets,dtype=np.uint32),high=np.array(codes,dtype=np.uint32))
        counts=np.diff(offsets)
        print(ex,len(bases),len(codes),'per-base min,max,mean',counts.min(),counts.max(),counts.mean(),'M',MODULUS*math.prod(P[:a.axes]),flush=True)
if __name__=='__main__':main()
