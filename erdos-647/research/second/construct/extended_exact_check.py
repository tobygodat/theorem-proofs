"""Test exact class membership independently over every shift at sampled good and bad extensions."""
import math
import random
import subprocess
import numpy as np
from design import ROOT
from extra_wheel import P,MODULUS
from lift_design import CORE

def grid(ex,axes):return ROOT/'extended'/(f'exact-{ex}.npz' if axes==3 else f'exact-{axes}-{ex}.npz')
def run():
    rng=random.Random(647414347);req=[];expect=[]
    for ex in (16,56,120):
        for ax in (1,2,3):
            H=math.prod(P[:ax]);K=CORE+(ex,)
            allow=[v for v in range(H) if all(v%p not in {h%p for h in K} for p in P[:ax])]
            with np.load(grid(ex,ax)) as g:
                bases=g['base'];off=g['offset'];codes=g['high']
                for j in (0,len(bases)//2,len(bases)-1):
                    good=list(map(int,codes[off[j]:off[j+1]]));bad=sorted(set(allow)-set(good));r=int(bases[j])
                    for ok,c in ((True,rng.choice(good)),(False,rng.choice(bad))):
                        req.append(f'{ex} {ax} {r} {c}\n');expect.append(ok)
    proc=subprocess.run([str(ROOT/'extended_direct')],input=''.join(req),text=True,capture_output=True,check=True)
    for row,line,ok in zip(req,proc.stdout.splitlines(),expect,strict=True):
        got=list(map(int,line.split()));assert got[:4]==list(map(int,row.split()))
        assert (got[4]==0)==ok
        print(*got,flush=True)
if __name__=='__main__':run()
