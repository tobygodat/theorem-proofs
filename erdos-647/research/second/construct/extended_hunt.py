"""Search the moderate-prime extensions in a bounded interval using 128-bit progressions."""
import argparse
import json
import math
import os
import numpy as np
from design import ROOT
from extended import P
from multi_hunt import batchrun
def expanded(base,high,modulus):
    t=(high.astype(np.int64)-int(base)%P)*pow(modulus,-1,P)%P
    return [int(base)+modulus*int(v) for v in t]
def run(tag,lo,hi,start,end,keep):
    config=json.loads((ROOT/'tuning.json').read_text())['chosen']
    os.environ['PACK_THROUGH']=str(config['pack']);os.environ['SIEVE_BINARY']='wide'
    where=ROOT/'runs'/tag;where.mkdir(exist_ok=True,parents=True)
    for first in range(start,end,64):
        for ex in (56,120,16):
            with np.load(ROOT/'extended'/f'{ex}.npz') as z:
                base=z['base'][first:min(first+64,end)];hires=z['high'][first:min(first+64,end),:keep];m=int(z['base_modulus'][0])
            M=m*P
            if not len(base):continue
            step=max(1,40_000_000_000//math.ceil((hi-lo+1)/M))
            rows=[];ordinal=0
            for r0,h in zip(base,hires):
                for r in expanded(r0,h,m):
                    t=(lo-r+M-1)//M;c=(hi-r)//M+1-t
                    if c:rows.append(f'{M} {r} {t} {c}\n')
                    if len(rows)>=step:
                        batchrun(where/f'{first}-{ex}-{ordinal}',rows,ex,config['early'],config['late'],14)
                        ordinal+=len(rows);rows=[]
            if rows:batchrun(where/f'{first}-{ex}-{ordinal}',rows,ex,config['early'],config['late'],14)
    (where/'COMPLETE').write_text('finished\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('lo',type=int);p.add_argument('hi',type=int);p.add_argument('--begin',type=int,default=0);p.add_argument('--end',type=int,default=2000);p.add_argument('--keep',type=int,default=768)
    a=p.parse_args();run(a.tag,a.lo,a.hi,a.begin,a.end,a.keep)
