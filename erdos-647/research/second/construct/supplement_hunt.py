"""Search all one-extra classes with the additional compulsory prime enforced through the full sieve."""
import argparse
from collections import defaultdict
import json
import math
import os
from design import ROOT
from prepare import MODULUS
from multi_hunt import batchrun

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int);a=ap.parse_args()
    loc=ROOT/'runs'/a.tag;loc.mkdir(exist_ok=True,parents=True)
    cfg=json.loads((ROOT/'tuning.json').read_text())['chosen']
    grouped=defaultdict(list)
    for line in (ROOT/'supplement-viable.tsv').read_text().splitlines():
        ex,r,k,d=map(int,line.split())
        # For a solution the prime C has D<=d^2. This excludes C itself being a sieve prime.
        assert a.lo-k>d**2*cfg['late']
        grouped[ex,k].append(r)
    os.environ['PACK_THROUGH']=str(cfg['pack']);os.environ['SIEVE_BINARY']='supplement'
    rows_per=max(1,40_000_000_000//max(1,math.ceil((a.hi-a.lo+1)/MODULUS)))
    for (ex,k),residues in sorted(grouped.items(),key=lambda pair:(pair[0][1],pair[0][0])):
        os.environ['EXTRA_SHIFT']=str(k)
        for b in range(0,len(residues),rows_per):
            rows=[]
            for r in residues[b:b+rows_per]:
                start=(a.lo-r+MODULUS-1)//MODULUS
                count=(a.hi-r)//MODULUS-start+1
                if count>0:rows.append(f'{MODULUS} {r} {start} {count}\n')
            if rows:batchrun(loc/f'{k}-{ex}-{b}',rows,ex,cfg['early'],cfg['late'],14)
    (loc/'COMPLETE').write_text('finished\n')
if __name__=='__main__':main()
