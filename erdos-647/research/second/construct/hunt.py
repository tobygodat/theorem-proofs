"""Scan ordered CRT classes. Independent batches allow continued runs without duplicate work."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from design import ROOT,MODULUS,crt_residue,K

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('start_rank',type=int)
    ap.add_argument('stop_rank',type=int)
    ap.add_argument('lo',type=int)
    ap.add_argument('hi',type=int)
    ap.add_argument('--chunk',type=int,default=64)
    ap.add_argument('--cutoff',type=int,default=4001)
    ap.add_argument('--dense',type=int,default=251)
    ap.add_argument('--emit',type=int,default=13)
    args=ap.parse_args()
    out=ROOT/'runs'/args.tag
    out.mkdir(parents=True,exist_ok=True)
    order=np.argsort(np.load(ROOT/'scores.npy').ravel(),kind='stable')
    for j in range(args.start_rank,args.stop_rank,args.chunk):
        hit=out/f'{j}.hits'
        report=out/f'{j}.log'
        if report.exists(): continue
        batch=[]
        for idx in order[j:min(j+args.chunk,args.stop_rank)]:
            r=crt_residue(int(idx))
            t=(args.lo-r+MODULUS-1)//MODULUS
            c=(args.hi-r)//MODULUS+1-t
            if c>0: batch.append(f'{MODULUS} {r} {t} {c}\n')
        start=time.monotonic()
        with hit.open('w') as f:
            p=subprocess.run([str(ROOT/'scan'),str(args.cutoff),'14',str(args.dense),str(args.emit),'gmp'],
                             input=''.join(batch),text=True,stdout=f,stderr=subprocess.PIPE,check=True)
        elapsed=time.monotonic()-start
        report.write_text(p.stderr+f'seconds {elapsed:.4f}\n')
        for row in hit.read_text().splitlines():
            n,flags=map(int,row.split())
            if flags==(1<<14)-1:
                root=ROOT.parent.parent/'construction'
                path=out/f'fourteen-{n}.json'
                with path.open('w') as f:
                    q=subprocess.run([sys.executable,str(root/'whole.py'),str(n)],stdout=f,stderr=subprocess.PIPE,text=True,check=True)
                (out/f'fourteen-{n}.result').write_text(q.stderr)
                print('FOURTEEN',q.stderr,flush=True)
                if json.loads(q.stderr)['count_of_violations']==0:
                    print('VERIFIED WITNESS',n,flush=True)
                    return
        print(args.tag,j,p.stderr.split(' after_sieve ')[0].strip(),round(elapsed,2),flush=True)
if __name__=='__main__': main()
