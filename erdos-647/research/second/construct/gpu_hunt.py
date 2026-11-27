"""Run the Metal sieve over a disjoint rank slice and immediately check all 14-prime hits."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from design import ROOT,MODULUS,crt_residue


def main():
    p=argparse.ArgumentParser()
    p.add_argument('tag');p.add_argument('begin',type=int);p.add_argument('end',type=int)
    p.add_argument('lo',type=int);p.add_argument('hi',type=int)
    p.add_argument('--max-points',type=int,default=30_000_000_000)
    p.add_argument('--emit',type=int,default=12)
    p.add_argument('--skip-early',action='store_true')
    p.add_argument('--early',type=int,default=401);p.add_argument('--deep',type=int,default=12007)
    args=p.parse_args()
    where=ROOT/'runs'/args.tag;where.mkdir(parents=True,exist_ok=True)
    order=np.argsort(np.load(ROOT/'scores.npy').ravel(),kind='stable')
    rows=[]; points=0; start_rank=args.begin
    def flush():
        base=where/str(start_rank); done=base.with_suffix('.log')
        if done.exists(): return
        hit=base.with_suffix('.hits')
        t0=time.monotonic()
        with hit.open('w',buffering=1) as f:
            proc=subprocess.Popen([str(ROOT/'gpu_scan'),str(args.early),str(args.deep),str(args.emit)],
                                  stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,cwd=ROOT)
            # Only write bounded batches. Output is rare and fits the stdout pipe
            # while the short input is delivered, then each hit is handled live.
            proc.stdin.write(''.join(rows));proc.stdin.close()
            for line in proc.stdout:
                f.write(line)
                n,flags=map(int,line.split())
                if flags==16383:
                    path=where/f'fourteen-{n}.json'
                    os.kill(proc.pid,19) if sys.platform=='linux' else None
                    with path.open('w') as cert:
                        q=subprocess.run([sys.executable,str(ROOT.parent.parent/'construction'/'whole.py'),str(n)],
                                         stdout=cert,stderr=subprocess.PIPE,text=True,check=True)
                    if sys.platform=='linux':
                        import signal
                        os.kill(proc.pid,signal.SIGCONT)
                    (where/f'fourteen-{n}.result').write_text(q.stderr)
                    d=json.loads(q.stderr)
                    print('FOURTEEN',n,'violations',d['count_of_violations'],'excess',d['max_tau_minus_k_among_violations'],flush=True)
                    if d['count_of_violations']==0:
                        proc.terminate()
                        raise SystemExit(f'VERIFIED WITNESS {n}')
            err=proc.stderr.read()
            if proc.wait()!=0: raise RuntimeError(err)
        duration=time.monotonic()-t0
        done.write_text(err+f'start_rank {start_rank} rows {len(rows)} seconds {duration:.6f}\n')
        print(start_rank,err.strip(),round(duration,2),flush=True)
    for rank in range(args.begin,args.end):
        lo=args.lo
        if args.skip_early and rank<16384: lo=max(lo,2500000000000000000000001)
        r=crt_residue(int(order[rank]))
        t=(lo-r+MODULUS-1)//MODULUS
        count=(args.hi-r)//MODULUS+1-t
        if count>0:
            rows.append(f'{MODULUS} {r} {t} {count}\n')
            points+=count
        if points>=args.max_points or rank==args.end-1:
            if rows: flush()
            rows=[];points=0;start_rank=rank+1

if __name__=='__main__': main()
