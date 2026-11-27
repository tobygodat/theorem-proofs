"""Search ranked CRT classes in three branches, with whole-integer certification for every 14-prime tuple."""
import argparse
import json
import math
import os
import subprocess
import sys
import time
import numpy as np
from design import ROOT,WHEEL,ALLOWED,SHAPE
from prepare import MODULUS,filename

def old_classes():
    scores=np.load(ROOT/'scores.npy').ravel()
    first=np.argsort(scores,kind='stable')[:120_000]
    ran=np.zeros(len(scores),dtype=bool);ran[first]=True
    return ran

def drop_old(rs,ran):
    indices=[]
    for p,al in zip(WHEEL,ALLOWED):
        lut=np.full(p,-1)
        lut[np.array(al)]=np.arange(len(al))
        inds=lut[rs%p]
        assert np.all(inds>=0)
        indices.append(inds)
    return rs[~ran[np.ravel_multi_index(tuple(indices),SHAPE)]]

def batchrun(base,rows,extra,early,deep,emit,profile=None):
    done=base.with_suffix('.log')
    if done.exists(): return
    hits=base.with_suffix('.hits')
    tic=time.monotonic()
    # Input is a regular file. Large batches may otherwise fill the stdout pipe
    # before the Python writer finishes feeding all progression descriptions.
    infile=base.with_suffix('.input')
    infile.write_text(''.join(rows))
    with infile.open() as feed, hits.open('w',buffering=1) as stream:
        proc=subprocess.Popen([str(ROOT/os.environ.get('SIEVE_BINARY','generic')),str(early),str(deep),str(emit),str(extra)]+([str(profile)] if profile else []),stdin=feed,stdout=subprocess.PIPE,stderr=subprocess.PIPE,cwd=ROOT,text=True)
        for line in proc.stdout:
            stream.write(line)
            n,mask=map(int,line.split())
            if mask!=16383: continue
            dest=base.parent/f'fourteen-{n}.json'
            with dest.open('w') as cert:
                verdict=subprocess.run([sys.executable,str(ROOT.parent.parent/'construction'/'whole.py'),str(n)],stdout=cert,stderr=subprocess.PIPE,text=True,check=True)
            dest.with_suffix('.result').write_text(verdict.stderr)
            r=json.loads(verdict.stderr)
            print('FOURTEEN',n,extra,r['count_of_violations'],r['max_tau_minus_k_among_violations'],flush=True)
            if r['count_of_violations']==0:
                (ROOT/'WITNESS.txt').write_text(f'{n} {dest}\n')
                proc.terminate()
                raise SystemExit(f'VERIFIED WITNESS {n}')
        err=proc.stderr.read()
        if proc.wait()!=0: raise RuntimeError(err)
    infile.unlink()
    elapsed=time.monotonic()-tic
    done.write_text(err+f'rows {len(rows)} seconds {elapsed:.6f}\n')
    print(base.name,err.strip(),round(elapsed,2),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('tag');p.add_argument('begin',type=int);p.add_argument('end',type=int)
    p.add_argument('lo',type=int);p.add_argument('hi',type=int)
    p.add_argument('--branches',type=int,nargs='+',default=[120,56,16])
    p.add_argument('--keep',type=int,default=65_536)
    p.add_argument('--emit',type=int,default=12)
    p.add_argument('--early',type=int,default=401);p.add_argument('--deep',type=int,default=12007)
    p.add_argument('--profile',type=float)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--variant',action='store_true')
    p.add_argument('--adic',action='store_true')
    p.add_argument('--batch',type=int,default=40_000_000_000)
    args=p.parse_args()
    where=ROOT/'runs'/args.tag;where.mkdir(exist_ok=True,parents=True)
    already=old_classes()
    for i in range(args.begin,args.end):
        for extra in args.branches:
            f=(ROOT/'variants'/f'{extra}-{i}.npz') if args.variant else (ROOT/'fine'/f'{extra}-{i}.npz') if args.fine else filename(extra,i)
            M=60*MODULUS if args.fine else MODULUS
            while not f.exists(): time.sleep(1)
            with np.load(f) as d:
                rs=d['residues'][:args.keep]
                small=None if args.fine or args.variant else tuple(map(int,d['small']))
                if args.variant: M=int(d['modulus'][0])
            if small is not None and extra==16 and small[0]%64==0 and small[1:]==(0,0,0) and args.hi<=5*10**24:
                rs=drop_old(rs,already)
            profile=None
            if args.adic:os.environ['ADIC_FILE']=str(ROOT/'adic'/f'{i}-{extra}.txt')
            if args.profile:
                from profiles import profile_file
                profile=profile_file(i,extra,args.profile)
                while not profile.exists(): time.sleep(.5)
            step=max(1,args.batch//max(1,math.ceil((args.hi-args.lo+1)/M)))
            for j in range(0,len(rs),step):
                rows=[]
                for v in rs[j:j+step]:
                    r=int(v)
                    s=(args.lo-r+M-1)//M
                    c=(args.hi-r)//M+1-s
                    if c>0: rows.append(f'{M} {r} {s} {c}\n')
                if rows: batchrun(where/f'{i}-{extra}-{j}',rows,extra,args.early,args.deep,args.emit,profile)
    (where/'COMPLETE').write_text('finished\n')
if __name__=='__main__':
    main()
