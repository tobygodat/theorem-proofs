"""Independently reproduce the complete additional-prime sieve and all original primality masks."""
from collections import defaultdict
import json
import os
import subprocess
from design import ROOT,WHEEL
from lift_design import CORE
from prepare import MODULUS
from score_real import primes_to
from certify import probable_prime
P=(2,3,5,7,11,13)+WHEEL

def check_form(n,k,pool):
    m=n-k;t=1
    for p in pool:
        e=0
        while m%p==0:m//=p;e+=1
        t*=e+1
    return (2*t<=k+2) and probable_prime(m)

def main():
    groups=defaultdict(list)
    for line in (ROOT/'supplementary.jsonl').read_text().splitlines():
        v=json.loads(line);groups[v['ex'],v['k']].append(v['r'])
    for ex,h in ((16,360),(56,36),(120,28)):
        K=sorted(CORE+(ex,));rs=groups[ex,h];rows=[];expect={}
        for j in range(4):
            r=rs[(j*1777)%len(rs)];start=(10**23-r)//MODULUS+53777*j;count=63733+j
            rows.append(f'{MODULUS} {r} {start} {count}\n')
            base=r+MODULUS*start;mask=bytearray(count)
            for p in primes_to(503):
                if MODULUS%p==0:continue
                ip=pow(MODULUS,-1,p)
                for k in K+[h]:
                    b=(k-base)*ip%p
                    mask[b::p]=b'\1'*len(mask[b::p])
            for i,g in enumerate(mask):
                if g:continue
                n=base+MODULUS*i
                if check_form(n,h,P):
                    expect[n]=sum(1<<j for j,k in enumerate(K) if check_form(n,k,(2,3,5,7)))
        env=os.environ.copy();env.update(EXTRA_SHIFT=str(h),PACK_THROUGH='251')
        q=subprocess.run([str(ROOT/'supplement'),'401','503','0',str(ex)],input=''.join(rows),env=env,capture_output=True,text=True,check=True)
        got={int(n):int(m) for n,m in map(str.split,q.stdout.splitlines())}
        assert got==expect,(ex,h,set(got)^set(expect))
        print(ex,h,sum(63733+j for j in range(4)),len(got),q.stderr.strip(),flush=True)
if __name__=='__main__':main()
