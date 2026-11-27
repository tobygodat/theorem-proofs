"""Validate complete rough-survivor sets and mandatory-prime masks on independent short progressions."""
import json
import math
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
from design import ROOT
from prepare import MODULUS as COARSE,filename
from lift_design import CORE
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
from certify import primes_to,probable_prime

def run(extra,profile=None,collision=False):
    MODULUS=COARSE*(60 if "--fine" in sys.argv else 1)
    grid=ROOT/"fine"/f"{extra}-0.npz" if "--fine" in sys.argv else filename(extra,0)
    if '--variant' in sys.argv:
        i=int(sys.argv[sys.argv.index('--variant')+1]);grid=ROOT/'variants'/f'{extra}-{i}.npz'
        with np.load(grid) as z: MODULUS=int(z['modulus'][0])
    shifts=sorted(CORE+(extra,))
    indices=[0,2437,25942,48208]
    with np.load(grid) as a:
        rs=a['residues'][np.array(indices)%len(a['residues'])]
    if '--extended' in sys.argv:
        from extended_hunt import expanded,P
        with np.load(ROOT/'extended'/f'{extra}.npz') as z:
            b=z['base'];h=z['high'];m=int(z['base_modulus'][0]);MODULUS=m*P
            rs=[expanded(b[j],h[j,v:v+1],m)[0] for j,v in (divmod(x,h.shape[1]) for x in indices)]
    smooth_subset=None
    if '--smooth' in sys.argv:
        from smooth_subsets import ranked,shape,cr,write_bans,POOL
        ix=int(sys.argv[sys.argv.index('--smooth')+1]);smooth_subset=ranked(extra)[ix]
        qq,bb=shape(extra,smooth_subset);MODULUS=math.prod(qq);r=cr(qq,bb);rs=[r]*4
        profile=ROOT/f'probe-smooth-{extra}-{ix}.profile';write_bans(profile,extra,smooth_subset)
    sample=[(int(rv),(10**22-int(rv))//MODULUS+(45011*j if smooth_subset else 0),45003+j) for j,rv in enumerate(rs)]
    if extra==56 and not smooth_subset:
        t,r=divmod(77733076741658784646200,MODULUS)
        sample.append((r,t,1))
    text=''.join(f'{MODULUS} {r} {t} {count}\n' for r,t,count in sample)
    args=[str(ROOT/os.environ.get('SIEVE_BINARY','collision' if collision else 'generic')),'251' if profile else '193','251','0',str(extra)]
    custom={}
    if profile:
        args.append(str(profile))
        for line in profile.read_text().splitlines():
            p,qty,*rr=map(int,line.split());assert qty==len(rr);custom[p]=set(rr)
    ad=None
    if '--adic' in sys.argv:
        af=ROOT/'adic'/f'61-{extra}.txt';os.environ['ADIC_FILE']=str(af)
        raw=list(map(int,af.read_text().split()));ad=(*raw[:3],set(raw[4:]));assert raw[3]==len(ad[3])
    q=subprocess.run(args,input=text,stdout=subprocess.PIPE,stderr=subprocess.PIPE,cwd=ROOT,text=True,check=True)
    got={int(n):int(v) for n,v in map(str.split,q.stdout.splitlines())}
    expect={}
    ps=[p for p in primes_to(251) if MODULUS%p]
    for r,start,count in sample:
        base=MODULUS*start+r
        mask=bytearray(count)
        for p in ps:
            inv=pow(MODULUS,-1,p)
            banned=set(k%p for k in shifts)
            if p in custom:banned.update(r for r in range(p) if r not in custom[p])
            for k in banned:
                begin=((k-base)*inv)%p
                if begin<count: mask[begin::p]=b'\1'*len(mask[begin::p])
        gates={}
        if collision:
            B=int(os.getenv('COLLISION_BOUND','251'));allow=int(os.getenv('ALLOW_COLLISIONS','0'))
            qs=[p for p in primes_to(B) if MODULUS%p]
            for k in range(1,128):
                if k in shifts:continue
                d=math.gcd(MODULUS,r-k);v=d;dt=1
                for p in primes_to(37):
                    e=0
                    while v%p==0:e+=1;v//=p
                    dt*=e+1
                g=[j for j in range(1,4) if (dt<<j)>k+2 or ((dt<<(j+1))>k+2 and d*d*B**(j+1)<=base-128)]
                if g:gates[k]=min(g)
        for t,b in enumerate(mask):
            if b: continue
            n=base+MODULUS*t
            if ad and ((n-ad[1])//ad[0])%ad[2] not in ad[3]:continue
            if collision:
                failures=sum(sum((n-k)%p==0 for p in qs)>=needed for k,needed in gates.items())
                if failures>allow:continue
            flags=0
            for i,k in enumerate(shifts):
                c=n-k;dt=1
                for v in (2,3,5,7):
                    if k%v: continue
                    e=0
                    while c%v==0: c//=v;e+=1
                    dt*=e+1
                if 2*dt<=k+2 and probable_prime(c): flags|=1<<i
            expect[n]=flags
    if smooth_subset:
        assert all(tuple(p for p in POOL if n%p==0)[:4]==smooth_subset for n in got)
    assert got==expect,(set(got)^set(expect),[(n,got.get(n),v) for n,v in expect.items() if got.get(n)!=v][:5])
    return dict(extra=extra,modulus=MODULUS,maximum_sample_residue=max(v[0] for v in sample),indices=sum(q[-1] for q in sample),rough_survivors=len(got),primality_masks=len(expect),
                known_fourteen=got.get(77733076741658784646200)==16383)
if __name__=='__main__':
    with_profile='--profile' in sys.argv
    from profiles import profile_file
    for x in (16,56,120): print(json.dumps(run(x,profile_file(0,x,.2) if with_profile else None,'--collision' in sys.argv)))
