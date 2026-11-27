"""Periodically cover the two translated prime-sharing families."""
from collections import Counter
from math import isqrt
from pathlib import Path
import argparse
import gzip
import json
import sys
from transfer import K

M=360360


def family(name):
    if name=='dyadic':return (1<<60),1,8,K+(120,)
    if name=='ternary':return 3**60,2,-9,K
    raise ValueError(name)


def branch(n):
    if n%16==0:return 16
    r=n%128
    return r if r in (56,120) else 0


def prepare(period,bound,G,mult,offset,shifts):
    full=(1<<period)-1
    tables=[]
    for p in range(17,bound+1):
        if any(p%d==0 for d in range(2,isqrt(p)+1)) or pow(G,period,p)!=1:
            continue
        masks=[0]*p
        inverse=pow(G,-1,p)
        walk=1
        for a in range(period):
            for k in shifts:masks[(mult*k+offset)*walk%p]|=1<<a
            walk=walk*inverse%p
            if walk==1:break
        length=a+1
        rep=full//((1<<length)-1)
        tables.append((length,p,[full^(m*rep) for m in masks]))
    tables.sort()
    return full,tables


def run(files,period,bound,emit,limit,name,word_file):
    G,mult,offset,shifts=family(name)
    full,tables=prepare(period,bound,G,mult,offset,shifts)
    seeds={int(line.split()[0]) for file in files for line in Path(file).read_text().splitlines()}
    stop=Counter()
    remaining=[]
    inverse=[]
    emitted=0
    words=gzip.open(word_file,'wt') if word_file else None
    for n in sorted(seeds):
        if n%M or n<=10**22:raise ValueError('out-of-domain seed')
        c=mult*n+offset
        lower=c
        while lower%G==0:
            lower//=G
            if (lower-offset)//mult>10**22:inverse.append((n,(lower-offset)//mult))
        live=full
        if name=='ternary' and period%16==0:
            ok=sum(1<<r for r in range(16) if branch(((c*pow(G,r,256)-offset)%256)//mult))
            live=ok*(full//65535)
        for order,p,tab in tables:
            live&=tab[c%p]
            if not live:
                stop[p]+=1
                break
        if not live:continue
        remaining.append([n,live.bit_count()])
        if words:words.write(f'{n} {live:x}\n')
        if emit:
            for t in range(1,limit+1):
                if (live>>(t%period))&1:
                    print((c*G**t-offset)//mult)
                    emitted+=1
    if words:words.close()
    doc={'family':name,'initial_seeds':len(seeds),'period':period,'prime_bound':bound,'number_of_primes':len(tables),
         'period_primes':[p for o,p,t in tables],'entire_positive_rays_excluded':sum(stop.values()),
         'partially_open_rays':remaining,'surviving_period_residues':sum(v for n,v in remaining),
         'exclusion_completing_prime':dict(stop),'integral_inverse_images_above_1e22':inverse,
         'finite_horizon_if_emitting':limit if emit else None,'integers_emitted':emitted}
    print(json.dumps(doc,indent=2),file=sys.stderr if emit else sys.stdout)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('files',nargs='+')
    a.add_argument('--family',choices=('dyadic','ternary'),default='dyadic')
    a.add_argument('--period',type=int,default=27720)
    a.add_argument('--bound',type=int,default=1999)
    a.add_argument('--masks')
    a.add_argument('--emit',type=int,default=0)
    opt=a.parse_args()
    run(opt.files,opt.period,opt.bound,opt.emit>0,opt.emit,opt.family,opt.masks)
