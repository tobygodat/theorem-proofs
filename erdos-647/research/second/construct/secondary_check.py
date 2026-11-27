"""Compare both two-head modes to a six-row direct sieve for each branch and configuration."""
from itertools import islice
import math
import os
import subprocess
from design import ROOT
from lift_design import CORE
from rough_heads import rows
from score_real import primes_to
from supplement_check import check_form
from trade1536 import rays

def run(ex, rough):
    heads = (15,36) if rough else (36,15)
    if rough:
        lines = list(islice(rows(ex,1,10**24,2*10**24,(0,18)), 0, 18, 3))
        data = [(m,r,t,190073+j,(1,1)) for j,(c,m,r,t) in enumerate(lines)]
    else:
        points = list(islice(rays(ex,False,1,257,2003),0,162,27))
        data = [(m,r,(10**24-r)//m+123*j,190073+j,(1,p)) for j,(m,r,p) in enumerate(points)]
    text = ''.join(' '.join(map(str,(m,r,t,c,79,*ps)))+'\n' for m,r,t,c,ps in data)
    args = [str(ROOT/('roughheads' if rough else 'planted')),'193','503','0',str(ex)]
    env = dict(os.environ, PLANT_SHIFTS=','.join(map(str,heads)))
    z = subprocess.run(args, input=text, env=env, text=True, capture_output=True, check=True)
    actual = {int(n):int(mask) for n,mask in map(str.split,z.stdout.splitlines())}
    K = sorted(CORE+(ex,))
    expected = {}
    for m,r,t,c,ps in data:
        n0 = m*t+r
        mask = bytearray(c)
        for p in primes_to(503):
            if not m%p:
                continue
            roots = {h % p for h in (*K,*heads)}
            if 29 <= p <= 79:
                roots.add(0)
            for h in roots:
                s = (h-n0)*pow(m,-1,p) % p
                mask[s::p] = b'\1'*len(mask[s::p])
        for j,v in enumerate(mask):
            if v:
                continue
            n = n0+m*j
            if not rough and not all(check_form(n,h,tuple(primes_to(37))+(() if p==1 else (p,)))
                                     for h,p in zip(heads,ps)):
                continue
            expected[n] = sum(1<<b for b,h in enumerate(K) if check_form(n,h,(2,3,5,7)))
    assert actual == expected and actual
    print(ex, 'rough' if rough else 'prime', sum(c for m,r,t,c,ps in data),
          'survivors',len(actual),'maximum prime count',max(m.bit_count() for m in actual.values()), flush=True)

if __name__ == '__main__':
    for e in (56,120):
        run(e,False)
    for e in (16,56,120):
        run(e,True)
