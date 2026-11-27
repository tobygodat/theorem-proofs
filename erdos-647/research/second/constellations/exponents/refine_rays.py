"""Test independent refinements with ray, two-exponent, and split-order certificates."""
from collections import Counter
from pathlib import Path
from functools import cache
from math import gcd
import double_orders as do
import rays,slices
from verify import prime_table

T=4410806400
rays.order_table(3)
rays.PRIMES=prime_table(400000);rays.H=2400

@cache
def test(a,t,r):
    m,w=rays.params('a',a)
    o=rays.ordinary(m,w,t,r)
    if o:return ('O',*o)
    s=do.switch(m,w,t,r)
    if s:return ('V',*s)
    h=slices.switched(a+3,t,r)
    if h:return ('F',*h)
    return None

def run(a,root,live,mults,out):
    for q in mults:
        nxt=[]
        for r in live:
            leaves=[]
            for x in range(r,root*q,root):
                s=test(a,root*q,x)
                if not s:break
                leaves.append((x,s))
            if len(leaves)!=q:nxt.append(r);continue
            for x,s in leaves:out.write(' '.join(map(str,(a,root*q,x,*s)))+'\n')
        live=nxt
        print(a,root,q,'remaining',len(live),flush=True)
        slices.setup.cache_clear()
        if not live:break
    return live

def main():
    for a in (66,78):
        r0=[int(x) for x in Path(f'eventual-{a}.live').read_text().splitlines()]
        with open(f'refine-{a}.leaves','w') as out:
            live=run(a,T,r0,(1,2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53),out)
        Path(f'refine-{a}.live').write_text(''.join(f'{r}\n' for r in live))

if __name__=='__main__':main()
