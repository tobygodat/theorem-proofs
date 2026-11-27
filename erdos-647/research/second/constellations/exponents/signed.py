"""Exclude whole intervals of signed profinite exponent coordinates where possible."""
from collections import Counter
from functools import cache
from pathlib import Path
from verify import prime_table,v
from rays import table
import rays

ROOT=Path(__file__).resolve().parent;T=55440;H=1000
rays.PRIMES=prime_table(200000)
INIT=[0]+[(v(k,2)+1)*(v(k,3)+1) for k in range(1,H+1)]
BASE=[1]+[2**v(k,2)*3**v(k,3) for k in range(1,H+1)]

@cache
def tables(axis,x,t):
    w,b=(3,2) if axis=='A' else (2,3);out=[]
    for p,q in table(w,t):
        if p<5:continue
        mod=q*(p if 5005%p==0 else 1)
        if mod>1:out.append((p,mod,5005*pow(b,x,mod)%mod))
    return out

def direct(axis,x,t,e):
    tau=INIT.copy();D=BASE.copy();base=3 if axis=='A' else 2
    for p,mod,c in tables(axis,x,t):
        res=c*pow(base,e,mod)%mod
        for k in range(res%p or p,H+1,p):
            f=v((res-k)%mod or mod,p);tau[k]*=f+1;D[k]*=p**f
            if 2*tau[k]>k+2:return k,D[k]
    return None

def main():
    from sys import argv
    bound=int(argv[1]);prefix=f'signed-{bound}';live0=[tuple(map(int,l.split())) for l in (ROOT/'final.live').read_text().splitlines()]
    periods=[T]
    for q in (13,3,2,5,7,11,17,19,23,29):periods.append(periods[-1]*q)
    with (ROOT/(prefix+'.leaves')).open('w') as f,(ROOT/(prefix+'.open')).open('w') as o:
        for axis in ('A','B'):
            unresolved=[];stats=Counter()
            for x in range(-bound,bound+1):
                pairs=[(a+3,b+2) for a,b in live0];seeds={y%T for xx,y in (pairs if axis=='A' else ((b,a) for a,b in pairs)) if (xx-x)%T==0}
                if not seeds:continue
                alive=sorted(seeds);prev=T
                for t in periods:
                    if len(alive)*(t//prev)>1800:break
                    nxt=[]
                    for orig in alive:
                        for e in range(orig,t,prev):
                            c=direct(axis,x,t,e)
                            if c:f.write(f'{axis} {x} {t} {e} {c[0]} {c[1]}\n');stats[t]+=1
                            else:nxt.append(e)
                    alive=nxt;prev=t
                    if not alive:break
                if alive:
                    unresolved.append((x,prev,len(alive)));o.write(f'{axis} {x} {prev} '+' '.join(map(str,alive))+'\n')
                tables.cache_clear()
            print(axis,'unresolved',unresolved,'closed leaves',dict(stats),flush=True)
if __name__=='__main__':main()
