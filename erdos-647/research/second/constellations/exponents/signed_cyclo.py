"""Apply the mixed cyclotomic bound at negative as well as positive signed centers."""
from functools import cache
from math import gcd
from collections import defaultdict
from pathlib import Path
from signed import rays,T,ROOT
from verify import divisors,split,v

R,S=38,25
@cache
def setup(axis,x,t):
    w,f=(3,2) if axis=='A' else (2,3)
    shifts=[(r,s) for r in range(R+1) for s in range(S+1)];local=[]
    for p,m in rays.table(w,t):
        if p<5 or m==1:continue
        buckets=defaultdict(list);inv=pow(f,-x,m)
        for z,(r,s) in enumerate(shifts):
            y=(2**r)*(3**s)*inv%m;buckets[y%p].append((z,y))
        local.append((p,m,buckets))
    return shifts,local

@cache
def params(axis,x,t,e0):
    fs=(3 if axis=='A' else 2);states,local=setup(axis,x,t)
    score=[16*(r+1)*(s+1) for r,s in states];D=[1]*len(states)
    for p,m,table in local:
        y=pow(fs,e0,m)
        for z,l in table.get(y%p,()):
            ex=v((y-l)%m or m,p);b=int(5005%p==0);score[z]=score[z]//(b+1)*(b+ex+1);D[z]*=p**ex
    for (r,s),count,f in zip(states,score,D):
        h0,j=(r,s) if axis=='A' else (s,r);g=gcd(gcd(t,x-h0),e0-j);k=5005*2**r*3**s
        for d in divisors(g):
            q0=(x-h0)//d%2;other=(0,1) if t//d%2 else (((e0-j)//d%2),)
            ker=[(2**q0*3**v0 if axis=='A' else 2**v0*3**q0) for v0 in other]
            extra=min(split(d,m) for m in ker)
            if count<<(len(divisors(d))+extra)>k+2:return r,s,d,f
    return None

def main():
    for row in (ROOT/'signed-100.open').read_text().splitlines():
        axis,x,t,*es=row.split();x=int(x);t=int(t);roots=list(map(int,es));reps=[]
        with open(ROOT/f'signed-cl-{axis}-{x}.leaves','w') as f:
            for e in roots:
                cert=params(axis,x,t,e)
                if cert:f.write(' '.join(map(str,(e,*cert)))+'\n')
                else:reps.append(e)
        print(axis,x,'incoming',len(roots),'remaining',len(reps),flush=True)
        (ROOT/f'signed-cl-{axis}-{x}.live').write_text(''.join(f'{e}\n' for e in reps));setup.cache_clear();params.cache_clear()

if __name__=='__main__':main()
