"""Exhaust the fixed-period cyclotomic shifts, without a search cutoff on r or s."""
from collections import Counter
from functools import cache
from math import gcd,prod
from pathlib import Path
from verify import divisors,prime_table,split,v

T=55440
G=gcd(2**T-1,3**T-1)
P=tuple(p for p in prime_table(400000) if G%p==0)
TG=prod(v(G,p)+1 for p in P)
DS=divisors(T)
TD={d:len(divisors(d)) for d in DS}
MAX={d:TD[d]+split(d,1) for d in DS}
root=Path(__file__).resolve().parent

@cache
def kt(D):return prod(v(D,p)+1+int(5005%p==0) for p in P)

@cache
def possibilities(g,a,b):
    choices=[]
    for d in divisors(g):
        mset=(1,2,3,6) if (T//d)%2 else (2**((a//d)%2)*3**((b//d)%2),)
        choices.append((d,TD[d],min(split(d,m) for m in mset)))
    return sorted(choices,key=lambda c:-sum(c[1:]))

def main():
    limit=(16*TG)<<MAX[T]
    rmax=next(r-1 for r in range(1,500) if 5005*2**r>(r+1)*limit)
    smax=next(s-1 for s in range(1,500) if 5005*3**s>(s+1)*limit)
    shifts=[(r,s,2**r*3**s,5005*2**r*3**s+2,(r+1)*(s+1)) for r in range(rmax+1) for s in range(smax+1) if (5005*2**r*3**s+2)<limit*(r+1)*(s+1)]
    print('absolute exponent bounds',rmax,smax,'potential shifts',len(shifts),flush=True)
    rows=[[] for _ in range(rmax+1)]
    for r,s,twothree,k,t in shifts:rows[r].append((s,twothree,k,t))
    live=[];closed=[];hi=Counter()
    for line in (root/'aurif.live').read_text().splitlines():
        a,b=map(int,line.split());A=a+3; B=b+2; minA=A+(T if a<9 else 0);minB=B+(T if b<6 else 0)
        y=pow(2,A,G)*pow(3,B,G)%G
        best=None
        for r,row in enumerate(rows[:minA+1]):
            g0=gcd(T,A-r);upper=(16*TG)<<MAX[g0]
            for s,u,k,t in row:
                if s>minB or k>=t*upper:break
                g=gcd(g0,B-s)
                if k>=t*((16*TG)<<MAX[g]):continue
                D=gcd(y-u,G);vkt=t*kt(D)
                if k>=vkt<<MAX[g]:continue
                for d,base,extra in possibilities(g,(A-r)%(2*g),(B-s)%(2*g)):
                    for use,exponent in ((0,base),(1,base+extra)):
                        if vkt<<exponent<=k:continue
                        c=(k-2)*D*D
                        threshold=(16*(c+1)**2 if use else 2*c+1).bit_length()*d+max(r,s)
                        cert=(threshold,r,s,d,use)
                        if best is None or cert<best:best=cert
                if best is not None and best[0]<=1000000:break
            if best is not None and best[0]<=1000000:break
        if best is None:live.append((a,b))
        else:closed.append((a,b,*best));hi[best[0]>1000000]+=1
    print('extra closures',len(closed),'threshold over one million',hi[True],'maximum',max((v[2] for v in closed),default=0),'remain',len(live))
    (root/'complete.live').write_text(''.join(f'{a} {b}\n' for a,b in live));(root/'complete.leaves').write_text(''.join(' '.join(map(str,l))+'\n' for l in closed))

if __name__=='__main__':main()
