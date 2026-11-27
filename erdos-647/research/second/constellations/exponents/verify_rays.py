"""Check the complete ray covers from local divisions and exact cyclotomic values."""
from collections import Counter,defaultdict
from fractions import Fraction
from functools import cache
from math import gcd,isqrt,lcm,prod
from pathlib import Path
from verify import divisors,prime_table,split,v

ROOT=Path(__file__).resolve().parent
P=prime_table(50000);S=(2,3,5,7,11,13)

@cache
def factor(n):
    out={}
    for p in P:
        if p>n//p:break
        if n%p==0:
            e=v(n,p);out[p]=e;n//=p**e
    if n>1:
        # For ordinary leaves all factors have been supplied by the finite table.
        assert n in P
        out[n]=1
    return out

@cache
def polys(w,h):return (w**h-1)//prod(polys(w,f) for f in divisors(h) if f<h)

@cache
def fixed(w,d):
    known=Counter();other=[];extra=1
    for h in divisors(d):
        z=polys(w,h)
        for p in P:
            if z%p==0:
                e=v(z,p);known[p]+=e;z//=p**e
            if z==1:break
        if z>1:
            assert all(gcd(z,r)==1 for r in other)
            other.append(z);score=2
            if any(pow(b,z-1,z)!=1 for b in (2,3,5)):score=3 if isqrt(z)**2==z else 4
            extra*=score
    assert (w**d-1)==prod(p**e for p,e in known.items())*prod(other)
    return known,extra

def cs(k,w,d):
    known,more=fixed(w,d);fa=Counter(known)
    for p in S:fa[p]+=v(k,p)
    assert prod(p**v(k,p) for p in S)==k
    return prod(e+1 for e in fa.values())*more

def check(line,mode):
    vals=line.split(); tag,m,w,t,r=map(int,vals[:5]);kind=vals[5];fields=list(map(int,vals[6:]));assert 0<=r<t
    cutoff=900000
    if isinstance(mode,tuple):
        mm,ww,cutoff=mode;assert (m,w)==(mm,ww)
    elif mode=='a':assert (m,w)==(5005*2**(tag+3),3)
    elif mode=='b':assert (m,w)==(5005*3**(tag+2),2)
    else:assert (m,w)==(5005*2**max(tag,0)*3**max(-tag,0),6)
    if kind=='O':
        k,D=fields;fac=factor(D);assert 2*prod(e+1 for e in fac.values())>k+2 and (D*D+k).bit_length()<=cutoff
        rest=D
        for p in (2,3):
            if w%p==0:
                f=p**v(D,p);assert k%f==0 and v(D,p)<=cutoff;rest//=f
        assert (m*pow(w,r,rest)-k)%rest==0 and (m*pow(w,t,rest)-m)%rest==0
    elif kind=='C':
        j,d,use=fields;k=m*w**j;D=w**d-1;assert t%d==(r-j)%d==0
        m0=prod(p for p in (2,3) if v(w,p)%2)
        parities=(0,1) if t//d%2 else (((r-j)//d%2),)
        extra=min(split(d,m0 if v0 else 1) for v0 in parities) if use else 0
        assert cs(k,w,d)<<(len(divisors(d))+extra)>k+2
        q=k*D*D;bound=16*(q+1)**2 if use else 2*q+1
        assert (cutoff-j)//d>=bound.bit_length()
    elif kind=='F':
        i,j,d,use,D=fields;A=tag+3;k=5005*2**i*3**j;assert A>=i and (A-i)%d==(r-j)%d==t%d==0
        assert gcd(D,6)==1 and (pow(2,A-i,D)*pow(3,r-j,D)-1)%D==0 and pow(3,t,D)==1
        fac=Counter(factor(D));fac.update({p:v(k,p) for p in S})
        parities=(0,1) if t//d%2 else (((r-j)//d%2),)
        extra=min(split(d,2**(((A-i)//d)%2)*3**v0) for v0 in parities) if use else 0
        assert prod(e+1 for e in fac.values())<<(len(divisors(d))+extra)>k+2
        q=k*D*D;bound=16*(q+1)**2 if use else 2*q+1;emin=r+t*max(0,(cutoff-r+t-1)//t)
        assert (emin-j)//d>=bound.bit_length()
    else:raise ValueError(kind)
    return tag,t,r,kind

def main():
    runs={'a':['rays-a-0-24.leaves','rays-a-25-100.leaves'], 'b':['rays-b-0-48.leaves'], 'diag':['rays-diag--24-24.leaves']}
    for mode,files in runs.items():
        groups=defaultdict(lambda:defaultdict(set));counts=Counter()
        for name in files+(['rays-hard-60.leaves','slice-60.leaves'] if mode=='a' else []):
            for line in (ROOT/name).read_text().splitlines():
                i=int(line.split()[0]);
                if mode=='a' and (i in (18,66,78) or (i==60 and name in files)):continue
                i,t,r,kind=check(line,mode);arr=groups[i][t];assert r not in arr;arr.add(r);counts[kind]+=1
        for i,stages in groups.items():
            earlier={}
            for t,rows in sorted(stages.items()):
                assert all(t%u==0 for u in earlier)
                assert all(all(r%u not in reps for u,reps in earlier.items()) for r in rows)
                earlier[t]=rows
            assert sum(Fraction(len(rows),t) for t,rows in stages.items())==1
        expected=({'a':set(range(101))-{18,66,78},'b':set(range(49)),'diag':set(range(-24,25))})[mode]
        assert set(groups)==expected
        print(mode,'complete rays',len(groups),'certificates',dict(counts))

if __name__=='__main__':main()
