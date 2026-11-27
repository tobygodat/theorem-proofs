"""Prove the 24 extra complete congruence covers after the exponent gcd transfer."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction
from math import prod
from pathlib import Path
from verify import prime_table,split,divisors,v

ROOT=Path(__file__).resolve().parent;T=55440;P=prime_table(200000)

@cache
def local(t):
    out=[]
    for p in P:
        if p<5:continue
        q=1
        while q*p<=2000000 and pow(2,t,q*p)==pow(3,t,q*p)==1:q*=p
        if q>1 or 5005%p==0:out.append((p,q))
    return out

def check(t,a,b,kind,r,s,d):
    A=a+3;B=b+2;minA=A+(t if a<9 else 0);minB=B+(t if b<6 else 0)
    if kind=='O':
        k=r;d0=2**min(v(k,2),minA)*3**min(v(k,3),minB);count=(1+min(v(k,2),minA))*(1+min(v(k,3),minB))
        for p,q in local(t):
            if 5005%p==0:q*=p
            residue=(5005*pow(2,A,q)*pow(3,B,q)-k)%q;e=v(residue or q,p)
            d0*=p**e;count*=e+1
            if 2*count>k+2:break
        assert d0*d0+k<1<<1000000 and 2*count>k+2
        return
    assert A% d==r%d and B%d==s%d and t%d==0
    k=5005*2**r*3**s;eps=((A-r)//d%2,(B-s)//d%2);m=2**eps[0]*3**eps[1]
    if kind=='G':
        assert r<=29 and s<=29
        if t//d%2:extra=min(split(d,mu) for mu in (2,3,6))
        else:extra=split(d,m)
        assert 16*(r+1)*(s+1)<<(len(divisors(d))+extra)>k+2
        return
    assert r<=minA and s<=minB and kind in ('C','A')
    D=1;count=16*(r+1)*(s+1)
    for p,q in local(t):
        if q==1:continue
        value=(pow(2,A-r,q)*pow(3,B-s,q)-1)%q;e=v(value or q,p)
        base=int(5005%p==0);count=count//(base+1)*(base+e+1);D*=p**e
    q=k*D*D;threshold=2*q+1;extra=0
    if kind=='A':
        extra=min(split(d,mu) for mu in (1,2,3,6)) if t//d%2 else split(d,m)
        threshold=16*(q+1)**2
    assert d*threshold.bit_length()+max(r,s)<=1000000
    assert count<<(len(divisors(d))+extra)>k+2

def main():
    inputs={tuple(map(int,l.split())) for l in (ROOT/'current.live').read_text().splitlines()}
    groups=defaultdict(lambda:defaultdict(set));kinds=Counter()
    for l in (ROOT/'tree.leaves').read_text().splitlines():
        i,j,t,a,b,kind,r,s,d=l.split();i,j,t,a,b,r,s,d=map(int,(i,j,t,a,b,r,s,d))
        assert (i,j) in inputs and (a%T,b%T)==(i,j) and t%T==0 and 0<=a<t and 0<=b<t
        check(t,a,b,kind,r,s,d);key=groups[i,j][t];assert (a,b) not in key;key.add((a,b));kinds[kind]+=1
    for stages in groups.values():
        prior={}
        for t,rows in sorted(stages.items()):
            assert all(t%u==0 for u in prior)
            assert all(all((a%u,b%u) not in pairs for u,pairs in prior.items()) for a,b in rows)
            prior[t]=rows
        assert sum(Fraction(len(rows)*T*T,t*t) for t,rows in stages.items())==1
    live=inputs-set(groups);assert len(inputs)==1852 and len(groups)==24
    (ROOT/'final.live').write_text(''.join(f'{a} {b}\n' for a,b in sorted(live)))
    print('independently verified original classes',len(groups),'leaves',dict(kinds),'remaining original classes',len(live))
if __name__=='__main__':main()
