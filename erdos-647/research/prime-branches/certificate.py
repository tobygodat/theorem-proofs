"""Generate or replay a complete, integer-only classification of one n."""
import argparse
from bisect import bisect_right
from functools import cache
from math import gcd, isqrt, prod
import json
from pathlib import Path
import sys

K = (1,2,3,4,5,6,8,9,10,12,18,20,24,120)
D = (1,2,3,4,5,6,16,9,10,12,18,100,96,9600)
B = 65521
PEAK_N = 780296143507862696557498656000
PEAK_TAU = 13271040


def require(test, why):
    if not test:
        raise ValueError(why)


@cache
def primes():
    a=bytearray(b'\x01')*(B+1)
    a[:2]=b'\x00\x00'
    for p in range(2,isqrt(B)+1):
        if a[p]:
            a[p*p::p]=bytes((B-p*p)//p+1)
    return [p for p in range(2,B+1) if a[p]]


def last_possible(n):
    # H1: tau(n-k)^6 * PEAK_N <= PEAK_TAU^6 * (n-k).
    lo,hi=0,n
    while hi-lo>1:
        k=(lo+hi)//2
        if (k+3)**6*PEAK_N <= PEAK_TAU**6*(n-k):
            lo=k
        else:
            hi=k
    return lo


def ambiguous(n, limit):
    """Yield the shifts needing exact factors and the small-prime divisor count."""
    powers=[1]
    while powers[-1]<=n:
        powers.append(powers[-1]*(B+1))
    for start in range(1,limit+1,65536):
        length=min(65536, limit+1-start)
        residual=list(range(n-start,n-start-length,-1))
        smooth_tau=[1]*length
        for p in primes():
            for j in range((n-start)%p,length,p):
                c=residual[j]//p
                e=1
                while c%p==0:
                    c//=p
                    e+=1
                residual[j]=c
                smooth_tau[j]*=e+1
        for j,(c,st) in enumerate(zip(residual,smooth_tau)):
            k=start+j
            max_count=st << (bisect_right(powers,c)-1)
            if max_count>k+2 or k<=24 or k==120:
                yield k,c,st


def proven_primes(tree):
    proven={2}
    for p in sorted(map(int,tree)):
        fs=tree[str(p)]
        require(p>2 and len(fs)==len({q for q,e,w in fs}), 'invalid Lucas factors')
        require(all(q in proven and isinstance(e,int) and e>=1 for q,e,w in fs),'unproved Lucas predecessor')
        require(prod(q**e for q,e,w in fs)==p-1, 'Lucas product')
        for q,e,w in fs:
            require(pow(w,p-1,p)==1 and gcd(pow(w,(p-1)//q,p)-1,p)==1,'Lucas order')
        proven.add(p)
    return proven


def make(n):
    # Only certificate discovery depends on the earlier local Pollard/Lucas code.
    # The checker below does not import its primality or factoring functions.
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'construction'))
    from certify import prime_powers, certify_prime
    doc={'n':n, 'cutoff':last_possible(n), 'pminus1':{}, 'rough_factors':{}}
    for k,c,_ in ambiguous(n,doc['cutoff']):
        fs=prime_powers(c)
        for p,_ in fs:
            certify_prime(p,doc['pminus1'])
        doc['rough_factors'][str(k)]=fs
    return doc


def check(doc):
    n=doc['n']
    require(isinstance(n,int) and n>10**22,'range')
    require(n%256==248 and n%27==0 and n%125 in (70,95) and n%(7*11*13)==0,'wrong branch')
    h=last_possible(n)
    require(doc['cutoff']==h,'tail cutoff')
    proven=proven_primes(doc['pminus1'])
    rows=doc['rough_factors']
    seen=set()
    bad=[]
    mandatory={}
    for k,c,st in ambiguous(n,h):
        seen.add(str(k))
        fs=rows[str(k)]
        require(len(fs)==len({p for p,e in fs}),'duplicate factor')
        require(all(p in proven and p>B and isinstance(e,int) and e>0 for p,e in fs),'rough prime')
        require(prod(p**e for p,e in fs)==c,'rough factorization')
        value=st*prod(e+1 for p,e in fs)
        if value>k+2:
            bad.append([k,value])
        if k in K:
            d=D[K.index(k)]
            # The checker has sieved all small primes. Recover a complete
            # factorization for the selected cofactor, including any <= B.
            q=(n-k)//d
            small=q//c
            require((n-k)%d==0 and q%c==0,'cofactor division')
            sf=[]
            for p in primes():
                if p*p>small:
                    break
                e=0
                while small%p==0:
                    small//=p
                    e+=1
                if e:
                    sf.append([p,e])
            if small!=1:
                require(small in primes(),'small cofactor')
                sf.append([small,1])
            factors=sf+fs
            require(prod(p**e for p,e in factors)==q,'whole cofactor product')
            mandatory[k]={'D':d,'q':q,'prime':sum(e for p,e in factors)==1,'factorization':factors}
    require(set(rows)==seen and set(mandatory)==set(K),'coverage')
    return {'n':n,'last_shift_requiring_H1_check':h,'exact_rough_factorizations':len(seen),
            'verified_primes_in_Lucas_table':len(proven)-1,
            'original_prime_cofactors':sum(mandatory[k]['prime'] for k in K[:-1]),
            'shift_120_prime':mandatory[120]['prime'],'violations':bad,'count':len(bad),
            'first_failure':bad[0][0] if bad else None,'compulsory':mandatory}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    a=p.add_mutually_exclusive_group(required=True)
    a.add_argument('--make',type=int)
    a.add_argument('--check',type=Path)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.make:
        if args.output is None:p.error('--make needs --output')
        doc=make(args.make)
        report=check(doc)
        args.output.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    else:
        report=check(json.loads(args.check.read_text()))
    print(json.dumps(report,separators=(',',':')))
