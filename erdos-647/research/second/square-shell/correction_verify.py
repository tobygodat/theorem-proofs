"""Independent enumeration by prime-exponent partitions and sixth powers modulo 360360."""
from argparse import ArgumentParser
from itertools import count
from math import gcd, isqrt, prod
from pathlib import Path

M = 360360
SMALL = {3,5,7,11,13}
ROUGH = (17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101)


def iroot(n,e):
    a,b = 0, 1 << ((n.bit_length()+e-1)//e)
    while a<b:
        m=(a+b+1)//2
        if m**e<=n:
            a=m
        else:
            b=m-1
    return a


def factor(n):
    result = {}
    p=2
    while p*p<=n:
        while n%p==0:
            result[p]=result.get(p,0)+1
            n//=p
        p=3 if p==2 else p+2
    if n>1:
        result[n]=1
    return result


def partitions(bound):
    # For nonincreasing exponents the least product assigns them to increasing primes.
    def visit(i,cap,minimum,es,mult):
        yield minimum,tuple(es),mult
        for e in range(1,cap+1):
            v=minimum*ROUGH[i]**e
            if v>bound:
                break
            yield from visit(i+1,e,v,es+[e],mult*(6*e+1))
    return sorted(visit(0,bound.bit_length(),1,[],1))


def main(exponent,expected,sieve=False):
    bound=10**exponent
    shapes=partitions(iroot(bound,3))
    sixth={pow(r,6,M) for r in range(M) if gcd(r,M)==1}
    assert len(sixth)==20
    accepted=set()
    inspected=0
    coarse=0
    max_rough=0
    closed=[]
    blocked=0
    failures={}
    primes=[p for p in range(2,4094) if all(p%i for i in range(2,isqrt(p)+1))]
    offsets=[k for k in range(1,65) if 4*prod(e+1 for e in factor(gcd(k,M)).values())>k+2]
    def uniform_block(b,d,minimum,tau):
        smallest=max(1024,b**8*(d*minimum)**3)
        for p in primes:
            if p<=13 or p>997: continue
            g=pow(d,6,p)*pow(b,16,p)%p
            forbidden={k%p for k in offsets if (p*gcd(k,M))**2<smallest**2-k}
            if all((g*pow(x,6,p)+tau-2)%p in forbidden
                   for x in range(p) if x or b%p):
                return True
        return False
    def failing_shift(n):
        for k in range(1,193):
            m=n-k
            total=1
            for p in primes:
                e=0
                while m%p==0:
                    m//=p
                    e+=1
                total*=e+1
                if total*(1+(m>1))>k+2: return k
                if p*p>m: break
        return None
    for b in range(1,iroot(bound,8)+1,2):
        bf=factor(b)
        if any(e!=1 for e in bf.values()): continue
        cap=iroot(bound//b**8,3)
        support=sorted(SMALL|set(bf))
        def visit(i,d,local):
            nonlocal coarse,inspected,max_rough,blocked
            if i<len(support):
                p=support[i]
                v=d
                for e in count():
                    if v>cap: break
                    if p==3 and ((e>0 or p in bf) != (len(bf)%2==1)):
                        v*=p
                        continue
                    z=6*e+1+16*(p in bf)
                    if gcd(z,2145)==1: visit(i+1,v,local*z)
                    v*=p
                return
            rcap=cap//d
            coefficient=(pow(d,6,M)*pow(b,16,M))%M
            residues={(2-coefficient*x)%M for x in sixth}
            for minimum,es,mult in shapes:
                if minimum>rcap: break
                tau=local*mult
                if tau%M not in residues: continue
                coarse+=1
                if sieve and es and uniform_block(b,d,minimum,tau):
                    blocked+=1
                    continue
                if not es:
                    candidates=(1,)
                elif es[0]>=2:
                    qmax=iroot(rcap,es[0])
                    candidates=(r for q in range(17,qmax+1,2)
                                if all(q%i for i in range(2,isqrt(q)+1))
                                for r in range(q**es[0],rcap+1,2*q**es[0]))
                else:
                    max_rough=max(max_rough,rcap)
                    candidates=range(17,rcap+1,2)
                for r in candidates:
                    inspected+=1
                    if gcd(r,M*b)!=1 or (coefficient*pow(r,6,M)+tau-2)%M: continue
                    if tuple(sorted(factor(r).values(),reverse=True))!=es: continue
                    a=d*r
                    D=a**3*b**8
                    if D<1024: continue
                    n=D*D+tau-2
                    df={p:3*e for p,e in factor(a).items()}
                    for p in bf: df[p]=df.get(p,0)+8
                    assert n%M==0 and D==prod(p**e for p,e in df.items())
                    assert tau==prod(2*e+1 for e in df.values())
                    if (a,b,tau) in accepted: continue
                    accepted.add((a,b,tau))
                    if sieve:
                        k=failing_shift(n)
                        if k is None: print("UNRESOLVED",n)
                        else: failures[k]=failures.get(k,0)+1
                        continue
                    witness=next((p for p in range(2,10000) if (n-1)%p==0 and p*p<n-1),None)
                    if witness is not None: closed.append((a,b,witness))
        visit(0,1,1)
    print("D through 10^"+str(exponent), "sixth-power residues", len(sixth),
          "compatible exponent patterns",coarse,"residuals examined",inspected,
          "largest residual bound",max_rough)
    if sieve:
        print("uniformly excluded patterns",blocked,"modular survivors in remaining patterns",
              len(accepted),"individually failing shifts",sorted(failures.items()))
        return sum(failures.values())==len(accepted)
    for a,b,t in sorted(accepted):
        D=a**3*b**8
        print("a",a,"b",b,"tau(D²)",t,"D",D,"n",D*D+t-2)
    for a,b,p in sorted(closed): print("k=1 failure",a,b,"proper divisor",p)
    if expected:
        listed={tuple(map(int,line.split())) for line in Path(expected).read_text().splitlines()}
        assert accepted==listed, (accepted-listed,listed-accepted)
    return len(closed)==len(accepted)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("exponent",type=int)
    parser.add_argument("expected",nargs="?")
    parser.add_argument("--sieve",action="store_true")
    args=parser.parse_args()
    if not 6<=args.exponent<=40: parser.error("exponent must be between 6 and 40")
    if args.expected and args.sieve: parser.error("use the unsieved mode for an exact file comparison")
    raise SystemExit(0 if main(args.exponent,args.expected,args.sieve) else 1)
