"""Use smaller two-generator shifts even on a ray with one fixed exponent."""
from functools import cache
from math import gcd,prod
from collections import defaultdict
from rays import table,divisors,split,v

@cache
def setup(A,T):
    shifts=[(i,j) for i in range(min(A,40)+1) for j in range(26)]
    local=[]
    for p,q in table(3,T):
        if p<5 or q==1:continue
        targets=defaultdict(list)
        for z,(i,j) in enumerate(shifts):
            x=pow(2,i-A,q)*pow(3,j,q)%q
            targets[x%p].append((z,x))
        local.append((p,q,targets))
    return shifts,local

def switched(A,T,B):
    shifts,local=setup(A,T)
    score=[16*(i+1)*(j+1) for i,j in shifts]; parts=[1]*len(shifts)
    for p,q,target in local:
        y=pow(3,B,q)
        for z,x in target.get(y%p,()):
            f=v((y-x)%q or q,p)
            e=int(5005%p==0);score[z]=score[z]//(e+1)*(1+e+f);parts[z]*=p**f
    emin=B+T*max(0,(900000-B+T-1)//T)
    for (i,j),count,D in zip(shifts,score,parts):
        k=5005*2**i*3**j;g=gcd(gcd(A-i,B-j),T)
        for d in divisors(g):
            basepar=(A-i)//d%2
            others=(((B-j)//d%2),) if T//d%2==0 else (0,1)
            extra=min(split(d,2**basepar*3**other) for other in others)
            for use in (0,1):
                td=len(divisors(d))+use*extra
                if count<<td<=k+2:continue
                threshold=16*(k*D*D+1)**2 if use else 2*k*D*D+1
                if (emin-j)//d>=threshold.bit_length():return i,j,d,use,D
    return None
