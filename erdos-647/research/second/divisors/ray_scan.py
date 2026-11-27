"""Screen exponent rays for fixed odd part by exact geometric-period divisor certificates."""
from functools import lru_cache
from math import isqrt
from orbit import E,primes_to

@lru_cache(None)
def factors_of_period(period, cap):
    powers=[]
    for p in [3,5,7,11,13]+primes_to(cap):
        if pow(2,period,p)!=1:continue
        q=p
        while pow(2,period,q*p)==1:q*=p
        powers.append((p,q))
    return powers

@lru_cache(None)
def twos(period,kmax):
    return [((k & -k).bit_length(),k & -k) for k in range(1,kmax+1)]

def compute_witness(m,r,period,powers,kmax=256):
    # n mod 2^e vanishes for all powers of two <= kmax when the exponent is large.
    T=[1]+[row[0] for row in twos(period,kmax)]
    D=[1]+[row[1] for row in twos(period,kmax)]
    for p,power in powers:
        if m%p==0:
            v=0; x=m
            while x%p==0:v+=1;x//=p
            # Multiplication by m fixes its own full prime power as well.
            power*=p**v
        residue=(m%power)*pow(2,r,power)%power
        for k in range(residue%p or p,kmax+1,p):
            x=(residue-k)%power; e=0; z=power
            while z>1 and x%p==0:
                x//=p;z//=p;e+=1
            T[k]*=e+1;D[k]*=p**e
            if 2*T[k]>k+2:return (k,D[k])
    return None

def scan(m,period=720,cap=1000,kmax=256,only=None):
    powers=factors_of_period(period,cap); alive=[];cert=[]
    for r in range(period) if only is None else only:
        w=compute_witness(m,r,period,powers,kmax)
        if w:cert.append((r,*w))
        else:alive.append(r)
    return alive,cert

if __name__=='__main__':
    for odd in [45045,135135,225225,315315,495495,77733076741658784646200//8]:
        a=list(range(120));old=120
        for T in [120,720,5040,55440,720720]:
            if not a:break
            classes=[r+old*j for j in range(T//old) for r in a]
            a,c=scan(odd,T,10000,256,classes)
            print(odd,T,len(classes),len(a),a[:10],max((z[2] for z in c),default=1),flush=True)
            old=T
