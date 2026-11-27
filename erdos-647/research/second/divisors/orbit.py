"""Test all 2-adic exponent rays with an odd part prescribed up to a finite bound."""
from math import isqrt
from fractions import Fraction
E=(1,2,3,4,5,6,8,9,10,12,16,18,20,24)

def primes_to(n):
 a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
 for d in range(2,isqrt(n)+1):
  if a[d]:a[d*d::d]=bytes((n-d*d)//d+1)
 return [d for d in range(17,n+1) if a[d]]

def cover(m,T,Y):
 qs=[p for p in primes_to(Y) if m%p and pow(2,T,p)==1]
 alive=list(range(T));used=[]
 for p in qs:
  old=len(alive); S={k%p for k in E};
  alive=[a for a in alive if m*pow(2,a,p)%p not in S]
  if len(alive)<old:used.append((p,len(alive)))
  if not alive:break
 return alive,used
if __name__=='__main__':
 for m in [45045,45045*3,45045*5,45045*7,45045*11, 77733076741658784646200//8]:
  for T in [120,720,2520,5040,27720,720720]:
   a,q=cover(m,T,10000);print(m,T,len(a),a[:8],q[-3:],flush=True)
   if not a:break
