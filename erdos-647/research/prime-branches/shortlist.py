"""Order sieve hits by estimated violations at k<=2048. No output is a certificate."""
import argparse
import gzip
from math import isqrt
from certificate import ambiguous,B


def estimate(n):
    errors=0.0
    first=None
    for k,c,t in ambiguous(n,2048):
        budget=(k+2)//t
        if c==1:
            prob=float(budget<1)
        elif budget<2:
            prob=1.
        elif c<(B+1)**2 or pow(2,c-1,c)==1:
            prob=0.
        elif budget<3:
            prob=1.
        elif budget==3:
            prob=float(isqrt(c)**2!=c)
        elif c<(B+1)**3:
            prob=0.
        elif budget<8:
            # Ratios of triple to double rough products are small near this size.
            prob=0.25
        else:
            prob=0.
        errors+=prob
        if prob==1. and first is None:
            first=k
    return errors,first or 2049


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('files',nargs='+')
    a=ap.parse_args()
    hits=set()
    for f in a.files:
        opener=gzip.open if f.endswith('.gz') else open
        with opener(f,'rt') as stream:
            hits.update(tuple(map(int,s.split())) for s in stream)
    for n,mask in sorted(hits):
        errors,prefix=estimate(n)
        print(n,(mask&8191).bit_count(),int(bool(mask&8192)),errors,prefix)
