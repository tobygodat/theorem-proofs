"""Generate every possible residue class for the 13 mandatory primes in a general interval."""
from itertools import product
from math import prod
import sys

from structure import K, M, smooth_part


def rows(shard, parts, lo, hi):
    # For n > 62520, the 13-shift lemma forces 360360 | n.
    small = M * 143
    ps = (17,19,23)
    wheel = small*prod(ps)
    weights = [(wheel//p)*pow(wheel//p,-1,p) for p in ps]
    choices = [[r for r in range(p) if all((r-k)%p for k in K)] for p in ps]
    large_parts = [sum(w*r for w,r in zip(weights,rs)) for rs in product(*choices)]
    assert len(large_parts)==528
    ws = (wheel//small)*pow(wheel//small,-1,small)
    small_r = []
    for n in range(0,small,360360):
        if all(2*smooth_part(k,small+n-k)[1]<=k+2 for k in K):
            small_r.append(n)
    assert len(small_r)==2750
    for i,n in enumerate(small_r):
        if i%parts!=shard:
            continue
        x=ws*n
        for y in large_parts:
            r=(x+y)%wheel
            start=(lo-r+wheel-1)//wheel
            stop=(hi-r)//wheel+1
            if start<stop:
                yield r,start,stop-start


if __name__=="__main__":
    for row in rows(*map(int, sys.argv[1:])):
        print(*row)
