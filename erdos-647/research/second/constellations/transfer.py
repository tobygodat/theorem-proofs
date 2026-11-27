"""Exact transfer classification for the fourteen compulsory affine prime forms."""
from collections import defaultdict
from itertools import product
from math import gcd
import argparse
import json

M=360360
K=(1,2,3,4,5,6,8,9,10,12,18,20,24)
ORIGINAL={1:(1,),2:(2,),3:(3,),4:(4,),5:(5,25),6:(6,),8:(8,16),
          9:(9,27,81),10:(10,50),12:(12,),18:(18,54,162),20:(20,100),24:(24,96)}


def shapes():
    out=dict(ORIGINAL)
    out[16]=tuple(2**e for e in range(4,9))
    out[56]=tuple(2**e*7**f for e in range(7,14) for f in (1,2)
                  if 2*(e+1)*(f+1)<=58)
    out[120]=tuple(2**e*3*5**f for e in range(7,15) for f in (1,2)
                   if 4*(e+1)*(f+1)<=122)
    return [(k,d) for k,ds in out.items() for d in ds]


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--shapes',action='store_true')
    ap.add_argument('--ratios',action='store_true')
    mode=ap.parse_args()
    forms=shapes()
    if mode.shapes:
        for k,d in forms:print(k,d)
        return
    maps=defaultdict(set)
    for (k,d),(j,e) in product(forms,repeat=2):
        g=gcd(d,e)
        a,b=e//g,d//g
        c=b*j-a*k
        if c%M==0:
            maps[(a,b,c)].add((k,j))
    assert all(c==0 and max(a,b)<=24 for a,b,c in maps)
    assert len(forms)==47 and len(maps)==77
    if mode.ratios:
        for a,b,c in sorted(maps):
            if a!=b:print(a,b)
        return
    # A ratio can only pair shifts in the actual source/destination branches.
    overlaps={}
    for (a,b,c),pairs in maps.items():
        if a==b: continue
        maximum=max(sum(1 for k,j in pairs if k in K+(ks,) and j in K+(kt,))
                    for ks,kt in product((16,56,120),repeat=2))
        overlaps[f'{a}/{b}']=maximum
    # Complete constructive equality case: take n = 16*lcm(1..24)*t
    # with high small-prime valuations. On n and 2n the two 16-branches
    # have ten overlapping affine forms, whether or not they are primes.
    print(json.dumps({'input_forms':len(forms),'ordered_comparisons':len(forms)**2,
                      'nonidentity_maps':len(maps)-1,'nonzero_translations':0,
                      'largest_reduced_multiplier_entry':max(max(a,b) for a,b,c in maps),
                      'branchwise_upper_bounds':overlaps,
                      'maximum_distinct_overlapping_shifts':max(overlaps.values())},indent=2))


if __name__=='__main__':
    main()
