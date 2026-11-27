"""Compose all two-step affine maps with different labelled primes in the intermediate integer."""
from collections import Counter,defaultdict
from math import gcd
import argparse,json
from transfer import M,shapes

def compositions():
    edges=[]
    for k,d in shapes():
        for j,e in shapes():
            h=gcd(d,e);a=e//h;b=d//h
            edges.append((k,d,j,e,a,b,b*j-a*k))
    two=defaultdict(list)
    for k,d,j,e,a,b,c in edges:
        for l,f,s,g,u,v,w in edges:
            if j==l:continue
            z=u*c+b*w
            if z%M:continue
            A=a*u;B=b*v;h=gcd(A,B)
            if z%(M*h):continue
            two[A//h,B//h,z//h].append((k,d,j,e,l,f,s,g))
    return two

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--maps',action='store_true')
    ap.add_argument('--translated-patterns',action='store_true')
    args=ap.parse_args()
    lists=compositions()
    if args.maps:
        for t in sorted(lists):print(*t)
    elif args.translated_patterns:
        for t in sorted(lists):
            if t[2]:
                for p in lists[t]:print(*t,*p)
    else:
        moved={t:v for t,v in lists.items() if t[2]}
        print(json.dumps({'formal_endpoint_maps':len(lists),'translated_endpoint_maps':len(moved),
                          'translated_slot_patterns':sum(map(len,moved.values())),
                          'max_reduced_ratio_height':max(max(a,b) for a,b,c in lists),
                          'lowest_height_translations':sorted(moved,key=lambda t:(max(t[:2]),t))[:8]},indent=2))
