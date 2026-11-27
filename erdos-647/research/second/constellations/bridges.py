"""Two shared cofactor identities through intermediates without the modulus restriction."""
from collections import defaultdict
from itertools import product
from math import gcd
import json
from transfer import M,shapes


def main():
    fs=shapes()
    maps=defaultdict(set)
    for (k,d),(j,e) in product(fs,repeat=2):
        g=gcd(d,e)
        a,b=e//g,d//g
        maps[(a,b,b*j-a*k)].add(((k,d),(j,e)))
    maps={s:p for s,p in maps.items() if s!=(1,1,0) and len({(u[0],v[0]) for u,v in p})>=2}
    trans={str(t):sorted(p) for t,p in maps.items() if t[2]}
    units={t for t in maps if t[2]==0}
    assert len(maps)==50 and len(units)==48 and sorted(t for t in maps if t[2])==[(9,16,72),(16,9,-72)]
    assert all(all(z%7 for z in t[:2]) for t in units)
    for a,b,z in units:
        for x in (a,b):
            for p in (2,3,5):
                while x%p==0:x//=p
            assert x==1
    ord2=next(i for i in range(1,45046) if pow(2,i,45045)==1)
    ord3=next(i for i in range(1,80081) if pow(3,i,80080)==1)
    assert ord2==ord3==60
    two_step=set()
    for (a,b,c),(f,g,z) in product(maps,repeat=2):
        A,B,C=a*f,b*g,c*f+b*z
        h=gcd(A,B)
        if C%(M*h)==0:
            two_step.add((A//h,B//h,C//h))
    assert all(c==0 for a,b,c in two_step)
    return {'unrestricted_maps_sharing_two':len(maps),'pure_maps':len(units),
            'unique_translation_pair':trans,'safe_source_size_for_equal_slopes':360*245760**2,
            'two_step_images_between_admissible_classes':len(two_step),
            'largest_two_step_ratio_height':max(max(a,b) for a,b,c in two_step),
            'two_step_nonzero_translations':sum(c!=0 for a,b,c in two_step),
            'ord_45045_of_2':ord2,'ord_80080_of_3':ord3}


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
