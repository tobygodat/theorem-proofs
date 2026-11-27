"""Invert each individual prime furnished by seven published projective-tuple files."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
from transfer import M, shapes


def rows(number):
    source=Path('b'+number+'.txt')
    for row in source.read_text().splitlines():
        if row and not row.startswith('#'):
            yield tuple(map(int,row.split()))


def projective_terms(number,i,p):
    if number in ('101767','101768','101769','101770'):
        length=int(number)-101761
        return [j*(p+1)-1 for j in range(1,length+1)]
    if number=='124492':
        return [2*j*p-1 for j in range(1,i+1)]
    if number=='348307':
        return [p,(p-1)//2,(p-2)//3,2*p+1,3*p+2]
    if number=='348348':
        return [j*p+sign for j in range(1,i+1) for sign in (-1,1)]
    raise ValueError(number)


def scan():
    data={}
    all_targets=set()
    for number in ['101767','101768','101769','101770','124492','348307','348348']:
        all_terms=set()
        items=list(rows(number))
        for i,p in items:
            all_terms.update(projective_terms(number,i,p))
        targets=defaultdict(set)
        for q in all_terms:
            for k,d in shapes():
                n=d*q+k
                if n<=10**5 or n%M:
                    continue
                if (n%16!=0 and n%64!=56) or (k==16 and n%16) or (
                    k in (56,120) and n%128!=k):
                    continue
                if (k in (8,24)) and (d==k)!=(n%16==0):
                    continue
                if q>13:
                    targets[n].add(k)
        all_targets.update(targets)
        data['A'+number]={
            'file_sha256':sha256(Path('b'+number+'.txt').read_bytes()).hexdigest(),
            'rows':len(items),'distinct_supplied_terms':len(all_terms),
            'distinct_target_superset':len(targets),'above_1e22':sum(n>10**22 for n in targets),
            'largest_target':max(targets,default=None),
            'most_supplied_slots':max(map(len,targets.values()),default=0)
        }
    return {'sequences':data,'distinct_targets':len(all_targets),
            'above_1e22':sum(n>10**22 for n in all_targets)}


if __name__=='__main__':
    print(json.dumps(scan(),indent=2))
