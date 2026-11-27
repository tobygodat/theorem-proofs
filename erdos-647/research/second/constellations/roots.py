"""Invert p+1 divisibility for a pinned public collection of Cunningham chains."""
from collections import Counter
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import sys
from transfer import shapes

SHA='eb52d19ed39acb1c3eb0e10e9918cd5cf2cdc518184a9d73ea3169d5d5c18a44'
BASE=360360
COLS=(1,3,5,9)
ALLOWED={k for k,d in shapes() if (k-d)%143==0}
assert ALLOWED=={1,2,3,4,5,6,8,9,10,12,16,18,20,24}
assert all(k==d for k,d in shapes() if (k-d)%143==0)


def run(path):
    with open(path,'rb') as f:
        if file_digest(f,'sha256').hexdigest()!=SHA:
            raise ValueError('dataset digest mismatch')
    roots={}
    lengths=Counter()
    base_gcd=None
    from math import gcd
    with gzip.open(path,'rt') as f:
        assert next(f).strip()=='cc,root_hex,digits,bits'
        for line in f:
            l,p,d,b=line.strip().split(',')
            p=int(p,16);l=int(l);u=p+1
            if p.bit_length()!=int(b) or len(str(p))!=int(d):
                raise ValueError('incorrect source metadata')
            base_gcd=u if base_gcd is None else gcd(base_gcd,u)
            shift=(u&-u).bit_length()-1
            c=u>>shift
            roots[c]=roots.get(c,0)|(((1<<l)-1)<<shift)
            lengths[l]+=1
    assert base_gcd%143==0
    # Every relevant odd part of n arises in one of four columns. A single
    # n can receive several exponents or columns from different source rows.
    targets={c*m for c in roots if c%7==0 for m in COLS if (c*m)%45045==0}
    column_counts=Counter()
    for t in sorted(targets):
        masks=[roots.get(t//m,0) for m in COLS]
        column_counts[sum(bool(s) for s in masks)]+=1
        print(t,*(format(s,'x') for s in masks))
    print(json.dumps({'records':sum(lengths.values()),'length_counts':dict(lengths),
                      'common_divisor_of_p_plus_1':base_gcd,'distinct_chain_odd_parts':len(roots),
                      'odd_target_parts':len(targets),'different_odd_columns':dict(column_counts),
                      'distinct_supplied_terms':sum(v.bit_count() for v in roots.values())}),
          file=sys.stderr)


if __name__=='__main__':
    run(sys.argv[1])
