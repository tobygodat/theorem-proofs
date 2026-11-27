"""Matched, reproducible whole-integer validation of the residue ranking."""
import argparse
import gzip
import json
import random
import sys
from pathlib import Path
from statistics import mean,median

import numpy as np
from design import K,MODULUS,ROOT,crt_residue
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
import whole


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pairs',type=int,default=32)
    ap.add_argument('--seed',type=int,default=6479153)
    args=ap.parse_args()
    score=np.load(ROOT/'scores.npy').ravel()
    order=np.argsort(score,kind='stable')
    rng=random.Random(args.seed)
    upper=int(2e23)
    lower=10**22+10**18+1
    n_top=len(score)//100
    groups={key:[] for key in ('ranked','random','aligned')}
    with gzip.open(ROOT/'control-certificates.jsonl.gz','wt') as cert, (ROOT/'control.jsonl').open('w') as out:
        for i in range(args.pairs):
            t=rng.randrange((lower+MODULUS-1)//MODULUS,(upper-MODULUS)//MODULUS)
            cases=[('ranked',int(order[rng.randrange(n_top)])),('random',rng.randrange(len(score))),('aligned',0)]
            for label,j in cases:
                n=MODULUS*t+crt_residue(j)
                doc=whole.make(n)
                res=whole.replay(doc)
                ks={k for k,v in res['violations_k_and_tau']}
                row={'pair':i,'arm':label,'n':n,'class':j,'score':float(score[j]),
                     'violations':len(ks),'outside14':len(ks-set(K)),
                     'through1024_outside14':sum(k<=1024 and k not in K for k in ks),
                     'prime14':14-len(ks&set(K)),'excess':res['max_tau_minus_k_among_violations']}
                print(json.dumps(row),file=out,flush=True)
                print(json.dumps(doc,separators=(',',':')),file=cert)
                groups[label].append(row)
    for label,items in groups.items():
        print(label,{key:(mean(v[key] for v in items),median(v[key] for v in items)) for key in ('outside14','violations','excess','prime14')})
    a=[x['outside14'] for x in groups['ranked']]
    b=[x['outside14'] for x in groups['random']]
    print("paired wins/ties/losses",sum(x<y for x,y in zip(a,b)),sum(x==y for x,y in zip(a,b)),sum(x>y for x,y in zip(a,b)))


if __name__=='__main__': main()
