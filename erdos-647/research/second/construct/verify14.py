"""Check the fourteen exact prime quotients and replay whole.py for each candidate."""
import argparse
import json
from math import prod
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent.parent/'construction'))
import certify
import whole
CORE=(1,2,3,4,5,6,8,9,10,12,18,20,24)
def verify(path):
    d=json.loads(path.read_text())
    n=d['n'];extra=16 if n%16==0 else n%128
    assert extra in (16,56,120) and n%360360==0
    prm=d['primes'];qs=[]
    for k in sorted(CORE+(extra,)):
        c=n-k;D=1;td=1
        for p in (2,3,5,7):
            if k%p:continue
            e=0
            while c%p==0:e+=1;c//=p
            D*=p**e;td*=e+1
        assert D*c==n-k and 2*td<=k+2
        # Some k can be omitted by whole.py's upper bound. Complete their
        # recursive primality certificates before independently checking.
        certify.certify_prime(c,prm)
        qs.append(c)
    assert len(set(qs))==14
    certify.check({'primes':prm,'cases':[]})
    assert all(str(q) in prm for q in qs)
    res=whole.replay(d)
    failures=res['violations_k_and_tau']
    assert not ({k for k,tau in failures}&set(CORE+(extra,)))
    return dict(n=n,branch=extra,certified_prime_cofactors=qs,whole_failures=len(failures),
                first=failures[0] if failures else None,max_excess=res['max_tau_minus_k_among_violations'])
if __name__=='__main__':
    for f in sys.argv[1:]:print(json.dumps(verify(Path(f)),separators=(',',':')),flush=True)
