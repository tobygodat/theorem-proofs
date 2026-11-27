"""Identify additional prime cofactors at low-budget shifts of the fully certified fourteen-prime sample."""
from collections import Counter
import json
import subprocess
from design import ROOT,WHEEL
from prepare import MODULUS
from score_real import required
import certify

def main():
    records={}
    for f in sorted((ROOT/'runs').glob('*/fourteen-*.result')):
        result=json.loads(f.read_text())
        records.setdefault(result['n'],(result,f.with_suffix('.json')))
    order=sorted(records);req=[]
    for n in order:
        ex=16 if n%16==0 else n%128
        req.append(f'{MODULUS} {n%MODULUS} {ex} 10000\n')
    ans=subprocess.run([str(ROOT/'check_classes')],input=''.join(req),capture_output=True,text=True,check=True).stdout.splitlines()
    assert len(ans)==len(order)
    sizes=Counter();allpass=0;nonempty_success=[]
    with (ROOT/'extra-primes-14.jsonl').open('w') as report:
        for n,line in zip(order,ans):
            r,sz,*ks=map(int,line.split());assert r==n%MODULUS and sz==len(ks)
            result,certfile=records[n];cert=json.loads(certfile.read_text());pr=cert['primes']
            failures={k:t for k,t in result['violations_k_and_tau']};verified=[]
            for h in sorted(required(n)|set(ks)):
                if h in failures:continue
                c=n-h;d=1;td=1
                for p in (2,3,5,7,11,13)+WHEEL:
                    e=0
                    while c%p==0:c//=p;d*=p;e+=1
                    td*=e+1
                if 2*td>h+2 or not certify.probable_prime(c):continue
                certify.certify_prime(c,pr);verified.append((h,c))
            certify.check({'primes':pr,'cases':[]})
            assert all(str(v) in pr for h,v in verified)
            assert len({q for h,q in verified})==len(verified)>=14
            missing=sorted(set(ks)&failures.keys())
            allpass+=not missing
            if ks and not missing:nonempty_success.append(n)
            sizes[len(verified)]+=1
            print(json.dumps(dict(n=n,violations=result['count_of_violations'],extra_local_shifts=ks,extra_local_failures=missing,
                                  certified_distinct_prime_cofactors=verified),separators=(',',':')),file=report)
    print('num',len(order),'verified_prime_counts',dict(sorted(sizes.items())),'pass_all_local',allpass,'nonempty_allpass',nonempty_success,flush=True)
if __name__=='__main__':main()
