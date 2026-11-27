"""Direct all-shift witness search on a finite section of the new translated rays."""
from collections import Counter
from math import isqrt
from pathlib import Path
import argparse
import json
import sys
from sandwich import M, family, branch
from transfer import K


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('files',nargs='+')
    ap.add_argument('--family',choices=('dyadic','ternary'),default='dyadic')
    ap.add_argument('--horizon',type=int,default=256)
    ap.add_argument('--prime-bound',type=int,default=5003)
    ap.add_argument('--secondary-shifts',type=int,default=128)
    options=ap.parse_args()
    G,mult,offset,sieve_shifts=family(options.family)
    T=options.horizon
    B=options.prime_bound
    ns=sorted({int(line.split()[0]) for path in options.files for line in Path(path).read_text().splitlines()})
    if any(n%M or n<=10**22 for n in ns):raise ValueError('unsupported starting point')
    primes=[p for p in range(2,B+1) if all(p%d for d in range(2,isqrt(p)+1))]
    full=(1<<T)-1
    tables=[]
    for p in primes:
        if p<17:continue
        inverse=pow(G,-1,p);walk=inverse
        masks=[0]*p
        for bit in range(T):
            flag=1<<bit
            for k in sieve_shifts:masks[(mult*k+offset)*walk%p]|=flag
            walk=walk*inverse%p
        tables.append((p,[full^s for s in masks]))
    counts=Counter()
    candidates=[]
    first_witness=None
    for seed in ns:
        c=mult*seed+offset
        mask=full
        for p,tab in tables:
            mask&=tab[c%p]
            if mask==0:break
        while mask:
            flag=mask&-mask
            t=flag.bit_length()
            mask^=flag
            counts['after_compulsory_small_divisors']+=1
            x=(c*G**t-offset)//mult
            assert x%M==0
            extra=branch(x)
            if not extra:
                counts['ruled_out_by_2adic_class']+=1
                continue
            exact_shifts=K+(extra,)
            found=False
            for k in range(1,options.secondary_shifts+1):
                if k in exact_shifts:continue
                q=x-k
                divisor=1
                divisor_count=1
                for p in primes:
                    if q%p:continue
                    e=0
                    while q%p==0:q//=p;e+=1
                    divisor*=p**e
                    divisor_count*=e+1
                    if divisor_count*(1+(q>1))>k+2:
                        found=True
                        if first_witness is None:
                            first_witness={'seed':seed,'t':t,'shift':k,'divisor':divisor,
                                           'tau_of_divisor':divisor_count,
                                           'coprime_remainder_greater_than_one':q>1}
                        break
                if found:break
            if found:
                counts['ruled_out_by_secondary_small_factors']+=1
                continue
            for k in exact_shifts:
                q=x-k;d_tau=1
                for p in (2,3,5,7,11,13):
                    e=0
                    while q%p==0:q//=p;e+=1
                    d_tau*=e+1
                if 2*d_tau>k+2 or pow(2,q-1,q)!=1:
                    counts['ruled_out_by_compulsory_budget_or_Fermat']+=1
                    found=True
                    break
            if not found:
                candidates.append((seed,t))
                print(f'{seed} {t}',flush=True)
    intervals={}
    for seed in ns:
        c=mult*seed+offset
        primitive=2 if options.family=='dyadic' else 3
        # Equality of images means equality of the scaled values c*G^t.
        v=0
        while c%primitive==0:c//=primitive;v+=1
        intervals.setdefault((c,v%60),[]).append((v//60+1,v//60+T))
    unique=0
    for spans in intervals.values():
        end=-1
        for a,b in sorted(spans):
            unique+=max(0,b-max(end,a-1))
            end=max(end,b)
    print(json.dumps({'family':options.family,'seeds':len(ns),'positive_t_through':T,'prime_bound':B,'secondary_shifts':options.secondary_shifts,
                      'seed_t_pairs':len(ns)*T,'distinct_constructed_integers':unique,
                      'max_bit_length':(((mult*ns[-1]+offset)*G**T-offset)//mult).bit_length(),
                      'counts':counts,'possible_all_shift_witnesses':candidates,'example_divisor_witness':first_witness},
                     indent=2),file=sys.stderr)

if __name__=='__main__':
    main()
