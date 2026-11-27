"""Recursive Lucas certificates for all selected factors and each first failure."""
import json
from math import gcd,prod
from pathlib import Path
import sys
from transfer import K
SMALL=(2,3,5,7,11,13)
PILOT=128


def construction_path():
    sys.dont_write_bytecode=True
    path=str((Path(__file__).resolve().parent/'../../construction').resolve())
    if path not in sys.path:sys.path.insert(0,path)


def ks(n):
    if n%16==0:return K+(16,)
    if n%128==56:return K+(56,)
    if n%128==120:return K+(120,)
    raise ValueError('invalid dyadic class')


def status(n,k,f):
    if len(f)!=len({p for p,e in f}) or prod(p**e for p,e in f)!=n-k:
        raise ValueError('bad factorization')
    tau=prod(e+1 for p,e in f)
    d=prod(p**e for p,e in f if p in SMALL)
    rough=sum(e for p,e in f if p not in SMALL)
    return tau,d,rough==1


def make(numbers):
    construction_path()
    from certify import prime_powers,certify_prime
    doc={'primes':{},'cases':[]}
    for n in numbers:
        fs={}
        def add(k):
            if str(k) in fs:return
            f=prime_powers(n-k)
            for p,e in f:certify_prime(p,doc['primes'])
            fs[str(k)]=f
        for k in ks(n):add(k)
        case={'n':n,'first_failure':None,'factors':fs}
        for k in range(1,min(n-1,PILOT)+1):
            add(k)
            if status(n,k,fs[str(k)])[0]>k+2:
                case['first_failure']=k
                break
        else:
            import whole
            case['whole']=whole.make(n)
            outcome=whole.replay(case['whole'])['violations_k_and_tau']
            case['first_failure']=outcome[0][0] if outcome else None
        doc['cases'].append(case)
    return doc


def check(doc):
    known={2}
    for p in sorted(map(int,doc['primes'])):
        proof=doc['primes'][str(p)]
        if p<=2 or len(proof)!=len({q for q,e,a in proof}) or prod(q**e for q,e,a in proof)!=p-1:
            raise ValueError('bad predecessor product')
        for q,e,a in proof:
            if q not in known or e<1 or pow(a,p-1,p)!=1 or gcd(pow(a,(p-1)//q,p)-1,p)!=1:
                raise ValueError('bad prime certificate')
        known.add(p)
    reports=[]
    for case in doc['cases']:
        n=case['n'];f=case['factors'];stop=case['first_failure']
        if n<=10**5 or n%360360:raise ValueError('invalid candidate')
        if 'whole' in case:
            construction_path()
            import whole
            if not __debug__ or case['whole']['n']!=n:raise ValueError('invalid whole certificate')
            failed=whole.replay(case['whole'])['violations_k_and_tau']
            if stop!=(failed[0][0] if failed else None):raise ValueError('incorrect whole result')
            last=min(n-1,PILOT)
        else:
            if stop is None or not 0<stop<=min(n-1,PILOT):raise ValueError('missing whole proof')
            last=stop
        if set(map(int,f))!=set(ks(n))|set(range(1,last+1)):raise ValueError('missing coverage')
        out={'n':n,'first_failure':stop,'first_tau':None,'cofactors':{}}
        if 'whole' in case and failed:out['first_tau']=failed[0][1]
        for name,fac in f.items():
            k=int(name)
            if any(p not in known or e<1 for p,e in fac):raise ValueError('unproved prime')
            tau,d,prime=status(n,k,fac)
            if k<=last and (tau>k+2)!=(k==stop):raise ValueError('incorrect stopping shift')
            if k==stop:out['first_tau']=tau
            if k in ks(n):
                out['cofactors'][k]=[d,(n-k)//d,prime and tau<=k+2]
        out['passing_necessary_shapes']=sum(x[-1] for x in out['cofactors'].values())
        reports.append(out)
    return reports


if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    if sys.argv[1]=='--check':
        print(json.dumps(check(json.loads(Path(sys.argv[2]).read_text())),indent=2))
    else:
        doc=make([int(x) for x in sys.argv[1:]])
        check(doc)
        print(json.dumps(doc,separators=(',',':')))
