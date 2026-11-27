"""Check 28 primitive affine forms and both intermediate identities on each supplied CRT class."""
from fractions import Fraction
from math import gcd
from pathlib import Path
import json
from transfer import M,shapes

FORMS=set(shapes())
SMALL=(2,3,5,7,11,13)

def verify(z):
    a,b,c=z['a_b_c']
    h,L=z['parameter_residue'],z['parameter_modulus']
    N=z['source_raw']+z['source_step']*h
    B=z['source_step']*L
    X=z['target_raw']+z['target_step']*h
    C=z['target_step']*L
    assert a*N+c==b*X and a*B==b*C and all(n%M==0 for n in (N,B,X,C))
    models=[]
    for prefix,n,step in (('source',N,B),('target',X,C)):
        ds={int(k):d for k,d in z[prefix+'_denominators'].items()}
        for k,d in ds.items():
            assert (k,d) in FORMS and (n-k)%d==0 and step%d==0
            v,s=(n-k)//d,step//d
            assert gcd(v,s)==1
            for p in SMALL:
                assert s%p==0 and v%p
            models.append((v,s))
        ex=z[prefix+'_extra']
        if ex==16:assert n%16==0 and step%16==0
        else:assert n%128==ex and step%128==0
    assert len({Fraction(v,s) for v,s in models})==28
    for p in (17,19,23):
        assert any(all((v+s*t)%p for v,s in models) for t in range(p))
    # The product has at most 28 roots for p >= 29, since primitive linear
    # forms do not vanish identically over any finite field.
    k,d,j,e,l,f,s,g=z['bridge_slots']
    assert j!=l and (j,e) in FORMS and (l,f) in FORMS
    for t in (0,1):
        y=e*((N+B*t-k)//d)+j
        assert y==f*((X+C*t-s)//g)+l
    return [N,B,X,C]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    data=json.loads(Path('joint-admissibility.json').read_text())
    models=data['class_witnesses']
    lines=[verify(m) for m in models]
    assert len({tuple(m['a_b_c']) for m in models})==len(models)==316
    print(json.dumps({'verified_joint_classes':len(models),'forms_per_class':28,
                      'first_source_constant_and_step':lines[0][:2],
                      'first_target_constant_and_step':lines[0][2:]},indent=2))
