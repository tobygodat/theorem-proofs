"""Exact residue-class counts for unbounded dyadic rays."""
from fractions import Fraction
from itertools import product
from math import prod
import json
from transfer import K

SHIFTS=K+(16,)
PERIOD=40
PRIMES=(17,31,41)


def order(p):return next(e for e in range(1,p) if pow(2,e,p)==1)


def main():
    single={}
    for p in (17,19,23,29,31,37,41,43,47):
        blocked={k%p for k in SHIFTS}
        full=sorted(c for c in range(1,p) if all(c*pow(2,a,p)%p in blocked for a in range(order(p))))
        if full:single[p]=full
    assert set(single)=={31} and len(single[31])==10
    single_entire=0
    for c, residue16 in product(single[31],range(1,16,2)):
        if residue16 not in (7,15):
            single_entire+=1
        else:
            kextra=56 if residue16==7 else 120
            single_entire+=any((8*c-k)%31==0 for k in K+(kextra,))
    assert Fraction(single_entire,8*31)==Fraction(39,124)
    # p >= 53: the greatest element x of an orbit contained in SHIFTS has
    # 2x <= 48 < p, contradicting maximality inside the orbit.
    avoid={}
    for p in PRIMES:
        blocked={k%p for k in SHIFTS}
        avoid[p]=[sum(1<<a for a in range(PERIOD) if c*pow(2,a,p)%p not in blocked) for c in range(p)]
    all_late=entire=0
    for residues in product(*(range(p) for p in PRIMES)):
        if avoid[17][residues[0]] & avoid[31][residues[1]] & avoid[41][residues[2]]:
            continue
        all_late+=1
        entire+=6  # Of the eight odd c mod 16, only 7 and 15 can work at a=3.
        for extra in (56,120):
            entire+=any(any((8*c-k)%p==0 for k in K+(extra,)) for c,p in zip(residues,PRIMES))
    example=37229566496836949235
    assert example%45045==0 and example%8!=7
    small_cover={}
    for p in PRIMES:
        small_cover[p]={'c_residue':example%p,'order':order(p),'forbidden':[
            a for a in range(order(p)) if any((example*2**a-k)%p==0 for k in SHIFTS)]}
    assert all(any(a % cover['order'] in cover['forbidden'] for cover in small_cover.values()) for a in range(PERIOD))
    discrete={pow(3,i,31):i for i in range(30)}
    assert len(discrete)==30 and [discrete[p]%6 for p in (2,3,5,7)]==[0,1,2,4]
    assert {discrete[r]%6 for r in single[31]}=={0,2}
    return {'single_prime_full_orbits_for_a_ge_4':single,
            'three_prime_period':PERIOD,'three_prime_odd_modulus':prod(PRIMES),
            'all_late_classes':all_late,'entire_classes_including_mod_16':entire,
            'entire_density_among_odd_c_multiple_of_45045':str(Fraction(entire,8*prod(PRIMES))),
            'single_prime_entire_density_including_dyadic_branch':'39/124',
            'example_odd_part':example,'example_cover':small_cover}


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
