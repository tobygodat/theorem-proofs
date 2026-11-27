"""Find a failing shift for the relevant divisors of three certified examples."""
from collections import Counter
from itertools import product
from math import isqrt, prod

M = 360360
N = 77733076741658784646200
FACTORIZATION = [(2,3),(3,3),(5,2),(7,2),(11,2),(13,1),(17,1),(19,1),
                 (29,1),(41,1),(486298487,1)]


def divisors_from(factors):
    assert all(p>=2 and all(p%d for d in range(2,isqrt(p)+1)) for p,e in factors)
    assert len({p for p,_ in factors}) == len(factors) and all(e>0 for _,e in factors)
    return sorted(prod(p**i for (p,_),i in zip(factors,powers))
                  for powers in product(*(range(e+1) for _,e in factors)))


def failure(n, primes):
    for k in range(1, min(n,201)):
        rest, t = n-k, 1
        for p in primes:
            if p*p>rest:
                if rest>1:
                    t *= 2
                if t>k+2:
                    return k
                break
            if rest%p:
                continue
            e=0
            while rest%p==0:
                rest//=p
                e+=1
            t*=e+1
            if t*(1+(rest>1))>k+2:
                return k
    raise ArithmeticError(f"no certificate for {n}")


def residue_witnesses():
    witness = bytearray(M)
    for k in range(24,0,-1):
        for d in range(2,316):
            if M%d or d*d+k >= 100000:
                continue
            tau = sum(d%i == 0 for i in range(1,d+1))
            if 2*tau <= k+2:
                continue
            r = k%d
            witness[r::d] = bytes([k])*len(witness[r::d])
    assert witness[0] == 0 and all(witness[1:])
    return witness


if __name__ == "__main__":
    from check import divisor_counts
    counts = divisor_counts(100000)
    largest_small = max(next(k for k in range(1,n) if counts[n-k]>k+2)
                        for n in range(25,100001))
    print("all integers from 25 through 100000 fail by shift", largest_small)
    primes=[p for p in range(2,10001) if all(p%d for d in range(2,isqrt(p)+1))]
    cover = residue_witnesses()
    print("nonzero residue classes covered", len(cover)-1,
          "largest covering shift", max(cover))
    divisors=divisors_from(FACTORIZATION)
    assert divisors[-1]==N
    record=divisors_from([(2,5),(3,3),(5,2),(7,3),(11,1),(13,1),(17,1),(19,1),
                          (23,1),(29,1),(31,1),(37,1),(43,1),(53,2)])
    assert record[-1] == 31622476433310344181600
    prefix=divisors_from([(2,3),(3,4),(5,2),(7,2),(11,2),(13,1),(17,1),(29,1),
                          (71,1),(304245041,1)])
    assert prefix[-1] == 13297456963602241630200
    base_divisors = [v for v in divisors if M%v==0]
    assert len(base_divisors) == 192 and max(base_divisors)==M
    for title,values in [("divisors of 360360", base_divisors),
                         ("proper divisors of the fourteen-prime integer", divisors[:-1]),
                         ("proper divisors of the 17-shift prefix example", prefix[:-1]),
                         ("proper divisors of the example with 22 violations", record[:-1])]:
        structural=0
        shifts=Counter()
        for n in values:
            if n<=24:
                continue
            if n>100000 and n%M:
                structural+=1
                assert cover[n%M] > 0
            else:
                shifts[failure(n,primes)]+=1
        print(title, "total",len(values),"above 24",structural+sum(shifts.values()),
              "structural/direct failures",structural,sum(shifts.values()),
              "largest direct shift",max(shifts))
