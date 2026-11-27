"""Check the 13 shapes and the extra local obstruction, using integer arithmetic."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, log, log1p, prod, exp
from design import K, EXTRA, D, BASE_CLASSES, crt

BASE = 360360
EXPECTED = ((1,), (2,), (3,), (4,), (5,25), (6,), (8,16), (9,27,81),
            (10,50), (12,), (18,54,162), (20,100), (24,48,96))


def tau(x):
    v = 1
    for p in (2, 3, 5, 7, 11, 13):
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        v *= e + 1
    if x != 1:
        raise ValueError("non-smooth argument")
    return v


def nonresidue(k, d):
    # After (n-k)/k = (d/k)u, use a prime dividing n/k.
    return next((p for p in (3,5,7,11,13) if BASE % (p*k) == 0
                 and d % k == 0 and (d//k) % p and
                 pow((-pow(d//k, -1, p)) % p, (p-1)//2, p) == p-1), None)


def primary():
    # An exponent at its cap is already impossible. Explicitly test this.
    modulus = 64 * 243 * 125 * 7 * 11 * 13
    histogram = Counter()
    for i in range(1, modulus // BASE + 1):
        n = BASE * i
        ds = tuple(gcd(modulus, n-k) for k in K)
        if any(2 * tau(d) > k+2 for k,d in zip(K,ds)):
            continue
        for k,d in zip(K,ds):
            assert d%64 and d%243 and d%125
            assert 4*tau(d) > k+2 and nonresidue(k,d)
        histogram[ds] += 1
    shapes = tuple(tuple(sorted({ds[i] for ds in histogram})) for i in range(len(K)))
    joint = ((1,), (2,), (3,), (4,), (5,25), (6,), (8,16), (9,27,81),
             (10,50), (12,), (18,54,162), (20,100), (24,96))
    assert shapes == joint
    # Reconstruct individual options without the constraints at the other shifts.
    for i,k in enumerate(K):
        ds = {gcd(modulus, BASE*j-k) for j in range(1,modulus//BASE+1)}
        allowed = {d for d in ds if 2*tau(d) <= k+2}
        assert tuple(sorted(allowed)) == EXPECTED[i]
    assert len(histogram) == 40 and sum(histogram.values()) == 2750 and D in histogram
    return histogram


def extra_options():
    # If 16|n then tau((n-16)_{p<=13})<=18/2 forces v2<=8.
    # The branches with a higher cap already violate their budget at the cap.
    cases = {
        16: [2**e for e in range(4, 10)],
        56: [2**e * 7**f for e,f in product(range(7,15), range(1,4))],
        120: [2**e * 3 * 5**f for e,f in product(range(7,16), range(1,4))]
    }
    result = {}
    for k,ds in cases.items():
        result[k] = sorted(d for d in ds if 2*tau(d) <= k+2)
        for d in ds:
            assert 4*tau(d) > k+2
            if k == 16:
                # BASE/16 is not integral. Use n/8 == 0 mod 3 and 5,
                # or directly reduce n-16 after removing 2**e.
                assert any(pow(-16 * pow(d,-1,q) % q, (q-1)//2,q)==q-1 for q in (3,5))
            else:
                assert nonresidue(k,d)
    assert max(max(ds) for ds in result.values()) == 245760
    return result


def singular(bound, cutoff=100000):
    ps = bytearray(b'\x01')*(cutoff+1)
    ps[0:2] = b'\x00\x00'
    for p in range(2,isqrt(cutoff)+1):
        if ps[p]:
            ps[p*p::p] = bytes((cutoff-p*p)//p+1)
    for ks,ds in [(K,D),(K+(EXTRA,),D+(9600,))]:
        total = 0
        for p in range(2,cutoff+1):
            if ps[p]:
                nu = 0 if p<=bound else len({k%p for k in ks})
                total += log1p(-nu/p)-len(ks)*log1p(-1/p)
        rate = exp(total) / prod(log(10**22 / d) for d in ds)
        print("forms",len(ks),"wheel",bound,"Euler product through",cutoff, f"{exp(total):.9g}",
              "heuristic per 1e11 at 1e22",f"{rate*1e11:.6g}")


def extra_singular_ratios():
    ps=[p for p in range(17,121) if all(p%j for j in range(2,isqrt(p)+1))]
    def open_roots(p,k):
        return p-len({a%p for a in K+(k,)})
    for top in (13,31,37):
        for k in (16,56):
            ratio=prod(Fraction(open_roots(p,120),open_roots(p,k)) for p in ps if p>top)
            print("wheel",top,"exact S120 / S"+str(k),ratio)


def avoid_fifteenth():
    # The exponent that rises may be arbitrarily high. The Legendre symbol
    # of its extra power only depends on its parity.
    for k,p,q in ((15,5,11),(30,5,11),(60,5,11),(36,3,11),(72,3,13),
                  (7,7,3),(14,7,3),(21,7,3),(28,7,3),(42,7,3)):
        starting={3:3,5:2,7:2}[p]
        unit=k
        while unit%p==0:
            unit//=p
        if k==72:
            unit*=2
        for e in (starting,starting+1):
            d=unit*p**e
            assert 4*tau(d)>k+2 and BASE%(k*q)==0
            assert pow(-pow(d//k,-1,q)%q,(q-1)//2,q)==q-1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use ordinary Python; checks use assertions")
    h = primary()
    print("joint profiles",len(h),"admissible base lifts",sum(h.values()),"of",5400)
    print("individually allowed",dict(zip(K,EXPECTED)))
    print("joint (D8,D24)",sorted({(ds[6],ds[12]) for ds in h}))
    for k,ds in extra_options().items():
        print("extra k", k, "allowed smooth parts",ds)
    r,m = crt(BASE_CLASSES)
    assert all(m%d==0 and (r-k)%d==0 for k,d in zip(K+(120,),D+(9600,)))
    print("base CRT", r, "mod",m,"ordered denominators",D+(9600,))
    avoid_fifteenth()
    extra_singular_ratios()
    for b in (13,31,37,41):
        singular(b)
