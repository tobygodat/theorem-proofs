"""Search square families through a stated parameter limit using certified exclusions."""
from argparse import ArgumentParser
from math import gcd, isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "frontier"))
from verify import divisors, has_too_many_divisors, primes


def main(limit, coefficient):
    trial = primes(4093)
    sieve = [p for p in trial if 13 < p <= 997]
    scale = next(u for u in range(1,360361) if coefficient*u*u%360360 == 0)
    assert all((coefficient*u*u%360360 == 0) == (u%scale == 0) for u in range(360360))
    base = coefficient*scale**2
    shifts = [k for k in range(1, 4*divisors(base)) if 4*divisors(gcd(base,k)) > k+2]
    assert all((997*gcd(base,k))**2 < 4*base-k for k in shifts)
    assert scale-1 > sieve[-1]
    for u in [*range(1, min(limit, isqrt(100000//coefficient))+1), scale]:
        n = coefficient*u*u
        if n > 24:
            assert any(has_too_many_divisors(n-k,k+2,trial,4093) for k in range(1,25))
    bad = {}
    for p in sieve:
        offset = {k % p for k in shifts}
        bad[p] = [t for t in range(p)
                  if base*t*t % p in offset or (scale*t)**2 % p == 1]
    wheel = prod(sieve[:3])
    last = limit//scale
    wheel_count = survivors = 0
    max_shift = 0
    unresolved = []
    inverse = {p: pow(wheel,-1,p) for p in sieve[3:]}
    for a in range(wheel):
        if any(a % p in bad[p] for p in sieve[:3]):
            continue
        start = a if a >= 2 else a+wheel
        size = 1 + (last-start)//wheel
        if size <= 0:
            continue
        wheel_count += size
        mask = bytearray([1])*size
        for p in sieve[3:]:
            for residue in bad[p]:
                i = ((residue-start)*inverse[p]) % p
                if i < size:
                    mask[i::p] = bytes(1+(size-1-i)//p)
        i = mask.find(1)
        while i != -1:
            survivors += 1
            u = scale*(start+wheel*i)
            n = coefficient*u*u
            k = next((k for cap in (43,251,4093) for k in range(1,193)
                      if has_too_many_divisors(n-k,k+2,trial,cap)), None)
            if k is None:
                unresolved.append(u)
                print("UNRESOLVED", u, n, flush=True)
            else:
                max_shift=max(max_shift,k)
            i = mask.find(1,i+1)
    print("c",coefficient,"u from 1 through",limit,"highest n",coefficient*limit**2)
    print("structurally possible parameters for n>100000",last)
    print("after primes 17,19,23",wheel_count,"after all primes through 997",survivors)
    print("largest individually used failing shift",max_shift,"unresolved",len(unresolved))
    return not unresolved


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("limit",type=int)
    parser.add_argument("--coefficient",type=int, choices=[7,14,15,21,30,42], default=21)
    parser.add_argument("--all",action="store_true")
    args=parser.parse_args()
    if args.limit < 1:
        parser.error("positive parameter limit required")
    cases = [7,14,15,21,30,42] if args.all else [args.coefficient]
    raise SystemExit(0 if all(main(args.limit,c) for c in cases) else 1)
