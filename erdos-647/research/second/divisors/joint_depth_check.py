"""Certify a true square-interval example on each side of its midpoint."""

import json
import math
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "construction"))
import certify


def examples():
    M = 360360
    q = 47
    Q = 2**61-1
    certs = {}
    certify.certify_prime(Q, certs)
    certify.certify_prime(q, certs)
    for k, e in ((44, 1), (29, 3)):
        g = k*q**e
        Y = g*Q
        common = math.gcd(g, M)
        mod = M//common
        residue = -(k//common) * pow(Y//common, -1, mod) % mod
        target = Y+math.isqrt(2*Y)
        P = target+(residue-target) % mod
        while not certify.probable_prime(P):
            P += mod
        certify.certify_prime(P, certs)
        n = Y*P+k
        s = math.isqrt(n)
        tau_g = math.prod(v+1 for p, v in certify.prime_powers(g))
        assert n % M == 0 and Y < P and Y*P == n-k
        assert all(g % p and p > g for p in (Q, P)) and Q != P
        assert 2*(2*tau_g-1) <= k+2 < 4*tau_g
        R = n-s*s
        row = dict(n=n, k=k, Q=Q, P=P, g=g, last_small_divisor=Y, sqrt_floor=s,
                   R=R, depth=s-Y, shell_ratio=R/s, squared_depth_ratio=(s-Y)**2/s,
                   tau=4*tau_g)
        print(json.dumps(row))
    certify.check({"primes": certs, "cases": []})
    return certs


if __name__ == "__main__":
    examples()
