"""Find and independently finite-check two integer choices for each prime coordinate."""

import math
import sys
from array import array
from functools import cache


def tables(limit):
    least = array('I', [0]) * (limit+1)
    for p in range(2, math.isqrt(limit)+1):
        if least[p]:
            continue
        for j in range(p*p, limit+1, p):
            if not least[j]:
                least[j] = p
    tau = array('H', [1]) * (limit+1)
    exp = bytearray(limit+1)
    for x in range(2, limit+1):
        p = least[x] or x
        v = x//p
        if v % p:
            exp[x] = 1
            tau[x] = 2*tau[v]
        else:
            exp[x] = exp[v]+1
            tau[x] = tau[v]//(exp[v]+1)*(exp[x]+1)
    return least, tau


def limit_for(top):
    h = 162**2
    while (h+2)**2 < 162**2*(h+top):
        h *= 2
    return h


def clauses_for(rows, h):
    base = 1
    toggles = []
    for p, left, right in rows:
        base *= min(left, right)
        if left < right:
            toggles.append((-p, left, right))
        elif left > right:
            toggles.append((p, right, left))
    out = []

    def visit(start, v, clause):
        if 2*v > h+2:
            out.append(frozenset(clause))
            return
        for j in range(start, len(toggles)):
            lit, low, high = toggles[j]
            visit(j+1, v//low*high, (*clause, lit))
    visit(0, base, ())
    return out


def constraints(least, tau, offsets, delta, stop):
    @cache
    def factors(n):
        fs = {}
        while n > 1:
            p = least[n] or n
            val = 0
            while n % p == 0:
                n //= p
                val += 1
            fs[p] = val+1
        return fs

    result = set()
    for a in offsets:
        for h in range(1, stop+1):
            x = a+h
            if 2*tau[x]*tau[x+delta] <= h+2:
                continue
            lo = factors(x)
            hi = factors(x+delta)
            rows = [(p,lo.get(p,1),hi.get(p,1)) for p in lo.keys() | hi.keys()]
            result.update(clauses_for(rows, h))
    return result


def solve(clauses):
    import pycosat
    primes = sorted({abs(k) for row in clauses for k in row})
    ids = {p:i+1 for i,p in enumerate(primes)}
    cnf = [[ids[abs(k)] if k>0 else -ids[-k] for k in row] for row in clauses]
    sol = pycosat.solve(cnf)
    if sol == 'UNSAT':
        return None
    assert isinstance(sol,list)
    F = {primes[k-1] for k in sol if k>0}
    for p in sorted(F.copy(),reverse=True):
        trial = F-{p}
        if all(any((k>0)==(abs(k) in trial) for k in row) for row in clauses):
            F = trial
    return F


def verify(least, tau, offsets, delta, stop, F):
    # Start from both ordinary divisor tables, then switch each exceptional prime.
    for a in offsets:
        values = list(tau[a+1:a+stop+1])
        for p in F:
            for shift, keep in ((0,False),(delta,True)):
                base = a+shift
                for h in range((-base)%p or p,stop+1,p):
                    x = base+h
                    e = 0
                    while x%p==0:
                        e += 1
                        x //= p
                    if keep:
                        values[h-1] *= e+1
                    else:
                        assert values[h-1]%(e+1)==0
                        values[h-1] //= e+1
        assert all(2*v<=h+2 for h,v in enumerate(values,1))


def main():
    E, base, *deltas = map(int,sys.argv[1:])
    offsets = [base,base+E]
    stop = limit_for(max(offsets)+max(deltas))
    least,tau = tables(max(offsets)+max(deltas)+stop)
    for d in deltas:
        early = constraints(least,tau,offsets,d,180)
        if solve(early) is None:
            print('early rejection',E,base,d,flush=True)
            continue
        clauses = constraints(least,tau,offsets,d,stop)
        F = solve(clauses)
        if F is None:
            print('rejection',E,base,d,flush=True)
            continue
        verify(least,tau,offsets,d,stop,F)
        print('verified',E,base,d,'finite limit',stop,'prime choices',sorted(F),flush=True)
        return


if __name__ == '__main__':
    main()
