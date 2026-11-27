"""Generate complete components with n  B-smooth and all primes <= wheel dividing n."""
import argparse
from math import isqrt,prod


def primes(n):
    return [p for p in range(11,n+1) if all(p%d for d in range(2,isqrt(p)+1))]


def core_stream(high, bound, wheel):
    ps=primes(bound)
    base=prod(p for p in ps if p<=wheel)
    if not (13<=wheel<=bound):raise ValueError('unsupported wheel')
    stop=high//2520
    def visit(h, index):
        yield h
        for i in range(index,len(ps)):
            nxt=h*ps[i]
            if nxt>stop:break
            yield from visit(nxt,i)
    yield from visit(base,0)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('upper',type=int);a.add_argument('smooth_bound',type=int);a.add_argument('wheel',type=int)
    args=a.parse_args()
    for h in core_stream(args.upper,args.smooth_bound,args.wheel):
        print(h)
