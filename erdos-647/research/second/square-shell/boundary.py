"""Compare independent divisor-pair counts with the periodic formula at both ends of the shell."""
from math import isqrt, lcm


def run(D):
    period=lcm(*range(1,D+1))
    start=D*D-2*D+3
    stop=(D+1)**2
    counts=[0]*(stop-start)
    for d in range(1,D+1):
        for m in range(start+(-start)%d,stop,d):
            counts[m-start]+=1
    differences=[]
    for m,small in enumerate(counts,start):
        root=isqrt(m)
        tau=2*sum(m%d==0 for d in range(1,root+1))-(root*root==m)
        c=2*small-((m-D*D)%period==0)
        if c!=tau: differences.append((m,c-tau))
        assert tau<=c
    assert differences==[(D*D-D,2)]
    for t in [0,-1,-D,D*D]:
        direct=lambda n: 2*sum(n%d==0 for d in range(1,D+1))-((n-D*D)%period==0)
        assert direct(t)==direct(t+period)==direct(t-period)
    assert direct(0)==2*D
    print("D",D,"tested",stop-start,"positive arguments; sole excess",differences)


for D in [1024,1025,2048]:
    run(D)
