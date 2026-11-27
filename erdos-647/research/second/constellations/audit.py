"""Independent small reconstructions for the reverse scans, graph and transfer certificates."""
from collections import Counter
from math import gcd, prod
from pathlib import Path
import json
import subprocess
from certify_route import check, ks
from transfer import K, M, shapes

BASE=(2,3,5,7,11,13)
FORMS=set(shapes())
TRIAL=[p for p in range(17,252) if all(p%j for j in range(2,int(p**0.5)+1))]
N0=77733076741658784646200


def stages(n):
    if n%16 and n%64!=56:return {}
    passes={}
    for k in ks(n):
        q=n-k
        for p in BASE:
            while not q%p:q//=p
        d=(n-k)//q
        if (k,d) not in FORMS or q<2 or any(q%p==0 for p in TRIAL):continue
        if k in (8,24) and (d==k)!=(n%16==0):continue
        if pow(2,q-1,q)==1:passes[k]=q
    return passes


def check_graph():
    seen={N0}
    layer={N0}
    counts=[]
    hist=Counter()
    while layer:
        counts.append(len(layer))
        nxt=set()
        for n in layer:
            ss=stages(n)
            hist[len(ss)]+=1
            received={}
            for q in ss.values():
                for j,e in FORMS:
                    x=e*q+j
                    if x in seen or x%M:continue
                    if x%16 and x%64!=56:continue
                    if j not in ks(x) or (j in (8,24) and (e==j)!=(x%16==0)):continue
                    received.setdefault(x,set()).add(q)
            nxt.update(x for x,v in received.items() if len(v)>=2)
        seen.update(nxt)
        layer=nxt
    assert counts==[1,16,9,1] and hist[14]==1
    return {'complete_component_depth_sizes':counts,'scores':dict(sorted(hist.items()))}


def check_lattice():
    h=N0
    for p in (2,3,5,7):
        while h%p==0:h//=p
    lo,hi=10**22,10**25
    all_ns=set()
    def generate(n,primes):
        if n>hi:return
        if not primes:
            if n>lo:all_ns.add(n)
            return
        p=primes[0]
        while n<=hi:
            generate(n,primes[1:])
            n*=p
    generate(h*2520,(2,3,5,7))
    direct={n for n in all_ns if len(stages(n))>=12}
    result=subprocess.run(['./lattice',str(lo),str(hi),'2'],input=str(h)+'\n',text=True,
                          capture_output=True,check=True)
    fast={int(l.split()[0]) for l in result.stdout.splitlines()}
    raw=int(result.stderr.split(' raw ')[1].split()[0])
    assert raw==len(all_ns) and fast==direct and N0 in direct
    return {'rough_core':h,'exclusive_lower':lo,'inclusive_upper':hi,'examined':raw,'passing_12':sorted(direct)}


def check_unrestricted():
    seen={N0}
    layer={N0}
    sizes=[]
    while layer:
        sizes.append(len(layer))
        nxt=set()
        for n in layer:
            primes=set()
            for k,d in FORMS:
                if n<=k or (n-k)%d:continue
                q=(n-k)//d
                if q>=17 and gcd(q,M)==1 and all(q%p or q==p for p in TRIAL) and pow(2,q-1,q)==1:
                    primes.add(q)
            received={}
            for q in primes:
                for x in {d*q+k for k,d in FORMS}:
                    if x not in seen:received.setdefault(x,set()).add(q)
            nxt.update(x for x,common in received.items() if len(common)>=2)
        seen.update(nxt)
        layer=nxt
    assert sizes==[1,41,13,4] and len(seen)==59
    return {'depth_sizes':sizes,'total':len(seen),'minimum':min(seen),'maximum':max(seen)}


def checked_primes():
    doc=json.loads(Path('certificates.json').read_text())
    cases={c['n']:c for c in check(doc)}
    src=2144679348230445147521400
    left=cases[src]['cofactors']
    right=cases[2*src]['cofactors']
    matching=[(k,j,a[1]) for k,a in left.items() for j,b in right.items()
              if a[2] and b[2] and a[1]==b[1]]
    assert len(matching)==10 and all(j==2*k for k,j,q in matching)
    N=1878698017458105296052600
    x=2504930689944140394376440
    assert 3*x==4*N-3*M
    matches=[]
    for k in (4,8,20,24):
        d,q,yes=cases[x]['cofactors'][k]
        assert yes
        j=N%q
        E=(N-j)//q
        assert j==3*(k+M)//4 and E*q+j==N
        matches.append({'source_shift':j,'source_multiplier':E,'destination_shift':k,
                        'destination_multiplier':d,'prime':q})
    return {'maximum_dilation_overlap':matching,'translated_source':N,'translated_target':x,
            'certified_translated_overlap':matches}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    print(json.dumps({'exact_transfers':checked_primes(),'graph':check_graph(),'unrestricted':check_unrestricted(),'lattice':check_lattice()},indent=2))
