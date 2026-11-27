"""Check general CRT coverage using every multiple of 360360 in two shorter intervals."""
import re
from pathlib import Path
import subprocess
import sys

from certify import probable_prime, primes_to
from frontier import rows
from structure import K, M, smooth_part


def compare(binary, lo, hi, cutoff):
    wheel = M*143*17*19*23
    direct = set()
    passes = [0]*14
    answers = {}
    profiles = set()
    later = [p for p in primes_to(cutoff) if p > 23]
    for n in range((lo+360359)//360360*360360,hi+1,360360):
        if any((n-k)%p==0 for k in K for p in (17,19,23)):
            continue
        parts = [smooth_part(k,n-k) for k in K]
        if any(2*t>k+2 for (_,t),k in zip(parts,K)):
            continue
        direct.add(n)
        ds = tuple(d for d,_ in parts)
        profiles.add(ds)
        if any(any((n-k)%p==0 for k in K) for p in later):
            continue
        passes[0]+=1
        i = 0
        for k,d in zip(K,ds):
            if not probable_prime((n-k)//d):
                break
            i+=1
            passes[i]+=1
        if i:
            answers[n]=i
    generated = list(rows(0,1,lo,hi))
    union = {wheel*t+r for r,start,count in generated for t in range(start,start+count)}
    assert direct == union and len(union) == sum(x[2] for x in generated)
    data = "".join(f"{r} {t} {c}\n" for r,t,c in generated)
    result = subprocess.run([binary,"--batch","23","13",str(cutoff),"-1","1","1"],
                            input=data,text=True,capture_output=True,check=True)
    counted = list(map(int,re.search(r"survivors_of_sieve_and_each_form ([0-9 ]+)",result.stderr)[1].split()))
    observed = {int(row.split()[0]):int(row.split()[2]) for row in result.stdout.splitlines()}
    assert counted==passes and observed==answers
    assert len(profiles)==40
    print("lo",lo,"hi",hi,"profiles",len(profiles),"class-points",len(union),
          "stage counts",passes)


if __name__=="__main__":
    binary=str(Path(sys.argv[1]).resolve())
    compare(binary,10**22+1,10**22+2*10**11,23)
    compare(binary,10**22+10**18-2*10**11+1,10**22+10**18,701)
