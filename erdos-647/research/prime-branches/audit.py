"""Compare the production bit sieve with direct modular marking on small test ranges."""
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import subprocess
from design import K, D
from complete_grid import rows

K=K+(120,)
D=D+(9600,)
HERE=Path(__file__).resolve().parent


def direct(row,cutoff,forms):
    m,r,start,count=row
    low=m*start+r
    primes=[p for p in range(2,cutoff+1) if all(p%d for d in range(2,isqrt(p)+1))]
    alive=bytearray([1])*count
    for p in primes:
        if m%p==0:
            assert all((m//d)%p==0 and (low-k)//d%p for k,d in zip(K,D))
            continue
        for k in K[:forms]:
            first=(k-low)*pow(m,-1,p)%p
            if first<count:
                alive[first::p]=bytes(1+(count-1-first)//p)
    hist=Counter()
    hits=[]
    for j,keep in enumerate(alive):
        if not keep:
            continue
        n=low+j*m
        flags=0
        for i,(k,d) in enumerate(zip(K,D)):
            q,rem=divmod(n-k,d)
            assert rem==0 and gcd(q,360360)==1
            flags|=int(pow(2,q-1,q)==1)<<i
        prefix=next((i for i in range(14) if not (flags>>i&1)),14)
        hist[prefix]+=1
        if prefix>=8 or flags.bit_count()>=12:
            hits.append((n,flags))
    return hist,hits


def main():
    samples=[tuple(map(int,line.split())) for line in (HERE/'first.rows').read_text().splitlines()[:2]]
    extra=next(rows(10**22,2*10**22,35))
    n=42606962150169522825720
    m=samples[0][0]
    known=(m,n%m,n//m-48,65)
    full=43443919145019172099320
    full_row=(extra[0],full%extra[0],full//extra[0]-48,65)
    for i,row in enumerate(samples+[extra,known,full_row]):
        count=(64001,196625,262151,65,65)[i]
        m,r,start,_=row
        a=(m,r,start+17,count)
        cutoff=(127,349,907,907,4001)[i]
        forms=(13,14,13,13,13)[i]
        hist,hits=direct(a,cutoff,forms)
        job=subprocess.run([str(HERE/'search'),str(cutoff),str(forms),'149','8','fermat'],
                           input=' '.join(map(str,a))+'\n',text=True,capture_output=True,check=True)
        actual=list(map(int,job.stderr.split('counts_by_passing_prefix')[-1].split()))
        assert actual==[hist[i] for i in range(15)]
        assert int(job.stderr.split('after_sieve ')[1].split()[0])==sum(hist.values())
        assert [tuple(map(int,s.split())) for s in job.stdout.splitlines()]==hits
        if i==3:
            assert (n,6143) in hits
        if i==4:
            assert (full,8191) in hits
        print('matched',forms,'forms,',count,'indices,',sum(hist.values()),'sieve survivors,',len(hits),'emitted rows')
    print('direct modular marking and Fermat comparison passed')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('use ordinary Python')
    main()
