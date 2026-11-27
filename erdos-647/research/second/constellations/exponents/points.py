"""Turn finite residue-model survivors into genuine integers and test actual shifts."""
from collections import Counter
from pathlib import Path
from math import prod
from verify import prime_table,v

ROOT=Path(__file__).resolve().parent
T=55440
K=(1,2,3,4,5,6,8,9,10,12,16,18,20,24)

def main():
    points=[]
    for line in (ROOT/'modular.tsv').read_text().splitlines():
        row=list(map(int,line.split()))
        if row[2]!=1:continue
        a,b=row[0]+T*row[5],row[1]+T*row[6]
        if max(a,b)>1000000:points.append((a,b))
    primes=prime_table(2000000);waiting=points.copy();out=[]
    for p in primes:
        if p<17:continue
        nxt=[]
        for a,b in waiting:
            n=5005*pow(2,a+3,p)*pow(3,b+2,p)%p
            k=next((x for x in K if (x!=16 or a>0) and x%p==n),None)
            if k is None:nxt.append((a,b));continue
            D=k*p
            assert 2*prod(1+v(D,q) for q in (2,3,5,p))>k+2
            assert D*D+k<1<<1000000
            out.append((a,b,k,p))
        waiting=nxt
        if not waiting:break
    (ROOT/'points.tsv').write_text(''.join(' '.join(map(str,row))+'\n' for row in out))
    print('genuine exponent pairs outside the million box',len(points),'excluded',len(out),'open',len(waiting))
    print('largest first compulsory prime obstructions',sorted(out,key=lambda x:x[3],reverse=True)[:5]);print('any remaining',waiting[:15])

if __name__=='__main__':main()
