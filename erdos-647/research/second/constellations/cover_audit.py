"""Compare the periodic divisor sieve with direct, independent residue calculations."""
from math import gcd,isqrt
from pathlib import Path
import gzip,json,subprocess
from sandwich import family

def expectations(N,residues,period,bound,horizon,name):
    G,u,s,_=family(name)
    C=u*N+s
    base=2 if name=='dyadic' else 3
    primes=[i for i in range(2,bound+1) if all(i%j for j in range(2,isqrt(i)+1))]
    moduli=[]
    for p in primes:
        cap=1
        while cap*p<=65536:
            m=cap*p*(u if p==2 else 1)
            if p!=base and pow(G,period,m)!=1:break
            cap*=p
        if cap>1:moduli.append((p,cap))
    keep=[]
    for r in residues:
        factors=[1]*(horizon+1)
        representative=r+period*257
        for p,m in moduli:
            actual=((C*pow(G,representative,u*m)-s)%(u*m))//u
            for k in range(1,horizon+1):
                z=gcd(m,actual-k)
                e=0
                while z>1:z//=p;e+=1
                factors[k]*=e+1
        if all(2*factors[k]<=k+2 for k in range(1,horizon+1)):
            keep.append(r)
    return keep


def main():
    results=[]
    for base,L,prefix,name in [(2,27720,'lifted','dyadic'),(3,10080,'ternary','ternary')]:
        cases=[]
        with gzip.open(prefix+'-live.gz','rt') as f:
            for i,line in enumerate(f):
                seed,mask=line.split()
                bits=int(mask,16);rs=[]
                while bits and len(rs)<12:
                    flag=bits&-bits;rs.append(flag.bit_length()-1);bits^=flag
                cases.append((int(seed),rs))
                if i==3:break
        text=''.join(str(n)+' '+' '.join(map(str,rs))+'\n' for n,rs in cases)
        proc=subprocess.run(['./periodic_middle',str(base),str(L),'1999','128','sparse','1'],
                            input=text,text=True,capture_output=True,check=True)
        observed={}
        for row in proc.stdout.splitlines():
            n,*rs=map(int,row.split());observed[n]=rs
        direct={n:expectations(n,rs,L,1999,128,name) for n,rs in cases}
        assert {n:rs for n,rs in direct.items() if rs}==observed
        # Repeat on known surviving classes so the agreement includes positives.
        first=Path(prefix+'-deep.tsv').read_text().splitlines()[0].split()
        n=int(first[0]);rs=list(map(int,first[1:13]))
        assert expectations(n,rs,L,1999,128,name)==rs
        results.append({'family':name,'sampled_open_classes':sum(len(r) for n,r in cases),
                        'additionally_confirmed_surviving_classes':len(rs)})
    return results

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
