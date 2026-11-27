"""Refine the remaining fixed-a classes with independent period multipliers."""
from pathlib import Path
from sys import argv
import rays
from verify import prime_table

rays.PRIMES=prime_table(400000)
rays.H=2400
T=4410806400

def main():
    for a in (18,66,78):
        m,w=rays.params('a',a)
        live=[int(x) for x in Path(f'slice-{a}.live').read_text().splitlines()]
        with open(f'lift-{a}.leaves','w') as f:
            for q in (1,2,3,5,7,11,13,17,19,23,29,31,37,41,43):
                rest=[];dists=[]
                for i in live:
                    cert=[]
                    for r in range(i,T*q,T):
                        o=rays.ordinary(m,w,T*q,r)
                        if not o:break
                        cert.append((r,*o))
                    if len(cert)==q:
                        for r,k,D in cert:f.write(f'{a} {m} {w} {T*q} {r} O {k} {D}\n')
                    else:rest.append(i)
                live=rest
                print(a,'multiplier',q,'original classes remaining',len(live),flush=True)
                if not live:break
        Path(f'lift-{a}.live').write_text(''.join(f'{r}\n' for r in live))

if __name__=='__main__':main()
