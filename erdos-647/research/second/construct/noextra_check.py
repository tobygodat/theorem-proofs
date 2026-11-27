"""Independently check the complete possible shift range at selected CRT classes."""
import math
import numpy as np
from design import ROOT,WHEEL
from lift_design import CORE
from prepare import MODULUS,SMALL
def main():
    divisors={1:1}
    for p,q in zip((2,3,5,7,11,13)+WHEEL,SMALL+WHEEL):
        a=0;v=1;prev=divisors.copy()
        while v<q:
            v*=p;a+=1
            for d,dt in prev.items():divisors[d*v]=(a+1)*dt
    assert max(divisors)==MODULUS
    end=4*divisors[MODULUS]-3
    for ex in (16,56,120):
        for slot in (62,63):
            with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as z:
                rows=z['residues'];expected=z['extra_shift']
                for ix in [0,len(rows)//2,len(rows)-1]:
                    r=int(rows[ix]);v=int(expected[ix]);K=set(CORE+(ex,))
                    bad=[k for k in range(1,end+1) if k not in K and 4*divisors[math.gcd(r-k,MODULUS)]>k+2]
                    assert bad==([v] if v else []),(r,bad,v)
                print(ex,slot,'rays',len(rows),'sampled',3,'checked_up_to',end,flush=True)
if __name__=='__main__':main()
