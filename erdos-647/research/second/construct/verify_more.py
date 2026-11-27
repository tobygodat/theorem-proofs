"""Replay supplementary-prime candidates, checking the additional quotient with a Lucas certificate."""
import json
from pathlib import Path
import sys
from prepare import MODULUS
from supplementary import P
from verify14 import verify,certify,ROOT

def main():
    rays={int(r):(int(e),int(h)) for e,r,h,d in (line.split() for line in (ROOT/'supplement-viable.tsv').read_text().splitlines())}
    for name in sys.argv[1:]:
        f=Path(name);head=verify(f);n=head['n'];ex,h=rays[n%MODULUS]
        c=n-h;t=1;D=1
        for p in P:
            e=0
            while c%p==0:c//=p;D*=p;e+=1
            t*=e+1
        assert 2*t<=h+2 and head['branch']==ex and c not in head['certified_prime_cofactors']
        data=json.loads(f.read_text());certify.certify_prime(c,data['primes']);certify.check({'primes':data['primes'],'cases':[]})
        print(json.dumps(dict(n=n,branch=ex,h=h,supplementary_denominator=D,supplementary_prime=c,tau_at_h=2*t,
                              jointly_certified_primes=15,violations=head['whole_failures'],first=head['first']),separators=(',',':')),flush=True)
if __name__=='__main__':main()
