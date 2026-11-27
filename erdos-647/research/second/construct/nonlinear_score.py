"""Rank algebraic semiprime templates by their actual congruence roots and parameter density."""
import json
import math
import numpy as np
from design import ROOT,K
from score_real import primes_to
SMALL=(16,9,5,7,11,13)
def batch():
    raw=[tuple(map(int,line.split())) for line in (ROOT/'nonlinear-shapes.tsv').read_text().splitlines()]
    A=np.array([x[0] for x in raw],dtype=np.int64);B=np.array([x[1] for x in raw],dtype=np.int64)
    nhead=len(K);logcorr=np.zeros(len(raw));small=np.ones(len(raw))
    for q in SMALL:
        t=np.arange(q);small*=(((A[:,None]*t+B[:,None])*t%q)==0).sum(axis=1)/q
    for p in primes_to(997):
        if p<=13:
            logcorr-=nhead*math.log1p(-1/p);continue
        ch=np.full(p,-1,dtype=int);ch[0]=0
        for i in range(1,p):ch[i*i%p]=1
        shift=np.array(sorted({k%p for k in K}))
        disc=(B[:,None]**2+4*A[:,None]*shift)%p
        nu=(1+ch[disc]).sum(axis=1)
        z=A%p==0
        nu[z]=np.where(B[z]%p==0,0,len(shift))
        assert np.all(nu<p)
        logcorr+=np.log1p(-nu/p)-nhead*math.log1p(-1/p)
    estimates={}
    for X in (1e30,1e34,1e38):
        # The factor through the six small primes assumes their local quotients
        # attain eligible valuations; it is optimistic for some lifts.
        denom=math.prod(math.log(X/k) for k in K)
        opportunity=small*np.sqrt(X/A)
        expect=opportunity*np.exp(logcorr)/denom
        best=np.argsort(-expect)
        print('X',X,'total unfiltered parameters',sum(opportunity),'sum modeled true14',sum(expect),'best',[(raw[j][:3],float(expect[j])) for j in best[:3]],flush=True)
        estimates[str(X)]=[dict(a=int(A[j]),b=int(B[j]),head_count=raw[j][2],split=raw[j][3:],opportunities=float(opportunity[j]),heuristic_true14=float(expect[j]),log_euler_factor=float(logcorr[j])) for j in best]
    (ROOT/'nonlinear-ranking.json').write_text(json.dumps(estimates,separators=(',',':'))+'\n')
if __name__=='__main__':batch()
