"""Classify local admissibility of two fourteen-prime endpoints and their translated bridge."""
from collections import Counter,defaultdict
from math import gcd
from pathlib import Path
import json
from geometry import profiles
from transfer import K,M

P=(2,3,5,7)

def allowed_residues(points,p):
    conditions=[]
    largest=0
    for k,d in points:
        e=0
        while d%p==0:d//=p;e+=1
        conditions.append((k,e))
        if e>=largest:largest,anchor=e,k
    power=p**largest
    modulus=power*p
    residues=[]
    for t in range(p):
        n=(anchor+t*power)%modulus
        if all(gcd(n-k,p**(e+1))==p**e for k,e in conditions):residues.append(n)
    return modulus,tuple(sorted(residues))

def parameter_residues(signature,start,step):
    m,rs=signature
    g=gcd(m,step)
    mod=m//g
    inverse=pow(step//g,-1,mod) if mod>1 else 0
    return mod,tuple(sorted({(((r-start)//g)*inverse)%mod for r in rs if (r-start)%g==0}))

def can_meet(left,right):
    m,ls=left;n,rs=right
    d=gcd(m,n)
    return any((i-j)%d==0 for i in ls for j in rs)

def combine(r,m,s,n):
    d=gcd(m,n)
    if (s-r)%d:return None
    b=n//d
    t=(s-r)//d*pow(m//d,-1,b)%b if b>1 else 0
    return r+m*t,m*b

def main():
    prof=[]
    seen=set()
    for extra,pts in profiles():
        sig=tuple(allowed_residues(pts,p) for p in P)
        if all(rs for m,rs in sig) and (extra,pts) not in seen:
            seen.add((extra,pts));prof.append((extra,dict(pts),sig))
    size=len(prof)
    by_local=[defaultdict(int) for p in P]
    by_branch=defaultdict(int)
    by_shape=defaultdict(int)
    for i,(ex,ds,ss) in enumerate(prof):
        flag=1<<i
        by_branch[ex]|=flag
        for j,sig in enumerate(ss):by_local[j][sig]|=flag
        for kd in ds.items():by_shape[kd]|=flag
    patterns=defaultdict(list)
    for line in Path('two-leg-patterns.txt').read_text().splitlines():
        a,b,c,*v=map(int,line.split());patterns[a,b,c].append(tuple(v))
    outcomes=Counter();admissible=[];witnesses=[]
    for (a,b,c),ps in sorted(patterns.items(),key=lambda item:(max(item[0][:2]),item[0])):
        s0=-(c//M)*pow(a,-1,b)%b if b>1 else 0
        n0=M*s0;x0=M*((a*s0+c//M)//b)
        dn=b*M;dx=a*M
        compat=[]
        for j in range(len(P)):
            dest={sig:parameter_residues(sig,x0,dx) for sig in by_local[j]}
            cm={}
            for sig in by_local[j]:
                src=parameter_residues(sig,n0,dn)
                cm[sig]=sum(ids for ts,ids in by_local[j].items() if can_meet(src,dest[ts]))
            compat.append(cm)
        joint={}
        for es in by_branch:
            allowed=0
            for et,tids in by_branch.items():
                if all(any(all((n0+dn*h-k)%p for k in K+(es,)) and
                               all((x0+dx*h-k)%p for k in K+(et,)) for h in range(p))
                       for p in (17,19,23)):
                    allowed|=tids
            joint[es]=allowed
        found=None
        for pat in ps:
            k,d,j,e,l,f,s,g=pat
            sources=by_shape[k,d];targets=by_shape[s,g]
            while sources:
                bit=sources&-sources;sources^=bit;i=bit.bit_length()-1
                ex,ds,ss=prof[i]
                live=targets&joint[ex]
                for u in range(len(P)):live&=compat[u][ss[u]]
                if live:
                    dest=(live&-live).bit_length()-1
                    found=(i,dest,pat)
                    break
            if found:break
        if not found:
            outcomes['obstructed']+=1
            continue
        outcomes['admissible']+=1;admissible.append((a,b,c))
        i,t,pat=found
        es,sd,ss=prof[i];et,td,ts=prof[t]
        rhs,period=0,1
        for u,p in enumerate(P):
            m,ls=parameter_residues(ss[u],n0,dn)
            v,rs=parameter_residues(ts[u],x0,dx)
            h,step=next(y for left in ls for right in rs if (y:=combine(left,m,right,v)) is not None)
            rhs,period=combine(rhs,period,h,step)
        for p in (17,19,23):
            h=next(h for h in range(p) if all((n0+dn*h-k)%p for k in K+(es,)) and
                   all((x0+dx*h-k)%p for k in K+(et,)))
            rhs,period=combine(rhs,period,h,p)
        witness={'a_b_c':[a,b,c],'source_raw':n0,'source_step':dn,'target_raw':x0,'target_step':dx,
                 'parameter_residue':rhs,'parameter_modulus':period,'source_extra':es,'target_extra':et,
                 'source_denominators':sd,'target_denominators':td,'bridge_slots':pat}
        witnesses.append(witness)
    return {'locally_realisable_profile_count_before_pairing':size,'translated_maps':len(patterns),
            'joint_classification':outcomes,'admissible_maps':admissible,'class_witnesses':witnesses}
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
