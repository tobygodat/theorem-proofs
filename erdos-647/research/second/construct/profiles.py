"""Choose a rectangular CRT region above 37 for a target conditional acceptance rate."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from high_control import HIGH,K,base_parts,costs,CORE
from prepare import ROOT,filename

def profile(extra,depth,retention,trials=48,limit=65536,x=3e23):
    with np.load(filename(extra,depth)) as a:
        idx=np.linspace(0,min(limit,len(a['residues']))-1,trials,dtype=int)
        rs=a['residues'][idx]
    shifts=CORE+(extra,)
    mandatory=np.array(shifts)-1
    weights={p:np.zeros(p) for p in HIGH}
    for r in rs:
        t,ld=base_parts(int(r));original=costs(t,ld,x)
        for p in HIGH:
            delta=costs(2*t,ld+math.log(p),x)-original
            delta[mandatory]=0.
            weights[p]+=np.bincount(K%p,weights=delta,minlength=p)/trials
    ordered,means={},{}
    for p in HIGH:
        allowed=[v for v in range(p) if all((k-v)%p for k in shifts)]
        ordered[p]=sorted(allowed,key=lambda v:(weights[p][v],v))
        means[p]=sum(weights[p][v] for v in allowed)/len(allowed)
    keep={p:len(vs) for p,vs in ordered.items()}
    prob=1.
    while True:
        choice=None
        for p in HIGH:
            a=keep[p]
            if a<3 or prob*(a-1)/a<retention:continue
            gain=(weights[p][ordered[p][a-1]]-means[p])/(a-1)
            ratio=gain/math.log(a/(a-1))
            candidate=(ratio,-p)
            if choice is None or candidate>choice:choice=candidate
        if choice is None:break
        p=-choice[1];a=keep[p];keep[p]=a-1
        means[p]=(means[p]*a-weights[p][ordered[p][a-1]])/(a-1)
        prob*=(a-1)/a
    out={p:sorted(vals[:keep[p]]) for p,vals in ordered.items() if keep[p]!=len(vals)}
    return prob,out

def label(retention): return f'p{round(1000*retention):03d}'
def profile_file(depth,extra,retention):
    return ROOT/'profiles'/f'{label(retention)}-{depth}-{extra}.txt'
def main():
    ap=argparse.ArgumentParser();ap.add_argument('begin',type=int);ap.add_argument('end',type=int)
    ap.add_argument('--retention',type=float,nargs='+',default=[.2]);ap.add_argument('--trials',type=int,default=48)
    args=ap.parse_args();(ROOT/'profiles').mkdir(exist_ok=True)
    for i in range(args.begin,args.end):
        for ex in (120,56,16):
            for ret in args.retention:
                dst=profile_file(i,ex,ret)
                if dst.exists():continue
                pr,out=profile(ex,i,ret,args.trials)
                text=''.join(f'{p} {len(rs)} '+' '.join(map(str,rs))+'\n' for p,rs in out.items())
                dst.with_suffix('.part').write_text(text);dst.with_suffix('.part').replace(dst)
                print(i,ex,pr,len(out),flush=True)
if __name__=='__main__':main()
