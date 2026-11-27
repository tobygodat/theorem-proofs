"""Optimize wheel prime support at fixed omitted-prime cutoff and conditioned prime density."""
import argparse
import itertools
import json
import math
import numpy as np
from variants import ALLP,BASE3,CORE,ROOT,TRIPLES,allowed,score_tables,variant

def optimize(triple,extra,x,window,y):
    wheel=BASE3+triple
    k=np.arange(window+1);shifts=CORE+(extra,)
    table=score_tables(wheel,extra,window,x,y,False)
    opts=[allowed(p,shifts) for p in wheel]
    # Compulsory prime density gain per index, relative to using no wheel primes above 13.
    protected=sum(math.log(p/len(rs)) for p,rs in zip(wheel,opts))
    rr=np.zeros(6,dtype=int)
    mask=np.zeros(len(k),dtype=np.uint8)
    for j,p in enumerate(wheel):mask|=((k%p==0).astype(np.uint8)<<j)
    zero=table[k,mask].sum();best=zero
    for trial in range(5):
        before=tuple(rr)
        for j,p in enumerate(wheel):
            mask &= np.uint8(63^(1<<j))
            base=table[k,mask]
            penalties=np.bincount(k%p,weights=table[k,mask|(1<<j)]-base,minlength=p)
            rr[j]=opts[j][np.argmin(penalties[opts[j]])]
            mask|=((k%p==rr[j]).astype(np.uint8)<<j)
        if tuple(rr)==before:break
    best=float(table[k,mask].sum())
    return dict(triple=triple,extra=extra,model_loss=best,aligned_loss=float(zero),
                local_log_gain=protected,joint_loss=best-protected,residues=list(map(int,rr)))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--max-prime',type=int,default=97)
    ap.add_argument('--window',type=int,default=768);ap.add_argument('--select',type=int,default=24)
    args=ap.parse_args();evals=[]
    out=ROOT/'support-scores.jsonl'
    if not out.exists():
        with out.open('w') as f:
            for tri in itertools.combinations([p for p in ALLP if 29<=p<=args.max_prime],3):
                for ex in (16,56,120):
                    d=optimize(tri,ex,3e23,args.window,args.max_prime)
                    print(json.dumps(d,separators=(',',':')),file=f)
    for l in out.read_text().splitlines():evals.append(json.loads(l))
    known=set(TRIPLES)|{(29,31,37)}
    # Alternate the three branches, using the best new support for each.
    selected=[]
    queues={e:sorted([v for v in evals if v['extra']==e],key=lambda v:(v['joint_loss'],v['triple'])) for e in (56,120,16)}
    for i in range(args.select):
        ex=(56,120,16)[i%3];q=queues[ex]
        v=next(v for v in q if tuple(v['triple']) not in known)
        t=tuple(v['triple']);known.add(t)
        selected.append({'index':16+i,'triple':t,'picked_for':ex,'proxy':v['joint_loss']})
    (ROOT/'support-selected.json').write_text(json.dumps(selected,indent=2)+'\n')
    print('assessed',len(evals),'selected',len(selected),flush=True)
    for x in selected:
        for ex in (56,120,16):
            i=x['index']
            if (ROOT/'variants'/f'{ex}-{i}.npz').exists():continue
            variant(ex,i,4096,65536,args.window,3e23,triple=x['triple'],y=args.max_prime)
if __name__=='__main__':main()
