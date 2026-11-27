"""Matched selection by CRT-only scores with and without the obligatory-root correction."""
from collections import defaultdict
import json
import random
from statistics import mean,stdev
from conditioned import ROOT,evaluate
from score_real import certify,required

def main():
    groups=defaultdict(list);seen=set()
    for phase in ('core0','core1','g0','narrow0','wide0'):
        for f in (ROOT/'runs'/phase).glob('*.hits'):
            for line in f.read_text().splitlines():
                n,mask=map(int,line.split())
                if n in seen or mask.bit_count()!=12:continue
                seen.add(n);ex=16 if n%16==0 else n%128;groups[ex].append(n)
    blocks=[]
    for ex,ns in sorted(groups.items()):
        ns.sort();blocks.extend(ns[j:j+40] for j in range(0,len(ns)-39,40))
    rng=random.Random(6474647);rng.shuffle(blocks);blocks=blocks[:36]
    tot=[[],[]];dif=[]
    with (ROOT/'condition-control.jsonl').open('w') as out:
        for j,ns in enumerate(blocks):
            scored={n:evaluate(n) for n in ns}
            choice=[min(ns,key=lambda n:(scored[n][a],n)) for a in (0,1)]
            for a,n in enumerate(choice):
                d=certify(n);fail={k for k,t in d['violations_k_and_tau']};outside=len(fail-required(n))
                tot[a].append(outside)
                print(json.dumps(dict(pair=j,arm=('ordinary','conditioned')[a],n=n,outside14=outside,scores=scored[n])),file=out,flush=True)
            dif.append(tot[0][-1]-tot[1][-1]);print(j,*[r[-1] for r in tot],round(mean(dif),2),flush=True)
    print('means',*(mean(v) for v in tot),'improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
