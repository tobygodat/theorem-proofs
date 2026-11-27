"""Matched tail-ranking control on real points with twelve verified probable prime forms."""
import argparse
from collections import defaultdict
import gzip
import json
import random
from statistics import mean,stdev
import subprocess
from design import ROOT
from lift_design import CORE
from score_real import certify,required
import whole

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--block',type=int,default=40);ap.add_argument('--max-pairs',type=int,default=36)
    a=ap.parse_args();groups=defaultdict(list);seen=set()
    # Fixed finished runs make the input sample independent of concurrent searches.
    for phase in ('core0','core1','g0','narrow0','wide0'):
        for f in (ROOT/'runs'/phase).glob('*.hits'):
            for line in f.read_text().splitlines():
                n,mask=map(int,line.split())
                if n in seen or mask.bit_count()!=12:continue
                seen.add(n);extra=16 if n%16==0 else n%128;groups[extra].append((n,mask))
    blocks=[]
    for extra,rows in sorted(groups.items()):
        rows.sort()
        for i in range(0,len(rows)-a.block+1,a.block):blocks.append(rows[i:i+a.block])
    rng=random.Random(6474647);rng.shuffle(blocks);blocks=blocks[:a.max_pairs]
    input_rows=''.join(f'{n} {mask}\n' for rows in blocks for n,mask in rows)
    run=subprocess.run([str(ROOT/'tailrank'),str(ROOT/'cdf.bin')],input=input_rows,capture_output=True,text=True,check=True)
    estimates={}
    for line in run.stdout.splitlines():
        n,mask,risk,minimum=line.split();estimates[int(n)]=(float(risk),int(minimum))
    dif=[]
    with (ROOT/'tail-control.jsonl').open('w') as out:
        for i,rows in enumerate(blocks):
            nbest=min((n for n,m in rows),key=lambda n:(estimates[n],n))
            nref=rows[rng.randrange(len(rows))][0]
            actual=[]
            for arm,n in [('ranked',nbest),('uniform',nref)]:
                d=certify(n);fs={k for k,_ in d['violations_k_and_tau']};outside=fs-required(n)
                assert 14-len(fs&required(n))==12
                score,lower=estimates[n]
                assert lower<=len(outside)
                row={'pair':i,'arm':arm,'n':n,'branch':16 if n%16==0 else n%128,'score':score,'floor_through1024':lower,'outside14':len(outside),'violations':len(fs),'excess':d['max_tau_minus_k_among_violations']}
                print(json.dumps(row),file=out,flush=True);actual.append(len(outside))
            dif.append(actual[1]-actual[0])
            print(i,nbest,nref,*actual,round(mean(dif),3),flush=True)
    print('pairs',len(dif),'mean improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
