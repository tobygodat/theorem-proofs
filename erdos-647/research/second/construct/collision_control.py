"""Check later violations for collision-selected and matched fourteen-rough controls."""
from collections import defaultdict
import json
import math
import random
from statistics import mean,stdev
from design import ROOT
from prepare import MODULUS,SMALL
from lift_design import CORE
from score_real import certify
from collisions import P0,Q0,primes_to

PS=[p for p in primes_to(251) if MODULUS%p]
def lower(n):
    extra=16 if n%16==0 else n%128
    K=set(CORE+(extra,));counts=[0]*128
    for p in PS:
        for k in range(n%p or p,128,p):counts[k]+=1
    total=0
    for k in range(1,128):
        if k in K or counts[k]==0:continue
        d=math.gcd(n-k,MODULUS);v=d;dt=1
        for p in P0:
            e=0
            while v%p==0:v//=p;e+=1
            dt*=1+e
        if any((dt<<j)>k+2 or ((dt<<(j+1))>k+2 and d*d*251**(j+1)<=n-128) for j in range(1,min(3,counts[k])+1)):total+=1
    return total
def cases(phase):
    ct={}
    for f in (ROOT/'runs'/phase).glob('*.hits'):
        for l in f.read_text().splitlines():
            n,m=map(int,l.split());ct[n]=m.bit_count()
    return ct
def actual(n,level):
    d=certify(n);ex=16 if n%16==0 else n%128
    allfail={k for k,t in d['violations_k_and_tau']};K=set(CORE+(ex,))
    assert 14-len(allfail&K)==level
    return len(allfail-K),len(allfail),d['max_tau_minus_k_among_violations']
def main():
    allc={};groups=defaultdict(list);yes=[]
    for ph in ['narrow0','wide0']:
        for n,count in cases(ph).items():
            if count!=12:continue
            extra=16 if n%16==0 else n%128
            group=ph,extra;flo=lower(n);allc[n]=flo
            if flo<=1:yes.append((n,group))
            else:groups[group].append(n)
    print('baseline sample',len(allc),'passes threshold',len(yes),flush=True)
    rng=random.Random(6479903);rng.shuffle(yes)
    dif=[];tot=[[],[]]
    with (ROOT/'collision-matched.jsonl').open('w') as out:
        for i,(n,g) in enumerate(yes[:36]):
            # Match on branch, scanned phase, twelve prime tests and nearest available n.
            un=groups[g];ref=min(un,key=lambda m:abs(m-n));un.remove(ref)
            row=[]
            for arm,m in [('selected',n),('control',ref)]:
                outside,allf,e=actual(m,12);row.append(outside)
                print(json.dumps(dict(pair=i,arm=arm,n=m,floor=allc[m],outside14=outside,violations=allf,excess=e)),file=out,flush=True)
            dif.append(row[1]-row[0]);tot[0].append(row[0]);tot[1].append(row[1])
        print('pairs',len(dif),'means',*(mean(s) for s in tot),'mean improvement',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
    with (ROOT/'collision-real13.jsonl').open('w') as out:
        for n,level in sorted(cases('collision2').items()):
            if level<13:continue
            outside,allf,e=actual(n,level)
            print(json.dumps(dict(n=n,prime14=level,outside14=outside,violations=allf,excess=e)),file=out,flush=True)
if __name__=='__main__':main()
