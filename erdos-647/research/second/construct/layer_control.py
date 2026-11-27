"""Compare exact layer-weighted high CRT choices to uniform choices within the same zero-extra family."""
import gzip
import json
import math
import random
from statistics import mean,stdev
import numpy as np
from design import ROOT,rough_model
from extended_exact_hunt import project
from extra_wheel import MODULUS,HIGH
from score_real import required
import whole
def main():
    rng=random.Random(64724816);store={};dist,res=rough_model()
    for ex in (16,56,120):
        with np.load(ROOT/'extended'/f'layers-3-{ex}.npz') as d:store[ex]={k:d[k] for k in d}
    inv=pow(MODULUS,-1,HIGH);M=MODULUS*HIGH;v=[[],[]]
    with (ROOT/'layer-control.jsonl').open('w') as out,gzip.open(ROOT/'layer-control-certificates.jsonl.gz','wt') as cert:
        for j in range(48):
            ex=(16,56,120)[j%3];t=rng.randrange((10**25+M-1)//M,9*10**25//M);data=store[ex]
            bi=rng.randrange(len(data['base']));r=int(data['base'][bi]);s,e=map(int,data['offset'][bi:bi+2])
            u=round(res*math.log(t*M/100)/math.log(47));weights=np.log(dist[3:7,u]/dist[2:6,u])
            loss=data['layer'][s:e]@weights;tiny=s+int(np.argmin(loss));baseline=rng.randrange(s,e)
            for arm,index in enumerate((tiny,baseline)):
                high=int(data['high'][index]);n=M*t+project(r,high,MODULUS,HIGH,inv);d=whole.make(n);v0=whole.replay(d)
                bad=len({x for x,td in v0['violations_k_and_tau']}-required(n));v[arm].append(bad)
                print(json.dumps(dict(pair=j,arm=arm,ex=ex,n=n,layers=list(map(int,data['layer'][index])),loss=float(loss[index-s]),outside14=bad)),file=out,flush=True)
                print(json.dumps(d,separators=(',',':')),file=cert)
            print(j,v[0][-1],v[1][-1],flush=True)
    dif=[a-b for a,b in zip(v[1],v[0])]
    print('means',*[mean(x) for x in v],'delta',mean(dif),'sd',stdev(dif),'wins/ties/losses',sum(x>0 for x in dif),sum(x==0 for x in dif),sum(x<0 for x in dif),flush=True)
if __name__=='__main__':main()
