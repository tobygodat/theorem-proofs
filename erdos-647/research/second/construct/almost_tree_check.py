"""Verify the almost-prime lower bound on disjoint cylinders and every exceptional class."""
from collections import Counter,defaultdict
import gzip
import json
import math
import subprocess
from force_tree_check import CORE,M,P,ROOT,W

def main():
    rows=json.loads((ROOT/'almost-tree.json').read_text());caps={x['branch']:x['cap'] for x in rows}
    cells=defaultdict(set);endpoints=Counter()
    with gzip.open(ROOT/'almost-certificates.tsv.gz','rt') as f:
        for line in f:
            e,i,r,*hs=map(int,line.split())
            assert r<M[i] and r%360360==0 and (r%16==0 if e==16 else r%128==e)
            assert all(r%p not in {h%p for h in CORE+(e,)} for p in W[:i])
            assert r not in cells[e,i];cells[e,i].add(r)
            assert len(hs)==len(set(hs))==caps[e]+1 and not set(hs).intersection(CORE+(e,))
            endpoints[e]=max(endpoints[e],sorted(hs)[23 if e==16 else 22])
            for h in hs:
                d=math.gcd(r-h,M[i]);td=1
                for p in P[:6+i]:
                    u=0
                    while d%p==0:d//=p;u+=1
                    td*=u+1
                assert d==1 and 8*td>h+2
    for row in rows:
        e=row['branch'];choices=[p-len({h%p for h in CORE+(e,)}) for p in W]
        for i in range(7):
            for r in cells[e,i]:assert all(r%M[j] not in cells[e,j] for j in range(i))
        cover=sum(len(cells[e,j])*math.prod(choices[j:]) for j in range(7))
        source={int(r):v for r,v in json.loads((ROOT/f'almost-minima-{e}.json').read_text()).items()}
        for r in source:assert all(r%M[j] not in cells[e,j] for j in range(7))
        req=''.join(f'{e} 0 {r} 0\n' for r in source)
        res=subprocess.run([str(ROOT/'extended_direct'),'8','list'],input=req,text=True,capture_output=True,check=True)
        for r,line in zip(source,res.stdout.splitlines(),strict=True):
            branch,ax,actual,high,count,first,last,*hs=map(int,line.split())
            assert (branch,ax,actual,high,last)==(e,0,r,0,589821) and hs==source[r] and len(hs)==count
            endpoints[e]=max(endpoints[e],hs[23 if e==16 else 22])
        assert cover+len(source)==row['total'] and cover==row['covered']
        print(e,'covered',cover,'remaining',len(source),'direct_minimum',min(map(len,source.values())),'maximum_needed_h',endpoints[e],flush=True)
if __name__=='__main__':main()
