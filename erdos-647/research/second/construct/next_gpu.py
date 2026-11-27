"""Run the next disjointly scheduled GPU phases and stop the pipeline on any witness."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import numpy as np
from design import ROOT
def complete_prior():
    d=ROOT/'runs'/'variants0'
    files=d.glob('15-16-*.log')
    return sum(int(re.search(r'rows (\d+)',p.read_text())[1]) for p in files)>=65536
def tune():
    f=ROOT/'tuning.json'
    if f.exists():return json.loads(f.read_text())['chosen']
    with np.load(ROOT/'variants'/'16-60.npz') as a:rs=a['residues'][:48];m=int(a['modulus'][0])
    Mcount=2**27
    rows=''.join(f'{m} {int(r)} {(10**23-int(r))//m} {Mcount}\n' for r in rs)
    sample=[]
    for pack in (137,251):
        for early in (193,401,709,1009):
            for late in (4001,12007,30011):
                start=time.monotonic()
                p=subprocess.run([str(ROOT/'generic_variant'),str(early),str(late),'14','16'],cwd=ROOT,
                    input=rows,capture_output=True,text=True,check=True,env=dict(os.environ,PACK_THROUGH=str(pack)))
                duration=time.monotonic()-start
                sample.append({'pack':pack,'early':early,'late':late,'seconds':duration,'counts':p.stderr.strip()})
    # Retest the four finalists on the same physical rows with reversed order.
    ranked=sorted(sample,key=lambda r:r['seconds'])[:4]
    for r in reversed(ranked):
        start=time.monotonic()
        subprocess.run([str(ROOT/'generic_variant'),str(r['early']),str(r['late']),'14','16'],cwd=ROOT,input=rows,
                    capture_output=True,text=True,check=True,env=dict(os.environ,PACK_THROUGH=str(r['pack'])))
        r['repeat_seconds']=time.monotonic()-start
    favorite=min(ranked,key=lambda r:r['repeat_seconds']+r['seconds'])
    chosen={key:favorite[key] for key in ('pack','early','late')}
    f.write_text(json.dumps({'indices':Mcount*len(rs),'chosen':chosen,'runs':sample},indent=2)+'\n')
    return chosen
def launch(tag,begin,end,lo,hi,keep,mode,config):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PACK_THROUGH=str(config['pack']),SIEVE_BINARY='generic_variant')
    args=[sys.executable,str(ROOT/'multi_hunt.py'),tag,str(begin),str(end),str(lo),str(hi),'--keep',str(keep),'--emit','14',
          '--early',str(config['early']),'--deep',str(config['late']),mode]
    print('launch',tag,flush=True)
    with (ROOT/f'{tag}.log').open('a') as f:subprocess.run(args,cwd=ROOT,env=env,stdout=f,check=True)
if __name__=='__main__':
    while not complete_prior():time.sleep(2)
    config=tune();print('chosen',config,flush=True)
    lo=10**22+10**18+1
    launch('aligned0',60,61,lo,12*10**23,1500,'--variant',config)
    launch('deep0',40,52,lo,7*10**24,65536,'--variant',config)
    launch('variants1',16,40,lo,32*10**23,65536,'--variant',config)
    launch('fine0',0,12,5*10**24+1,2*10**25,196608,'--fine',config)
