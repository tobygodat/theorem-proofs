"""Compute exact counts of after-wheel cofactor budgets at four higher divisor thresholds."""
import argparse
import io
import subprocess
import numpy as np
from design import ROOT
from extended_exact_check import grid

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--axes',type=int,nargs='+',default=[0,1,2,3]);a=ap.parse_args()
    for ax in a.axes:
        for ex in (16,56,120):
            if ax:
                with np.load(grid(ex,ax)) as d:bases=d['base'];codes=d['high'];offset=d['offset']
            else:
                parts=[]
                for slot in (62,64):
                    with np.load(ROOT/'variants'/f'{ex}-{slot}.npz') as d:parts.extend(d['residues'])
                bases=np.array(parts,dtype=np.uint64);codes=np.zeros(len(bases),dtype=np.uint32);offset=np.arange(len(bases)+1)
            s=io.StringIO()
            for j,r in enumerate(bases):
                o,e=map(int,offset[j:j+2]);print(ex,int(r),e-o,*map(int,codes[o:e]),file=s)
            proc=subprocess.run([str(ROOT/'budget_layers'),str(ax)],input=s.getvalue(),text=True,capture_output=True,check=True)
            data=np.loadtxt(io.StringIO(proc.stdout),dtype=np.uint64,ndmin=2)
            assert len(data)==len(codes) and np.all(data[:,1]==codes)
            layer=data[:,2:].astype(np.uint32)
            np.savez_compressed(ROOT/'extended'/f'layers-{ax}-{ex}.npz',base=bases,offset=offset,high=codes,layer=layer)
            m=layer[:,0].min();z=np.argwhere(layer[:,0]==m).ravel()
            print(ax,ex,len(layer),'min/max J3',m,layer[:,0].max(),'num at minimum',len(z),
                  'J4 among J3 minimum',int(layer[z,1].min()),int(layer[z,1].max()),'global minima',layer.min(axis=0).tolist(),flush=True)
if __name__=='__main__':main()
