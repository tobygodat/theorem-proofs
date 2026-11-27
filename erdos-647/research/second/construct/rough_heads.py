"""Require no free medium prime at 15 and 36 and keep both residual divisor budgets at four."""
import argparse
import itertools
import json
import math
import os
from averaged import cr
from design import ROOT
from multi_hunt import batchrun
from smooth_subsets import POOL, START

def rows(ex, aligned, lo, hi, profiles, bound=79):
    qs0 = (64 if ex == 16 else 128, 27, 25, 7, 11, 13) + START
    for a in profiles:
        for B in itertools.combinations([p for p in POOL if p <= bound], aligned):
            qs = qs0 + B
            ss = (0 if ex == 16 else ex, a) + (0,)*(len(qs)-2)
            step, root = math.prod(qs), cr(qs, ss)
            t = (lo-root+step-1)//step
            c = (hi-root)//step - t + 1
            if c > 0:
                yield c, step, root, t

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('lo', type=int)
    ap.add_argument('hi', type=int)
    ap.add_argument('--aligned', type=int, nargs='+', default=[1,2])
    ap.add_argument('--branches', type=int, nargs='+', default=[16,56,120])
    a = ap.parse_args()
    out = ROOT/'runs'/a.tag
    out.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT/'tuning.json').read_text())['chosen']
    os.environ.update(SIEVE_BINARY='roughheads', PLANT_SHIFTS='15,36')
    for nc in a.aligned:
        for ex in a.branches:
            batch, points, idx = [], 0, 0
            for c, m, r, t in sorted(rows(ex,nc,a.lo,a.hi,(0,18)), reverse=True):
                if batch and points+c > 200_000_000_000:
                    batchrun(out/f'{nc}-{ex}-{idx}',batch,ex,cfg['early'],cfg['late'],14)
                    batch, points, idx = [], 0, idx+1
                batch.append(f'{m} {r} {t} {c} 79 1 1\n')
                points += c
            if batch:
                batchrun(out/f'{nc}-{ex}-{idx}',batch,ex,cfg['early'],cfg['late'],14)
    (out/'COMPLETE').write_text('finished\n')

if __name__ == '__main__':
    main()
