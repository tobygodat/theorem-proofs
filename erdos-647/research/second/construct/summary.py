"""Summarize completed batches and replayable all-shift results."""
import json
import re
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parent
for d in sorted((ROOT/'runs').iterdir()):
    files=sorted(d.glob('*.log'))
    total,rows,raw_hits=0,0,Counter()
    for f in files:
        line=f.read_text().splitlines()[0]
        total+=int(re.search(r'\bindices (\d+)',line)[1])
        hit=f.with_suffix('.hits')
        for l in hit.read_text().splitlines():raw_hits[int(l.split()[1]).bit_count()]+=1
    print(d.name,len(files),total,dict(sorted(raw_hits.items())))
for f in sorted((ROOT/'runs').glob('*/fourteen-*.result')):
    r=json.loads(f.read_text()); n=r['n']; ex=16 if n%16==0 else n%128
    print('ALL14',n,ex,r['count_of_violations'],r['max_tau_minus_k_among_violations'],r['violations_k_and_tau'][0] if r['violations_k_and_tau'] else None)
