"""Replay the previously constructed whole-shift proof for each available fourteen-prime root."""
import json
from pathlib import Path
import sys

from certify_route import construction_path

def main():
    if not __debug__:raise RuntimeError('run without -O')
    construction_path()
    import whole
    rows=[]
    hits=Path('recent-connected-hits.tsv').read_text().splitlines()
    selections=sorted(int(row.split()[0]) for row in hits if row.split()[-1]=='14')
    for n in selections:
        files=sorted(Path('../construct/runs').glob(f'*/fourteen-{n}.json'))
        if not files:
            raise ValueError(f'missing whole-shift certificate for {n}')
        result=whole.replay(json.loads(files[0].read_text()))
        if result['n']!=n:raise ValueError('input number mismatch')
        rows.append({'n':n,'source_certificate':str(files[0]),'whole_shift_result':result})
    print(json.dumps(rows,indent=2))

if __name__=='__main__':main()
