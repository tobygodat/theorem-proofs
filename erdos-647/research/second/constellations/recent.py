"""Snapshot finished local construction batches as secondary prime-transfer sources."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys

def snapshot():
    groups={}
    seeds=set()
    for group in sorted(Path('../construct/runs').iterdir()):
        counts=Counter()
        for log in group.glob('*.log'):
            hit=log.with_suffix('.hits')
            if not hit.is_file() or 'indices ' not in log.read_text():continue
            counts['completed_batches']+=1
            for row in hit.read_text().splitlines():
                n,flags=map(int,row.split())
                if n<=10**22 or n%360360:continue
                seeds.add(n)
                counts[flags.bit_count()]+=1
        groups[group.name]=dict(counts)
    bulk=''.join(f'{n}\n' for n in sorted(seeds))
    print(json.dumps({'groups':groups,'distinct_seeds':len(seeds),
                      'decimal_line_sha256':sha256(bulk.encode()).hexdigest()},indent=2),file=sys.stderr)
    print(bulk,end='')

if __name__=='__main__':snapshot()
