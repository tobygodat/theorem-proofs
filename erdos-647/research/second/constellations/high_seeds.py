"""Combine all upper-tier roots and partition by disjoint invariant cores."""
from collections import defaultdict
from pathlib import Path
import sys
from seeds import core

rows=defaultdict(set)
for file in ('connected2-hits.tsv','recent-connected-hits.tsv'):
    for line in Path(file).read_text().splitlines():
        n,depth,score=map(int,line.split())
        if score>=13:rows[core(n)].add(n)
part=int(sys.argv[1])
if part not in (0,1):raise ValueError('use part 0 or 1')
for h in sorted(rows)[part::2]:
    for n in sorted(rows[h]):print(n)
