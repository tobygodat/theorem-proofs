"""Count the union of all four scans, accounting for intersecting progressions."""
from collections import defaultdict
import json

from crt import rows
from reproduce import BATCH_BOUNDS, fixed_jobs


def ap_count(lo, hi, m, r):
    if lo > hi:
        return 0
    return (hi-r)//m - (lo-1-r)//m


def coverage():
    jobs = list(fixed_jobs())
    start = 10**22+1
    grouped = defaultdict(list)
    for _, _, branch, m, r, t, count, *_ in jobs:
        grouped[branch,m,r].append((t,t+count))
    by_branch = defaultdict(list)
    for (branch,m,r), pieces in grouped.items():
        pieces.sort()
        assert pieces[0][0] == (start-1-r)//m+1
        assert all(a[1] == b[0] for a,b in zip(pieces,pieces[1:]))
        high = r+m*(pieces[-1][1]-1)
        by_branch[branch].append((high,m,r))
    regions = {}
    fixed_count = 0
    for branch, values in by_branch.items():
        values.sort()
        lo = start
        regions[branch] = []
        for high,m,r in values:
            # The moduli nest, with compatible residues, and the denser class ends sooner.
            assert all(m2%m==0 and r2%m==r for h2,m2,r2 in values if h2>=high)
            fixed_count += ap_count(lo, high, m, r)
            regions[branch].append((lo,high,m,r))
            lo = high+1
    batch_m = 64*27*25*49*11*13*17*19*23*29*31*37*41
    assert BATCH_BOUNDS[3][1]+1 == BATCH_BOUNDS[4][0]
    batch_high = BATCH_BOUNDS[4][1]
    classes = batch_count = overlap = 0
    for r,t,c in rows(0,1,start,batch_high):
        classes += 1
        batch_count += c
        for a,b,m,r0 in regions[56]:
            assert batch_m%m == 0
            if r%m == r0:
                overlap += ap_count(max(start,a), min(batch_high,b),batch_m,r)
    return {"fixed_passes_total":sum(x[6] for x in jobs),
            "fixed_distinct":fixed_count, "batch_classes":classes, "batch_distinct":batch_count,
            "fixed_batch_overlap":overlap, "total_multiplier_tests":sum(x[6] for x in jobs)+batch_count,
            "distinct_n":fixed_count+batch_count-overlap}


if __name__ == "__main__":
    print(json.dumps(coverage(), indent=2))
