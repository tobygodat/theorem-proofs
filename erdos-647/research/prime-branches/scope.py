"""Count searched lattice points and independently account for every overlapping row."""
import json
from pathlib import Path
from design import BASE_CLASSES, PRIMES, crt
from grid import roots, rows as grid_rows
from complete_grid import rows as complete_rows

HERE=Path(__file__).resolve().parent
LO=10001000000000000000000
MID=65000000000000000000000
HI=80000000000000000000000
RANKS=(4,5,8,12,15,20)


def scanned(name):
    words=(HERE/'runs'/(name+'.log')).read_text().splitlines()[0].split()
    return {k:int(words[words.index(k)+1]) for k in ('rows','indices','after_sieve')} | {
        'all_14_pass_screen':int(words[-1]),
        'all_13_pass_screen':sum(map(int,words[-2:]))
    }


def count_progressions(rows):
    number=total=0
    for m,r,t,count in rows:
        number+=1
        total+=count
    return number,total


def main():
    first=[tuple(map(int,s.split())) for s in (HERE/'first.rows').read_text().splitlines()]
    m1=first[0][0]
    R={r for m,r,t,length in first}
    assert len(R)==len(first) and all(m==m1 for m,r,t,length in first)
    for m,r,t,length in first:
        assert t==-((r-LO)//m)
        assert t+length==(450000000000000000000000-r)//m+1
    choices={p:set(roots(p)[:w]) for p,w in zip(PRIMES,RANKS)}
    runs={name:scanned(name) for name in ('first','grid','extension','complete-0','complete-35','lift95-0','lift95-35')}
    assert count_progressions(first)==(runs['first']['rows'],runs['first']['indices'])
    for name,(lo,hi) in [('grid',(LO,MID)),('extension',(MID+1,210000000000000000000000))]:
        count=count_progressions(grid_rows(RANKS,lo,hi,(m1,R)))
        assert count==(runs[name]['rows'],runs[name]['indices'])
    overlap=0
    classes=[]
    for r5 in (70,95):
        for r7 in (0,35):
            parts=[(r5,125) if d==125 else (r7,49) if d==7 else (r,d) for r,d in BASE_CLASSES]
            r0,m0=crt(parts)
            raw=(HI-r0)//m0-(LO-1-r0)//m0
            name=('complete-' if r5==70 else 'lift95-')+str(r7)
            rows=indices=previous=0
            for m,r,start,count in complete_rows(LO,HI,r7,r5):
                rows+=1
                indices+=count
                if r5!=95:
                    continue
                if r%m1 in R:
                    previous+=count
                    continue
                if all(r%p in choices[p] for p in (17,19,23,29,31)):
                    # The earlier two grid passes cover adjacent intervals.
                    # t runs over exactly cnt integers in each selected class mod 37.
                    inv=pow(m,-1,37)
                    for a in choices[37]:
                        t=((a-r)*inv-start)%37
                        if t<count:
                            previous+=1+(count-1-t)//37
            assert rows==runs[name]['rows'] and indices==runs[name]['indices']
            classes.append({'r5':r5,'r7':r7,'R':r0,'M':m0,'raw_n':raw,'wheel_n':indices,
                            'earlier_overlap':previous,'all_14_survived':runs[name]['all_14_pass_screen']})
            overlap+=previous
    visit=sum(x['indices'] for x in runs.values())
    print(json.dumps({'runs':runs,'exhaustive_interval_inclusive':[LO,HI],
                      'complete_classes':classes,'raw_n_in_complete_classes':sum(c['raw_n'] for c in classes),
                      'index_tests':visit,'repeated_indices':overlap,'distinct_wheel_indices':visit-overlap},indent=2))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('use ordinary Python')
    main()
