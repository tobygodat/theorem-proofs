from pathlib import Path
import json
from shadow_direct import BASE,qualifies,table,targets

for h,negative in [(7,True),(4,False),(8,True)]:
    roots=json.loads(Path(f'direct-{h}-{negative}.json').read_text()); top=0 if negative else h+1
    options=[(x,y) for x in range(-h,top) for y in range(-h,top) if min(x,y)<0]
    for q in (13,23,17,19,29,31,37,41,43,47,53,59,61,67,71,73,79,83):
        new=[]
        for a,b,raw in roots:
            state=tuple(tuple(z) for z in raw);count=0
            for z in options:
                if qualifies(BASE+(q,),h,state+(z,)) is None:break
                count+=1
            if count<len(options):new.append((a,b,raw))
        roots=new;print(h,negative,q,'left',len(roots),flush=True);table.cache_clear();targets.cache_clear()
        if not roots:break
    Path(f'extended-{h}-{negative}.json').write_text(json.dumps(roots))
