from ray_scan import scan
from collections import Counter
from sys import argv
max_u=int(argv[1]) if len(argv)>1 else 101
periods=[120,720,5040,55440,720720]
uncertain=[]; stages=Counter();largest=1
for u in range(1,max_u+1,2):
    m=45045*u;alive=[0];old=1
    for period in periods:
        pending=[r+old*j for j in range(period//old) for r in alive]
        alive,cert=scan(m,period,10000,256,pending)
        largest=max(largest,max((d for _,_,d in cert),default=1))
        if not alive: stages[period]+=1;break
        old=period
    else:uncertain.append((u,len(alive),alive[:4]));print('open',uncertain[-1],flush=True)
print('odd parts tested', (max_u+1)//2, 'closed',dict(stages),'unclosed',len(uncertain),'largest d',largest)
