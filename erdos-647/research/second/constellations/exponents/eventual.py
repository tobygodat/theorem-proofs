"""Allow a finite, explicitly verified prefix before each order certificate."""
from math import gcd
from pathlib import Path
from double_orders import score,gain,fresh,divisors
from rays import params
from verify_extra import point

T=4410806400

def best(m,w,r,maxj):
    result=None
    for j in range(maxj+1):
        g=gcd(T,r-j);base=score(m,w,g,j)*gain(w,g);k=m*w**j
        max_td=len(divisors(g))
        if base<<(2*max_td)<=k+2:continue
        if base>k+2:return (900000,j,g,0,0)
        for d in divisors(g):
            td=len(divisors(d));extra=fresh(w,d,((r-j)//d)%24,(T//d)%24)
            for use in (0,extra):
                if base<<(td+use)<=k+2:continue
                cutoff=j+d*max(g+1,13,4096 if use else 0)
                choice=(max(900000,cutoff),j,g,d,use)
                if result is None or choice<result:result=choice
    return result

def main():
    for a in (66,78):
        m,w=params('a',a);rs=[int(s) for s in Path(f'double-{a}.live').read_text().splitlines()];left=[];total=0
        with open(f'eventual-{a}.leaves','w') as f,open(f'eventual-{a}.points','w') as z:
            for r in rs:
                found=best(m,w,r,4000)
                if not found:left.append(r);continue
                lim,j,g,d,extra=found
                first=r+T*max(0,(900000-r+T-1)//T)
                count=max(0,(lim-1-first)//T+1)
                print(a,r,'switch',j,g,d,extra,'prefix',count,flush=True)
                if count>100000:left.append(r);continue
                for e in range(first,lim,T):
                    k,D=point(a,e-2);z.write(f'{a} {e-2} {k} {D}\n');total+=1
                f.write(' '.join(map(str,(a,m,w,T,r,lim,j,g,d,extra)))+'\n')
        Path(f'eventual-{a}.live').write_text(''.join(f'{r}\n' for r in left));print(a,'left',len(left),'prefix points',total,flush=True)

if __name__=='__main__':main()
