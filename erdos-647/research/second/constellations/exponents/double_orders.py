"""Two primitive factors at ternary and senary Aurifeuillean orders."""
from functools import cache
from math import gcd,prod
from strong import score,valuation,totient,order_table,order_parts
from rays import divisors

@cache
def gain(w,g):
    ratio=1
    for h in divisors(g):
        if not ((w==2 and h%8==4) or (w==3 and h%12==6) or (w==6 and h%24==12)):continue
        known=order_table(w).get(h,());product=prod(p**valuation(w,h,p) for p in known)
        if h<=700:old=order_parts(w,h)[1]
        else:old=2 if totient(h)-2>=(h*product).bit_length() else 1
        error={2:18,3:9,6:5}[w];degree=totient(h)//2
        def exceeds(x):
            b=x<<error
            return degree>=b.bit_length() or w**degree>b
        ensure=4 if exceeds(h*product) else (2**max(0,2-len(known)) if exceeds(h) else 1)
        # Existing composite-remainder scores may be three. Keep a power-of-two
        # ratio to avoid rounding up when combining independently certified bounds.
        if ensure>=2*old:ratio*=ensure//old
    return ratio

@cache
def fresh(w,d,start_t,step_t):
    F,H={2:(8,4),3:(12,6),6:(24,12)}[w]
    return min(sum((j*t)%F==H for j in divisors(d)) for t in range(start_t%gcd(F,step_t),F,gcd(F,step_t)))

def switch(m,w,T,r):
    emin=r+T*max(0,(900000-r+T-1)//T)
    for j in range(180):
        k=m*w**j;g=gcd(T,r-j);base=score(m,w,g,j)*gain(w,g)
        if base>k+2:return j,g,0,0
        for d in divisors(g):
            if d*max(g,12)>=emin-j:break
            count=len(divisors(d));extra=0
            if emin-j>=d*(65536 if w==2 else 4096):extra=fresh(w,d,((r-j)//d)%24,(T//d)%24)
            if base<<(count+extra)>k+2:return j,g,d,extra
    return None

if __name__=='__main__':
    from rays import params
    from pathlib import Path
    for a in (18,66,78):
        m,w=params('a',a);T=4410806400
        live=[int(v) for v in Path(f'lift-{a}.live').read_text().splitlines()];out=[]
        with open(f'double-{a}.leaves','w') as file:
            for r in live:
                x=switch(m,w,T,r)
                if x:file.write(' '.join(map(str,(a,m,w,T,r,*x)))+'\n')
                else:out.append(r)
        print(a,'opened',len(live),'closed',len(live)-len(out),'remaining',len(out))
        Path(f'double-{a}.live').write_text(''.join(f'{r}\n' for r in out))
