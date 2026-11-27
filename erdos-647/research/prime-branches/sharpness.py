"""Compute every exception to 4*tau(D(k)) <= k+2 in the finite proof range."""
from design import K, EXTRA, D

def check(offset5):
    stop=2**18
    rough_counts=[0]*stop
    for d in range(1,stop,2):
        if d%5:
            for k in range(d,stop,d):
                rough_counts[k]+=1
    out=[]
    for k in range(1,stop):
        x=k+offset5
        e5=0
        while x%5==0:
            x//=5
            e5+=1
        two=(k+8)&-(k+8)
        divisor_count=two.bit_length()*(e5+1)*rough_counts[k]
        if 4*divisor_count>k+2:
            rough=k
            for p in (2,5):
                while rough%p==0:
                    rough//=p
            out.append((k,two*5**e5*rough,divisor_count))
    if [k for k,d,tau in out]!=list(K+(EXTRA,)) or [d for k,d,tau in out]!=list(D+(9600,)):
        raise ValueError('unexpected exceptions')
    if any(2*tau>k+2 for k,d,tau in out):
        raise ValueError('fixed prime obstruction')
    return out

if __name__=='__main__':
    for offset5 in (30,55):
        print('5-adic offset',offset5,'exceptional (shift, smooth template, divisor count)',check(offset5))
