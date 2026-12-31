"""Finite-distance diagnostics. Complex amplitude with common start, and magnitude alone."""
from common import *
import mpmath as mp
mp.mp.dps=65
r=mp.exp(1j); B=(r-1)/2
@memo(None)
def calculate(t):
    z=mp.mpc(0)
    for k in t[::-1]:z=r*z+B*(k-8)
    return z
@memo(None)
def autocorr(t):
    p=[k-8 for k in t]
    return tuple(sum(u*v for u,v in zip(p,p[j:])) for j in range(len(p)))
def fmt(a):return mp.nstr(a,17)
rows=[];cases=[]
for b,h in [(3,0),(3,1),(10,0),(10,1)]:
    group=fibres(b,h)
    for m in [4,10,11,20,72,0]:
        S=1/(1-r**72) if m==0 else mp.mpf(1)
        n=nc=nm=0;bad=set();badm=set();least=None;alt=None
        for y,xs in group.items():
            for x,v in pairs(xs):
                n+=1
                t=d[x][:m or 72];u=d[v][:m or 72]
                A=calculate(t)*S;D=calculate(u)*S
                gap=abs(A-D);rad=abs(abs(A)-abs(D))
                assert (gap<mp.mpf('1e-50'))==(t==u)
                assert (rad<mp.mpf('1e-50'))==(autocorr(t)==autocorr(u))
                if t==u:nc+=1;bad.add(y)
                elif least is None or gap<least[0]:least=(gap,encode(y),encode(x),encode(v))
                if autocorr(t)==autocorr(u):
                    nm+=1;badm.add(y)
                    if m==20 and b==10 and h==1:cases.append([encode(y),encode(x),encode(v),signed(t),signed(u),fmt(gap)])
                elif alt is None or rad<alt[0]:alt=(rad,encode(y),encode(x),encode(v))
        rows.append([b,h,m or 'periodic',n,nc,len(bad),nm,len(badm),fmt(least[0]),fmt(alt[0]),*least[1:]])
write('sensor_field.csv','budget add_clean steps compared equal_complex Y_equal_complex equal_modulus Y_equal_modulus min_positive_complex min_positive_modulus Y X Z',rows)
write('magnitude20.csv','Y X Z past_X past_Z distance',cases)
print(rows[-6:])
