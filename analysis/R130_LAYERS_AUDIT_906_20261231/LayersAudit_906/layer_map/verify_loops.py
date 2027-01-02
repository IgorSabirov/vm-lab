from pathlib import Path
src=(Path(__file__).parent/'verify_cascade.py').read_text()
exec(src.split('cases=[]')[0])
import mpmath as mp
from bisect import bisect_left
mp.mp.dps=65
r=mp.exp(1j);z=r**72
def block(t):
    x=0
    for v in t:x=r*x+v
    return (r-1)*x/2
def angle(x):return float(mp.arg(x))
def approx(h):return complex(math.cos(h),math.sin(h))
H=100000
mesh=sorted((math.remainder(j*72,math.tau),j) for j in range(1,H+1))
def nearest(theta,past):
    phase=math.remainder(theta-72*past,math.tau)
    idx=bisect_left(mesh,(phase,-1))
    candidates=[mesh[idx-1],mesh[idx%H]]
    return past+min(candidates,key=lambda v:abs(math.remainder(v[0]-phase,math.tau)))[1]
def choose(C,A,U):
    c,a,u=map(float,map(abs,[C,A,U]));theta=angle(-C)
    assert c*a*u>0
    if abs(a-u)<c<a+u:
        ta=theta+math.acos((a*a+c*c-u*u)/(2*a*c))
        tu=[theta-math.acos((u*u+c*c-a*a)/(2*u*c))]
    else:
        k=2
        while k*u<abs(a-c):k+=2
        ta=theta
        p=theta if c>=a else theta+math.pi
        g=math.acos(abs(c-a)/(k*u))
        tu=[p+g,p-g]*(k//2)
    assert abs(complex(C)+a*approx(ta)+u*sum(map(approx,tu)))<1e-10
    j=0;slots=[]
    for p in tu:
        j=nearest(p-angle(U),j);slots.append(j)
    n=nearest(ta-angle(A),j)
    return n,slots
plans={int(x['row']):x for x in read(out/'optimal_checked.csv')}
summary=[]
for q in read(out/'loop20.csv'):
    i=int(q['row'])
    assert q['verdict']=='1'
    F,W,_=simulate(i,q['plan'],72,True)
    H0,B,t=simulate(i,plans[i]['program'],72)
    assert H0==F and F[0]!=0 and any(x!=y for x,y in zip(F,W))
    f,b,u=block(F),block(B),block([x-y for x,y in zip(W,F)])
    a=-z*f/(1-z);c=b-a
    n,J=choose(c,a,u)
    residual=c+a*z**n+u*sum(z**j for j in J)
    # Independent composition in chronological order, propagating each gap by its exact geometric sum.
    t=0;y=mp.mpc(0)
    for h in sorted(n-j for j in J):
        assert h>=t
        y=z**(h-t)*y+f*(1-z**(h-t))/(1-z)
        y=z*y+block(W);t=h+1
    y=z**(n-t)*y+f*(1-z**(n-t))/(1-z)
    y=z*y+b
    assert abs(y-residual)<mp.mpf('1e-50')
    summary.append([i,float(abs(c)),float(abs(a)),float(abs(u)),len(J),n,' '.join(str(n-j) for j in reversed(J)),72*(n+1),float(abs(y)),int(q['edits'])*len(J)+int(plans[i]['price'])])
assert len(summary)==16
write('loops_checked.csv','row abs_C abs_A abs_U loops prior_blocks loop_indices_0based transitions residual price',summary)
print('loops',C.Counter(q[4] for q in summary),'max residual',max(q[8] for q in summary),'max blocks',max(q[5] for q in summary))
