"""Full named amplitudes without matrix products. Only tree and port operations shared.
Independent quench means from incoming and outgoing vectors, optional removal of cross terms."""
from pathlib import Path
from collections import defaultdict
from itertools import product
import law,sys,math,csv,cmath
from math import pi
def R(x):return len(x)+sum(bool(m&4)+bool(m&8)for _,m in x)
def S(x):return tuple((u,4*(m%4)+m//4)for u,m in x)
def I(x):return law.rot(r.geom(x))
def toggles(x):return [j for j,(i,v)in enumerate(x) if v&5 and v&10 and v>>2]
def toggle(x,k):
    u,m=x[k]
    return x[:k]+((u,m^(m//4)),)+x[k+1:]
def terms(x,name,s,g):
    if name=='Q':yield law.rot(r.move(x,s)),1
    if name=='N':yield x,cmath.exp(-1j*s*(5-R(x)))
    if name in ('S','I'):
        y=(S if name=='S'else I)(x)
        yield y if R(y)<=5 else x,1
    if name=='P':
        opts=toggles(x)
        h=(1+s*1j)/2
        for z in product((True,False),repeat=len(opts)):
            y=x;b=1
            for j,t in zip(opts,z):
                if t:y=toggle(y,j);b*=1-h
                else:b*=h
            yield y,b
    if name=='J':
        y=I(x)
        if abs(len(x)-len(y))!=1 or R(y)>5:yield x,1;return
        theta=math.sqrt(5-min(R(x),R(y)))*g
        yield x,math.cos(theta)
        if g:yield y,-s*1j*math.sin(theta)
def hamiltonian(v,name,s,g):
    if name=='Q':return pi/2
    if name=='N':return s*sum(abs(b)**2*(5-R(x))for x,b in v.items())
    if name=='J':return 2*s*g*sum(math.sqrt(6-R(x))*(b*v.get(y,0).conjugate()).real for x,b in v.items() if len(x)-len(y:=I(x))==1)
    if name=='P':return -pi*s/4*sum((b.conjugate()*(b-v.get(toggle(x,j),0))).real for x,b in v.items()for j in toggles(x))
    f=I if name=='I'else S
    return pi/2*sum((b.conjugate()*(b-v.get(y,0))).real for x,b in v.items() if R(y:=f(x))<=5)
def measure(v,ix):
    return sum(abs(t[ix])**2 for x,t in v.items()if len(x)>3)
def each(seed,s,T,g=.5,save=False,mark=None,phase=-1,kind='growth'):
    global r
    r=law.Ring(seed)
    assert R(r.start)==5
    w={r.start:(1.,1.)}
    rows=[];entries=[]
    for k in range(1,T+1):
        for op in ('NJIQPS'if s==1 else 'SPQIJN'):
            tmp=defaultdict(lambda:[0j,0.])
            for x,(a,p)in w.items():
                for y,b in terms(x,op,s,g):
                    tmp[y][0]+=a*b;tmp[y][1]+=p*abs(b)**2
            if save:
                vi={x:a for x,(a,p)in w.items()};vo={x:a for x,(a,p)in tmp.items()}
                en=hamiltonian(vi,op,s,g);ex=hamiltonian(vo,op,s,g)
                assert abs(en-ex)<1e-10
                entries.append(dict(seed=seed,t=s*k,op=op,Win=en,Wout=-ex,res=en-ex))
            w=tmp
        if k==mark:
            for x,t in w.items():
                ishit=(len(x)>3 if kind=='growth' else sum(m==0 for _,m in x)%2)
                if ishit:t[0]*=phase
        assert max(abs(sum(p for _,p in w.values())-1),abs(sum(abs(a)**2 for a,_ in w.values())-1))<1e-10
        row=dict(seed=seed,t=s*k,g=g,mark=s*(mark or 0),phase=str(phase),kind=kind,
              npaths4=sum(len(x)==4 for x in w),grown=measure(w,0),
              mixture=sum(p for x,(_,p)in w.items()if len(x)==4),N=sum(abs(a)**2*(5-R(x)) for x,(a,p)in w.items()),
              L=sum(abs(a)**2*len(x)for x,(a,p)in w.items()))
        row['C']=5-row['L']-row['N'];rows.append(row)
    return rows,entries
def wr(name,rows):
    with (dest/(name+'.csv')).open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    dest=Path(sys.argv[1])
    seeds=[z['seed'] for z in csv.DictReader((Path(__file__).resolve().parents[1]/'out/reachable.csv').open()) if z['law']=='joint'and z['contact']=='1' and z['s']=='1']
    a=[]
    for s in (1,-1):
        for seed in seeds:
            rr,_=each(seed,s,12);a+=rr
        print(s,sum(1 for seed in seeds if any(x['grown']>1e-10 and x['t']*s>0 and x['seed']==seed for x in a)),flush=True)
    wr('ensemble',a)
    z=[];u=[]
    for s in (1,-1):
        rr,h=each('906',s,22,save=True);z+=rr;u+=h
    wr('second',z);wr('verification_switch',u)
    a=[]
    for g in (.48,.5,.52):
        for mark,phase in ((None,1),(11,-1),(11,1j)):
            a+=each('906',1,19,g=g,mark=mark,phase=phase)[0]
    wr('signal',a)
