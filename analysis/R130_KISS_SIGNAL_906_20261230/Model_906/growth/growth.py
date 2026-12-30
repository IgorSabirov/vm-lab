"""Discovery, exact tests and independent checks on the 0DFE orbit."""
from pathlib import Path
import sys,json,csv,itertools,hashlib
sys.dont_write_bytecode=True
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'source'))
import induct as D,dense as M
import infer
from learn import discover,marker,forecast,plan
if not __debug__:raise RuntimeError('assertions required')
D.setlaw('G')
A=D.Aff

def convert(y,s,inverse=False):
    # Reference pre-I sample <-> physical sample for the negative branch.
    if s==1:return y
    n,x,c=y
    shift=-1 if inverse else 1
    def move(x):
        return tuple(D.mod(i+shift,n) for i in x[:3])+x[3:]
    if not inverse:x=move(x)
    c=tuple((D.V[shift] if x[i] in (x[3:] if i<3 else x[:3]) else D.S)[a] for i,a in enumerate(c))
    if inverse:x=move(x)
    return n,x,c

def observed(point,s):
    y=convert(point,s,True)
    while True:
        n,x,c=y
        dt,y,_=D.tick(y,3,s)
        for j in range(dt):
            yield convert((n,tuple((x[i]-j)%n for i in range(3))+x[3:],
                           tuple(D.S[a] for a in c) if j%2 else c),s)

def frame(z,s):
    n=len(z);x=[0]*6;c=[0]*6
    for i,(m,a,b) in enumerate(z):
        if a is not None:x[a]=s*i;c[a]=(m&1)|(m>>1&2)
        if b is not None:x[b+3]=s*i;c[b+3]=(m>>1&1)|(m>>2&2)
    return n,tuple((a-x[3])%n for a in x),tuple(c)

def distort(q,s,g):
    n,x,c=q;m=n+sum(g)
    assert x[:3]==x[3:] and x[0]==0
    y=(0,(x[1]*s)%n+g[0],(x[2]*s)%n+g[0]+g[1])
    assert 0<y[1]<y[2]<m
    return m,tuple((i*s)%m for i in y)*2,c

def multi(q,s,k):
    return distort(q,s,[k]*3)

def af(u,v):
    return A(u,v-u)

def affine_state(u,v):
    assert u[2]==v[2]
    return af(u[0],v[0]),tuple(map(af,u[1],v[1])),u[2]

def certificate(model,s,offset,ok):
    # All parameter values i>=0, with each distance shifted by offset+2i.
    q=model['seed']
    u,v=multi(q,s,offset),multi(q,s,offset+2)
    formal=affine_state(u,v)
    d=convert(formal,s,True)
    tt=A(0);steps=0
    for (op,reps),(op1,reps1) in zip(plan(model,u[0]),plan(model,v[0])):
        assert op==op1
        dn,dx,dc=op
        left=af(reps,reps1)
        while not left==0:
            assert not left<1
            n,x,c=convert(d,s)
            dt,d,_=D.tick(d,3,s);steps+=1
            dt=dt+A(0)
            assert not left<dt
            if dt==1:
                m=n+dn
                pred=m,tuple(D.mod(xi+di,m) for xi,di in zip(x,dx)),tuple(ci^di for ci,di in zip(c,dc))
                actual=convert(d,s)
                if not pred==actual:
                    assert not ok
                    diff=tt+dt
                    return dict(offset=offset,step=2,agrees=False,first_miss=[diff.a,diff.b],event_steps=steps)
            else:
                assert not dt<2
                free=0,(-1,)*3+(0,)*3,tuple(v^D.S[v] for v in c)
                assert op==free
                assert (n,tuple(D.mod(xi-dt,n) for xi in x[:3])+x[3:],
                        tuple(D.S[a] for a in c) if dt%2 else c)==convert(d,s)
            tt+=dt;left-=dt
    assert ok and model['stride']%3==0
    shift=model['stride']//3
    assert convert(d,s)==affine_state(multi(u,s,shift),multi(v,s,shift))
    return dict(offset=offset,step=2,agrees=True,elapsed=[tt.a,tt.b],event_steps=steps)

def test_perturbation(model,s,g):
    point=distort(model['seed'],s,g)
    truth=observed(point,s)
    assert next(truth)==point
    t=0
    try:
        for t,(hat,actual) in enumerate(zip(forecast(model,point),truth),1):
            if hat!=actual:return t,hat,actual
    except ValueError:
        return 'undefined','',''
    assert actual==multi(point,s,model['stride']//3)
    return 0,'',''

def indistinguishable(s):
    def P(z):
        return [({1:4,4:1}.get(m,m),a,b) for m,a,b in z]
    def coarse(z):
        return [(m if a is not None and b is not None else None,a,b) for m,a,b in z]
    def text(z):return ''.join('%X'%m for m,_,_ in z)
    z=w=M.parse('0DFE')
    first=None
    for t in range(128):
        assert w==P(z) and coarse(w)==coarse(z)
        if w!=z and first is None:first=[s*t,text(z),text(w)]
        z=M.step(z,s)[1]
        w=P(M.step(P(w),s)[1])
    assert first is not None
    return first

def run(s):
    z=M.parse('0DFE')
    point=frame(z,s)
    stream=observed(point,s)
    model,seed=discover(stream)
    key=marker(point)
    # Fixed tests fully in the future of the last training sample.
    tests=[]
    for j in range(4):
        digest=hashlib.sha256()
        before=seed
        hits=0
        for count,hat in enumerate(forecast(model,before),1):
            actual=next(stream)
            assert hat==actual
            hits+=marker(hat)==key
            digest.update(repr(hat).encode())
            seed=hat
        assert hits==1 and marker(seed)==key
        tests.append(dict(n=before[0],length=count,last_n=seed[0],digest=digest.hexdigest(),errors=0))
    # Independent dense reference at both ends of the training boundary.
    checks=0
    for q in [point,before]:
        if q==point:
            z=M.parse('0DFE')
        else:
            n,x,c=q
            string=['0']*n
            for k,p in enumerate(x[:3]):
                string[(s*p)%n]='DFE'[k]
            z=M.parse(''.join(string))
        for v in itertools.islice(observed(q,s),256):
            assert frame(z,s)==v
            z=M.step(z,s)[1]
            checks+=1
    seed=model['seed']
    n,x,c=seed
    d=s*x[1]%n
    assert x[2]*s%n==2*d
    rows=[]
    for g in [[j]*3 for j in range(1-d,9)]+sorted(set(itertools.permutations([1,-1,0]))):
        miss,a,b=test_perturbation(model,s,g)
        rows.append([s,d,*g,miss,a,b])
    cert=[certificate(model,s,j,not j)for j in (0,1)]
    # These checks encode the derived claims for verification only.
    for _,_,u,v,w,miss,_,_ in rows:
        if u==v==w:
            a=d+u
            if s==1:
                expected=(2 if a==1 else 0 if a%2 else a)
            else:
                expected={1:1,2:4,4:22}.get(a, a-1 if a%2 else 0)
            assert miss==expected
        else:assert miss in ((26,27) if s==1 else (18,20))
    assert cert[0]['elapsed']==([4348,222] if s==1 else [2126,138])
    assert cert[1]['first_miss']==([28,2] if s==1 else [20,2])
    print(s,model['times'],len(model['commands']),sum(x['length'] for x in tests),cert,flush=True)
    return dict(sign=s,model=model,checks=checks,tests=tests,certificates=cert,conjugate_first=indistinguishable(s),identified=infer.verification(s)),rows

if __name__=='__main__':
    results=[run(s)for s in (1,-1)]
    matrix=infer.intersection()
    assert matrix[0]==results[0][0]['identified']['surviving_laws']
    assert [line[0] for line in matrix]==results[1][0]['identified']['surviving_laws']
    with (OUT/'law_counts.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['past_future']+list(range(len(matrix[0]))))
        for i,row in enumerate(matrix):wr.writerow([i]+row)
    (OUT/'model.json').write_text(json.dumps([r for r,_ in results],separators=(',',':'))+'\n')
    with (OUT/'interventions.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(('sign','initial_d','delta01','delta12','delta20','first_error','predicted','observed'))
        for _,rows in results:writer.writerows(rows)
