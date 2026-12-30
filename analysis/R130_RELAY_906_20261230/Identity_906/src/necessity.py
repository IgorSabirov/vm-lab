from center import *
import json
def mask(z,s,b):
    N,X,C=z
    i,j=0,3+(2-b)%3
    h=X[i]==X[j]and not(C[i]==C[j]==(2 if s>0 else 1))
    merger=C[i]==C[j]==(2 if s>0 else 1) and induct.mod(X[i]-X[j],N)==1 and X[i]not in X[3:] and X[j]not in X[:3]
    y=(C[2]//2)*any(X[r]==X[2]and C[r]%2 for r in range(3,6))
    return y,int(h or merger)
def trace_proof(w,b,s):
    rec=induct.find(w,s,1800)
    assert 'duration_slope'in rec and rec['duration_slope']>0
    p,z=induct.start(w,s)
    t=0;early=[];later=[]
    while t<rec['anchor']:
        y,e=mask(z,s,b)
        dt,q,c=induct.tick(z,p,s)
        d=(q[0]-z[0])*s
        if d or y or e:early.append([t,d,y,e])
        t+=dt;z=q
    assert t==rec['anchor']and z==rec['state']
    n,x,c=z
    f=(induct.Aff(n,rec['delta_L']),tuple(induct.Aff(u,v)for u,v in zip(x,rec['delta_x'])),c)
    t=induct.Aff(t)
    for j in range(rec['period_blocks']):
        y,e=mask(f,s,b)
        dt,q,c=induct.tick(f,p,s)
        d=s*(c[0]+c[1]-c[2]-c[3])
        if d or y or e:later.append([t.a,t.b,d,y,e])
        t+=dt;f=q
    T=rec['duration0'];V=rec['duration_slope']
    assert t.a==T+rec['anchor']and t.b==V
    R={k:rec[k]for k in ('anchor','period_blocks','duration0','duration_slope','kappa','delta_L','state','delta_x')}
    R.update(word=w,offset=b,sign=s,early=early,block=later)
    z=labels(w,0,b)
    check=[]
    for j in range(rec['anchor']+T*2+V):
        y,u=dense.step(z,s)
        signal=[s*(len(u)-len(z)),int(any(m&6==6 and a==2 for m,a,_ in y)),int(any(a==0 and k==2 for a,k,*_ in marks(y,s)))]
        if any(signal):check.append([j]+signal)
        z=u
    assert check==early+[[a+k*v+k*T,d,y,e]for k in (0,1)for a,v,d,y,e in later]
    return R
def restrict(r,p):
    return (r['duration0'],r['duration_slope'],[[t]+[u[i]for i in p]for t,*u in r['early'] if any(u[i]for i in p)],[[t,v]+[u[i]for i in p]for t,v,*u in r['block']if any(u[i]for i in p)])
def main():
 out=[];cert=[]
 for w,a,v,b,ch in [('4E0092',1,'420492',1,'YE'),('710A48',0,'502B48',0,'DE'),('7BC',0,'7BC',1,'DY')]:
    for s in (1,-1):
        r,t=trace_proof(w,a,s),trace_proof(v,b,s)
        items=['DYE'.index(c)for c in ch]
        missing=next(i for i in range(3)if i not in items)
        assert restrict(r,items)==restrict(t,items),(ch,s,restrict(r,items),restrict(t,items))
        cert.extend([r,t])
        def take(w,b):
            z=labels(w,0,b)
            for j in range(180):
                y,u=dense.step(z,s)
                yield at(z if s>0 else u)
                z=u
        j=next((i for i,(x,y)in enumerate(zip(take(w,a),take(v,b)))if x[missing]!=y[missing]),-1)
        out.append([ch,w,a,v,b,s,r['kappa'],r['anchor'],t['anchor'],r['duration0'],r['duration_slope'],j])
        print(out[-1])
    assert any(u[-1]>=0 for u in out[-2:])
 emit('necessity','same w1 offset1 w2 offset2 sign kappa anchor1 anchor2 duration slope first_difference_j',out)
 Path('out/certificates.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
if __name__=='__main__':main()
