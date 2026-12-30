from measure import *
import clock,induct,json
S=(1,-1)
def gauge(y):
    return sum(1<<i for m,i,j in y if m&6==6)
def canon(z):
    i=next(i for i,(_,a,b) in enumerate(z) if a==0)
    return tuple(z[i:]+z[:i])
def ystr(y):return ''.join(str(int((y>>i)&1))for i in range(3))
def sample(w,s,H):
    z=z0=dense.parse(w); ret=[];p=0;frames=[]
    for t in range(H):
        y,u=dense.step(z,s)
        val=gauge(y)
        assert val==gauge(z if s==1 else u)
        if not p and canon(z0)==canon(u):p=t+1
        ret.append(val)
        if t<25 and len(w)==3:
            assert canon(dense.step(u,-s)[1])==canon(z)
            T=sum(1<<i for m,i,j in y if i!=None and i==j)
            E=sum(1<<i for i,j,*_ in marks(y,s) if (i-j)%3==1)
            frames.append((T,E,cut(canon(u))))
        z=u
    return bytes(ret),p,frames
def independent(w,s,H):
    v=[0]*H
    for block in clock.forecast(w,s,H+2):
        if min(row[0].t for row in block.values())>=H:break
        for (i,j),(ev,*_) in block.items():
            if ev.t<H and clock.color(ev.a)>=2 and clock.color(ev.b)%2:
                assert not v[ev.t]>>i&1
                v[ev.t]|=1<<i
    else:raise AssertionError
    return bytes(v)
def table(name,fields,rows):
    with open('out/'+name+'.csv','w')as f:
        p=csv.writer(f,lineterminator='\n');p.writerow(fields.split());p.writerows(rows)
def group(W,k):
    d=defaultdict(list)
    for w in W:d[k(w)].append(w)
    return list(d.values())
def horizon(W,k,H):
    p=group(W,lambda w:k(w,H))
    lo,hi=0,H
    while hi-lo>1:
        m=(lo+hi)//2
        if len(group(W,lambda w:k(w,m)))==len(p):hi=m
        else:lo=m
    return [len(p),sum(len(v)==1 for v in p),hi if len(W)==len(p)else '',next((' '.join(v[:2])for v in group(W,lambda w:k(w,hi-1)) if len(v)>1),'')]
def affine():
    induct.setlaw('G');out=[]
    for r in csv.DictReader(open('inputs/block.csv')):
        w=r['word'];s=int(r['sign']);a=int(r['anchor']);h=int(r['steps'])
        p,x=induct.start(w,s);t=0
        while t<a:
            dt,x,_=induct.tick(x,p,s);t+=dt
        assert t==a
        z=x
        for _ in range(h):_,z,_=induct.tick(z,p,s)
        v=induct.prove(x,z,h,p,s)
        assert [str(v[k])for k in ['duration0','duration_slope','delta_L','kappa']]==[r[k]for k in ['tau','beta','g','kappa']]
        gap=max(v['durations'],key=lambda u:u[1]);assert gap[1]>0
        # For step length >=2 induct.tick used only the free-flight branch.
        out.append([s,a,h,v['duration0'],v['duration_slope'],v['delta_L'],v['passages_per_pair'],v['kappa'],*gap])
        Path('out/proof'+str(s)+'.json').write_text(json.dumps(v,separators=(',',':'))+'\n')
    table('growth','sign anchor steps duration slope increment passages_per_pair kappa free0 free_slope',out)
if __name__=='__main__':
    affine()
    W=words(3);B=[w for w in W if weight(w)=='2222'];assert len(B)==36
    Z={};panel={};H=128
    for w in W:
        panel[w]=[int(w in B)]
        for s in S:
            a,p,f=sample(w,s,H)
            assert a==independent(w,s,H)
            Z[w,s]=a
            panel[w].append([''.join(map(str,seq))for seq in (a[:25],*list(zip(*f))[:2])]+[list(zip(*f))[2][:10]])
    Path('out/panel.json').write_text(json.dumps(panel,separators=(',',':'))+'\n')
    for r in csv.DictReader(open('ports/data/records.csv')):
        for s,k in zip(S,['plus','minus']):assert bytes(map(int,r[k]))==Z[r['w'],s][:32]
    checked=0
    for r in csv.DictReader(open('out/control.csv')):
        w=r['word']
        for s,k in zip(S,['plus','minus']):
            a,p,f=sample(w,s,48)
            assert p==int(r['period']) and a==bytes(map(int,r[k])) and a==independent(w,s,48),(w,s)
            checked+=1
    print('Checked against event recurrence, full slices:',len(W)*H*2,'C++ comparison rays:',checked,flush=True)
    rows=[]
    for A in (B,W):
        for d in (0,1,3,8,16,32,64):
            for name,ss in [('+',(1,)),('-',(-1,)),('both',S)]:
                f=lambda w,h:tuple(Z[w,s][d:d+h]for s in ss)
                rows.append([len(A),d,name,*horizon(A,f,64)])
    table('delays','pool omit ray classes_at64 unique_at64 exact_h witness',rows)
    for w in ['7BC','B7C','6BD','E79','666','999','3DE','E3D','6F9','F96']:
        print(w, [' '.join(ystr(y)for y in Z[w,s][:5])for s in S])
    rows=[]
    for a in product('9D',repeat=3):
        w=''.join(c+'0'for c in a)
        for s in S:
            z,p,_=sample(w,s,12)
            assert p==12 and not any(z)
            assert all(len(u)==6 and len(E)==len(T)==3*(t%2==(s<0)) for t,(y,u,T,E,A,D) in enumerate(line(w,s,12)))
            rows.append([w,s,p,''.join(map(str,z))])
    table('silent','word sign period Y',rows)
