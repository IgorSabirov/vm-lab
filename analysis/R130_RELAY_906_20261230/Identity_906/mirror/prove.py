from aliases import *
import induct
induct.setlaw('G')
def mirror(w):return ''.join(format(verify.m(b,a),'X')for a,b in reversed(verify.parse(w)))
def n3(z):return sum((a==3)+(b==3)for a,b in verify.parse(cut(z)))
def rewrite(v):
    return [(verify.m(b,a),None if j==None else (1-j)%3,None if i==None else (2-i)%3)for m,i,j in reversed(v)for a,b in [verify.decode(m)]]
def can(z):
    j=next(j for j,(m,i,k)in enumerate(z)if i==0)
    return z[j:]+z[:j]
X,Y='F409A','608F5'
x,y=map(dense.parse,(X,Y))
assert can(rewrite(x))==y and rot(geom(x))!=rot(geom(y))
p=dense.parse('6BD')
for _ in range(2):_,p=dense.step(p,1)
assert rot(cut(p))==rot(X)
with open('mirror.csv','w') as f:
    out=csv.writer(f,lineterminator='\n');out.writerow('sign j left right D n3 E02_left E02_right E01_left'.split())
    for s in [1,-1]:
        u,v=x,y
        div=[]
        for j in range(64):
            assert can(rewrite(u))==can(v)
            assert sig(u)==sig(v)
            a,r=dense.step(u,s);b,t=dense.step(v,s)
            c,d=(u,v)if s>0 else(r,t)
            assert n3(c)==n3(d)
            assert len(r)-len(u)==len(t)-len(v)
            A={(i,k)for i,k,*_ in marks(a,s)}
            B={(i,k)for i,k,*_ in marks(b,s)}
            assert {((1-k)%3,(2-i)%3)for i,k in A}==B
            bits=[int((0,2)in A),int((0,2)in B),int((0,1)in A)]
            assert bits[1]==bits[2]
            if bits[0]!=bits[1]:div.append(j)
            out.writerow([s,j,cut(can(c)),cut(can(d)),len(r)-len(u),n3(c),*bits])
            u,v=r,t
        assert min(div)==1
with open('blocks.csv','w') as f:
    out=csv.writer(f,lineterminator='\n');out.writerow('word sign anchor steps duration0 slope g kappa'.split())
    for s,anchor,steps,tau,beta,g,kap in [(1,582,1049,2970,2886,78,'78/37'),(-1,783,168,244,48,8,'4/3')]:
        p,x=induct.start('6BD',s);t=0
        while t<anchor:
            dt,x,_=induct.tick(x,p,s);t+=dt
        assert t==anchor
        y=x
        for _ in range(steps):_,y,_=induct.tick(y,p,s)
        b=induct.prove(x,y,steps,p,s)
        assert (b['duration0'],b['duration_slope'],b['delta_L'],b['kappa'])==(tau,beta,g,kap)
        out.writerow(['6BD',s,anchor,steps,tau,beta,g,kap])
M={'F5608':0,'5608F':2}
for w,k in M.items():
    r=dense.parse(w);v=dense.parse(X)
    def trans(z):return [(verify.m(b,a),None if j==None else (k-j)%3,None if i==None else (k-i)%3)for m,i,j in reversed(z)for a,b in [verify.decode(m)]]
    assert can(trans(v))==r
    assert rot(geom(v))!=rot(geom(r))
    for s in [1,-1]:
        u,t=v,r
        for h in range(64):
            assert can(trans(u))==can(t)
            a,u=dense.step(u,s);b,t=dense.step(t,s)
            aa,bb=[{(i,j)for i,j,*_ in marks(p,s)}for p in [a,b]]
            assert bb=={((k-j)%3,(k-i)%3)for i,j in aa}
T=list(csv.DictReader(open('limits.csv')))
def read(w,p):
    return next(x for x in T if x['target']==w and x['ij']==p and x['mask']=='7' and x['length_known']==x['ray']=='0')
for i in range(3):
 for j in range(3):
    a=read(X,str(i)+str(j));k=(i+j)%3
    if k==1:assert int(a['h_full_if_reached'])=={'01':5,'10':8,'22':4}[a['ij']]
    else:assert set(a['candidates32'].split())=={X,'F5608'if k==0 else '5608F'}
assert read(Y,'02')['h_full_if_reached']=='5'
