"""Exact finite checks of two counterexamples. Run with Python 3.9+.
Optional argument is the directory containing induct.py for the affine all-k check.
t=0 is the input of the first I. Particle indices follow input order from 0.
"""
import sys
from pathlib import Path

def initial(word):
    a,b,x=0,0,[]
    for d in word:
        m=int(d,16)
        x.append((m, a if m&5 else None, b if m&10 else None))
        a+=bool(m&5)
        b+=bool(m&10)
    return x,a*b

def interaction(x):
    y=[]
    for i,(m,a,b) in enumerate(x):
        n,A,B=x[(i+1)%len(x)]
        if m==3: y.extend([(1,a,None),(2,None,b)])
        elif m==12: y.extend([(8,None,b),(4,a,None)])
        elif (m,n)==(1,2): y.append((3,a,B))
        elif (m,n)==(8,4): y.append((12,A,b))
        elif (x[i-1][0],m) not in [(1,2),(8,4)]: y.append((m,a,b))
    return y

def transport(y,hybrid):
    z=[]
    for i,(m,_,b) in enumerate(y):
        n,a,_=y[(i+1)%len(y)]
        u=(m&10)|(n&5)
        if hybrid:
            a0,b0,a1,b1=[(u>>j)&1 for j in range(4)]
            u=a1+2*b1+4*(a0^(a1*(b!=None)))+8*(b0^(b1*(a!=None)))
        z.append((u,a,b))
    return z

def scan(word,hybrid,pair,tmax):
    x,P=initial(word)
    T,E,M,S=[],[],[],[]
    lengths=[len(x)]
    for t in range(tmax):
        for i,(m,a,b) in enumerate(x):
            n,A,B=x[(i+1)%len(x)]
            if (a,b)==pair:
                T.append((t,format(m,'X')))
                if m!=12:E.append(t)
            if (m,n)==(8,4) and (A,b)==pair:E.append(t)
            if (m,n) in [(1,2),(8,4)]:M.append(t)
            if m in (3,12):S.append(t)
        x=transport(interaction(x),hybrid)
        lengths.append(len(x))
        assert lengths[-1]==len(word)+len(S)-len(M)
    return P,T,E,M,S,lengths

def finite():
    P,T,E,M,S,u=scan('133',False,(0,0),28)
    assert P==6 and u[:4]==[3,5,7,8] and M==[]
    assert E[:3]==[3,12,27] and E[2]-2*E[1]+E[0]==P
    print('C1 133: P=6, u(0..3)=',u[:4],', T(A0 B0)=',E[:3])
    P,T,E,M,S,u=scan('2303',True,(0,0),1619+2577)
    assert P==6
    R=[r for r in T if 1876<=r[0]<=1932]
    C=[t for t in E if 1824<=t<=1932]
    J=[t for t in M if 1876<=t<1932]
    assert R==[(1876,'C'),(1877,'F'),(1932,'9')] and C==[1824,1877,1932]
    assert J==[1904,1905]
    assert sum(t>=1619 for t in M)==24 and sum(t>=1619 for t in S)==54
    assert len([t for t in E if t>=1619])==40
    print('G+ 2303: P=6, T(A0 B0)=',R,', E=',C,', M=',J)
    print('Delta^2 T=54; Delta^2 E=2; (S-M)/h=(54-24)/40=3/4')

def affine(source):
    sys.path.insert(0,str(Path(source)))
    import induct
    induct.setlaw('G')
    z=induct.find('2303',1)
    assert z['anchor']==1619 and z['counts']==[27,27,12,12]
    assert z['contacts'][0][5:8]==[[257,150,'C'],[258,150,'F'],[313,180,'9']]
    assert z['passages_per_pair']==40 and z['duration_slope']==1200
    print('G+ 2303 affine check, all k>=0: Delta^2 T=54+30k')
    z=induct.find('2330',-1)
    assert z['counts']==[42,42,21,21] and z['passages_per_pair']==40
    assert z['kappa']=='21/20' and z['duration_slope']==1680
    print('G- 2330 affine check: (84-42)/40=21/20')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Requires active assertions')
    finite()
    if len(sys.argv)>1:affine(sys.argv[1])
