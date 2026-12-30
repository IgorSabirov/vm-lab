from induct import *
import json
setlaw("G")
def events(z,p,s):
 n,x,c=z
 q=len(c)-p
 a=range(p);b=range(p,p+q)
 for i in a:
  for j in b:
    typ='o'if c[i]==(1 if s==1 else 2)else'h'
    if x[i]==x[j]:
        if c[i]!=c[j] or c[i]==3:typ='z'
    elif c[i]==c[j] and c[i]!=3 and (x[j]-x[i])%n==(1 if typ=='o'else n-1) and all(x[i]!=x[k]for k in b) and all(x[j]!=x[k]for k in a):typ=typ.upper()
    else:continue
    yield i,j-p,typ,c[i],c[j]
import csv,sys,itertools
from fractions import Fraction
from collections import Counter
from pathlib import Path
dest=Path(sys.argv[1]);dest.mkdir(exist_ok=True,parents=True)
def save(name,headers,rows):
 with open(dest/(name+'.csv'),'w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(headers.split());w.writerows(rows)
def reconstruct(w,s,anchor,r):
 t=0;p,x=start(w,s)
 while t<anchor:
    dt,x,_=tick(x,p,s);t+=dt
 assert t==anchor
 x0=x
 for _ in range(r):
    dt,x,_=tick(x,p,s);t+=dt
 a=prove(x0,x,r,p,s)
 assert a['duration0']==t-anchor
 return dict(word=w,sign=s,anchor=anchor,state=x0,p=p,**a)
def streams():
 for obj in json.load(open('G_certificates.json')):
    w=reconstruct(obj['word'],obj['sign'],obj['anchor'],obj['period_blocks'])
    assert all(w[k]==obj[k]for k in ['word','sign','anchor','counts','kappa','delta_L','duration_slope','passages_per_pair'])
    yield 'main',w
 for z,s,anchor,r,per in list(csv.reader(open('extra_schedule.csv')))[1:]:
    if per:continue
    yield 'extra',reconstruct(z,int(s),int(anchor),int(r))
 for z,s in itertools.product(('13','53','17'),(1,-1)):
    w=find(z,s,limit=500);assert 'delta_L'in w
    yield 'flip',w
def rep(data):return [data[t]for t in 'ohOHz']
def sig(data):return data['o']+data['h']-data['O']-data['H']
def examine():
 blocks=[];labels=[];marginals=[];ledger=[]
 for group,w in streams():
    p=w['p'];s=w['sign'];n,x,c=w['state'];z=n,tuple(x),tuple(c);q=len(c)-p
    g=w['delta_L'];h=w['passages_per_pair'];d=w['duration_slope']
    key=[group,w['word'],s]
    data={(i,j):Counter()for i in range(p)for j in range(q)}
    colors={k:Counter()for k in data}
    ids={('A',i):[]for i in range(p)}|{('B',j):[]for j in range(q)}
    t=0
    for _ in range(w['period_blocks']):
        local=list(events(z,p,s));dt,zn,change=tick(z,p,s)
        assert rep(Counter(a[2]for a in local))[:4]==change
        for i,j,r,a,b in local:
            data[i,j][r]+=1
            if w['word']=='1323'and s==-1:ledger.append([t,z[0],i,j,r,a,b,int(r in 'ozH'),int(r in 'ohz')])
            if r in 'ozH':
                colors[i,j][10*a+b]+=1
                ids['A',i].append((j,a));ids['B',j].append((i,b))
        t+=dt;z=zn
    assert t==w['duration0']
    total=sum(data.values(),Counter())
    assert rep(total)[:4]==w['counts']
    assert g==sig(total) and d==g*h and Fraction(w['kappa'])==Fraction(g,h)
    assert all(sum(r.values())==h for r in colors.values())
    for (i,j),v in data.items():
        labels.append([*key,i,j,h,v['o']+v['h']+v['z'],*rep(v),sig(v),str(Fraction(sig(v),h))])
    bias=[]
    for (side,k),hist in ids.items():
        nc=Counter(c for _,c in hist);l=q if side=='A'else p
        nt=Counter(tag for tag,c in hist)
        assert len(nt)==l and set(nt.values())=={h}
        assert nc[1]==nc[3]
        assert all((hist[i][1]==3)==(hist[(i+s)%len(hist)][1]==1) for i in range(len(hist)))
        cnt=sum((v for (i,j),v in data.items()if k==(i if side=='A'else j)),Counter())
        b=sig(cnt)
        bias.append(b*p*q!=g*l)
        marginals.append([*key,side,k,len(hist),nc[1],nc[2],nc[3],*rep(cnt),b,str(Fraction(b,len(hist))),str(Fraction(g,p*q*h))])
    blocks.append([*key,p,q,w['anchor'],w['period_blocks'],w['duration0'],g,h,d,w['kappa'],str(Fraction(g,p*q*h)),*rep(total),int(any(bias))])
 save('blocks','batch word sign p q anchor jumps duration0 g h d kappa kappa_over_P o h_in m_out M_in z nonuniform',blocks)
 save('pairs','batch word sign i j E T o h_in m_out M_in z signed signed_per_E',labels)
 save('labels','batch word sign side label E E1 E2 E3 o h_in m_out M_in z signed signed_per_E kappa_over_P',marginals)
 save('example','tick N i j action colourA colourB E T',ledger)
 for b in ('main','extra','flip'):
    x=[a for a in blocks if a[0]==b]
    print(b,len(x),'nonuniform',sum(a[-1]for a in x),'asymmetric',sum(a[13]!=a[14]or a[15]!=a[16]for a in x))
 print(len(labels),len(marginals))
assert __debug__
examine()
