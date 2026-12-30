"""Complete classification of 81 sectors at N=8. See AFFINE.md."""
from mixed import *
from collections import defaultdict
assert __debug__
AA='012F45EB8DA7C963'
BB='012F54BEA78D369C'
targets={AA:('01E85284','05E81284'),BB:('012C41E8','01E8412C')}
def pieces(code,t):
 if code==AA:return [['40500401280028'],['40504012800028']]
 if t%2==0:return [['44122','100128'],['40122','104128']]
 return [['55122','10012A'],['50122','10512A']]
def words(code,t):
 n=t+(10 if code==AA else 4)
 return [tuple(z for chunk in group for z in parse(chunk.zfill(n)))for group in pieces(code,t)]
def validate(code):
 a,b=map(parse,targets[code])
 assert weight(a)==weight(b)=='2233'and orbit(a)!=orbit(b)
 rev=dict(zip(parse(code),map(decode,range(16))))
 for t in range(38):
    n,p,u=profile(a);m,q,v=profile(b)
    assert n==m and all(i*q==j*p for i,j in zip(u,v))
    if n>=40*(1 if code==AA else 2):
       c,d=words(code,t)
       assert rot(a)==rot(c)and rot(b)==rot(d)
       for x,y in zip(pieces(code,t),pieces(code,t+1)):
          for r,s in zip(x,y):
             assert len(r)<=14 and parse(r)[-1][0]==0 and rev[parse(r)[-1]][0]==0
             assert tick(parse(r.zfill(40)),rev,-1)==parse(s.zfill(41))
       xc,yc=[Counter((i-j)%n for i,(x,_)in enumerate(w)if x for j,(_,y)in enumerate(w)if y) for w in (c,d)]
       assert xc==yc
       assert tuple(sum(z[i]!=0 for z in c)for i in (0,1))==tuple(sum(z[i]!=0 for z in d)for i in (0,1))
    a=tick(a,rev,-1);b=tick(b,rev,-1)
 print('proved tail',code)
rules={r['code']for r in csv.DictReader(open('direct.csv'))}
data=defaultdict(list)
for r in csv.DictReader(open('sectors.csv')):
 if r['N']=='8':data[r['load']].append(r)
for r in data['2233']:
 if int(r['loop']):
    for s in (-1,1):check(r['law'],8,s,r['x'],r['y'],int(r['loop']),'2233')
    rules.remove(r['law'])
for code in [AA,BB]:validate(code);rules.remove(code)
g,=rules;print('2233 survivor',g,flush=True)
u=Counter()
for load,rows in data.items():
 r=next(w for w in rows if w['law']==g)
 if int(r['loop']):u['cycle against G']+=1
 elif any(x['law']!=g and int(x['past'])and int(x['future'])for x in rows):u['other works']+=1
 else:
    assert int(r['past'])and int(r['future'])
    print(load,r['past'],r['future']);u['unique']+=1
    assert load in ('1222','2122','2222','2233')
    if load=='2222':assert all(int(x['loop'])for x in rows if x['law']!=g)
assert len(data)==81 and u['unique']==4
print(u)
if '--positive' in sys.argv:
 words2233=set(orbit(z)for z in seeds(8,'2233'))
 assert len(words2233)==154448
 depths=[scan(words2233,g,s)for s in (-1,1)]
 assert depths==[9,8];print('verified positive',len(words2233),depths)
