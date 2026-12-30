"""Exact time partition, three-hit readout, phase and growth controls."""
from clocks import *
from math import lcm
import json
q=list(product(range(3),repeat=2))
sgn={'+':(1,),'-':(-1,),'±':(1,-1)}
def write(D,k,h,d):
 with (D/(k+'.csv')).open('w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(d)
def mirror(w,k):
 return ''.join(format(verify.m(b,a),'X')for a,b in (verify.decode(int(w[(k-j)%3],16))for j in range(3)))
def partition(arr,key):
 d=defaultdict(list)
 for w in arr:d[key(w)].append(w)
 return list(d.values())
def exactO(t):
 return ','.join(map(str,t['O']))
def tr(sig,d,mode,k,N,rows):
 arr=pool if sig==36 else words
 v={w:paths(d,w,k,mode,N)for w in arr}
 g=partition(arr,lambda w:v[w])
 if k in ('E','T','ET','EO','EN') or sig==729:
    for a in g:
       if len(a)>1:
         for s in sgn[mode]:
            p=[d[w,s][1]for w in a]
            assert min(p)>0 and lcm(*p)<=N
 if k in ('O','M','N','ME'):
    for a in g:
       for w in a:
         if rot(w)in (rot(a[0]),rot(mirror(a[0],0))):continue
         assert k=='M'and set(map(rot,a))=={'3DE','6F9'}
         assert all(d[x,1][1]==3 for x in a)
 last=0;prev=0;found=[0,0]
 for i in range(0,N+1):
    b=partition(arr,lambda w:v[w][:i])
    if len(b)>prev:
       last=i;prev=len(b)
       for j,u in enumerate(['7BC','B7C']):
          if not found[j] and [u]in b:found[j]=i
       h=list(stats(b));h[4]=f'{h[4]:.10f}'
       if sig!=36:h[2]=''
       rows.append([sig,k,mode,i,*h,*found])
 if k in ('E','T','ET','EO','O','M','N','EN','ME'):
    print(sig,k,mode,last,stats(g)[:4],found)
 return g
def triples(d,D,grows):
 alltr=[];summary=[];local=[];truth=[]
 for w,s in product(pool,(1,-1)):
    seq=d[w,s][0]
    for i,j in q:
        tt=[t for t,v in enumerate(seq) if (i,j)in v['E']]
        a,b,c=tt[:3];alltr.append([w,s,i,j,a,b,c,b-a,c-b,c-2*b+a])
    for t,x in enumerate(seq[:12]):
        truth.append([w,s,t,x['word'],x['before'],x['colours'],names(x['E']),names(x['T']),x['N'],exactO(x),' '.join(f'{i}{j}={a}{b}'for i,j,a,b in x['ec'])])
 clocks={(w,s,i,j):(a,b,c)for w,s,i,j,a,b,c,*_ in alltr}
 for mode in modes:
    for k in ('D','intervals','times'):
       def code(w,i,j,s):
           a,b,c=clocks[w,s,i,j]
           if k=='D':return c-2*b+a
           return (b-a,c-b) if k=='intervals'else (a,b,c)
       for QQ in [q]+[[r]for r in q]:
           token=lambda w:tuple(code(w,i,j,s)for s in sgn[mode]for i,j in QQ)
           g=partition(pool,token)
           x=next(u for u in g if '7BC'in u);y=next(u for u in g if 'B7C'in u)
           if len(QQ)==9 and k=='D'and mode in ('+','±'):
              assert set(u[0]for u in g if len(u)==1)==grows and len(g)==25
              assert all(all(n==0 for n in token(w)) for w in pool if w not in grows)
           summary.append([mode,k,'all' if len(QQ)>1 else names(QQ),*stats(g)[:4],' '.join(x),' '.join(y)])
    for m in ('E','T','ET'):
      for i,j in q:
        lines={w:tuple(tuple(tuple((i,j)in d[w,s][0][t][u] for u in m) for s in sgn[mode])for t in range(64))for w in pool}
        def first(word):
           def same(h):return [w for w in pool if lines[w][:h]==lines[word][:h]]
           return next((n for n in range(1,65)if len(same(n))==1),0),' '.join(same(64))
        g=partition(pool,lines.get)
        local.append([mode,m,i,j,*stats(g)[:4],*first('7BC'),*first('B7C')])
 write(D,'traces','word sign t full beforeI full_colours E T nextN next_O_ratio E_colours',truth)
 write(D,'triples','word sign A B t0 t1 t2 gap0 gap1 Delta2',alltr)
 write(D,'three_summary','mode readout pairs classes unique phi_known rotation_known class7BC classB7C',summary)
 write(D,'local64','mode readout A B classes unique phi_known rotation_known first7BC class7BC firstB7C classB7C',local)
def phase(d,D):
 lines=[]
 for w in ['7BC','B7C','6F9','3DE','9F6']:
    for s in [1,-1]:
      f,per=d[w,s]
      if not per:continue
      for k in ['E','T','colours','O','M','N']:
        r=next(n for n in range(1,per+1)if all(f[t][k]==f[(t+n)%per][k]for t in range(per)))
        lines.append([w,s,per,k,r])
 write(D,'periods','word sign tagged_return readout period',lines)
def classify(D):
 prior={(x['word'],int(x['sign'])):x for x in csv.DictReader(open('inputs/prior.csv')) if x['base']=='7BC'}
 states={};out=[];grow=set()
 for w,s in product(pool,(1,-1)):
    key=(rot(w),s)
    if key not in states:states[key]=induct.find(*key,limit=3200)
    z=states[key];ref=prior[w,s]
    assert z['kappa']==ref['kappa']
    if z['kappa']!='0':grow.add(w)
    out.append([w,phi(w),key[0],s,z.get('bounded_period',''),z.get('anchor',''),z.get('period_blocks',''),z.get('duration0',''),z.get('duration_slope',''),z.get('delta_L',''),z['kappa']])
 assert len(grow)==24
 write(D,'classify','word phi rotation sign period anchor steps tau beta g kappa',out)
 return grow
def prepare(D):
 d={(w,s):tape(w,s,72 if w in pool else 32,12 if w in pool else 0)for w in words for s in [1,-1]}
 rows=[];clusters=[]
 for m in modes:
    for k in ('E','T','ET','O','M','N','EO','ME','EN'):
      u=tr(36,d,m,k,12,rows)
      for a in u:clusters.append([k,m,len(a),' '.join(a),' '.join(sorted(set(map(phi,a)))),' '.join(sorted(set(map(rot,a))))])
    for k in ('E','T','ET'):tr(729,d,m,k,32,rows)
 for w in pool:
    for s in (1,-1):
        for i in range(8):
            a=d[w,s][0][i]
            z=dense.parse(w)
            for _ in range(i):_,z=dense.step(z,s)
            y,v=dense.step(z,s);p,h=dense.step(v,-s)
            assert rot(tuple(z))==rot(tuple(h))
            assert marks(p,-s)==marks(y,s)
            assert a['E']==tuple((b,c)for b,c,l,r in marks(p,-s))
 write(D,'depth3','pool channel mode h classes unique phi_known rotation_known residual_bits largest first7BC firstB7C',rows)
 write(D,'classes3','channel mode size members phi rotations',clusters)
 phase(d,D)
 triples(d,D,classify(D))
 return d
if __name__=='__main__':
 assert __debug__
 prepare(Path(sys.argv[1]))
