from pathlib import Path
import math,csv,sys,itertools
from collections import Counter,defaultdict
from math import comb
def read(path):return list(csv.DictReader(open(path)))
def flip(w):return w[1]+w[0]+w[3]+w[2]
def key(w): return min((w,flip(w)),key=lambda x:x[::-1])
def mk(t):
 return "0123456789ABCDEF"[t]
def summarize(dest):
 prior={(int(r['N']),r['layers']):r for r in read('inputs/scale.csv')}
 fields=['O','OM','OZ','blindO','blindOM','blindOZ']
 ledger=[];allrows=[]
 for path in sorted((dest/'scans').glob('*_past.csv')):
    n=int(path.name[1:].split('_')[0]);S=read(path);T=read(str(path).replace('_past','_future'));assert S and len(S)==len(T)
    lookup={};pool=int(S[0]['pool'])
    for r,t in zip(S,T):
      w=r['load'];assert w==t['load'] and w==key(w)
      assert float(r['Hmask'])<=math.log2(int(r['classes']))+1e-9
      assert int(r['words'])==math.prod(math.comb(n,int(x,16))for x in w)*(1+(w!=flip(w)))
      for u in (r,t):
        for f in fields:
           u[f]=int(u[f+'_depth']) or 33
           assert int(u[f+'_left'])<=int(r['words'])
           assert (int(u[f+'_left'])>0)==(u[f]==33)
        for fn in ('','blind'):
           assert u[fn+'O']>=u[fn+'OM']>=u[fn+'OZ']
        for f in fields[:3]:assert u["blind"+f]>=u[f]
      if (n,w) in prior:
        u=prior[n,w]
        assert (int(u['maskPlus'])or 33,int(u['maskMinus'])or 33)==(r['O'],t['O']),(w,r['O'],t['O'],u)
      for v in set([w,flip(w)]):lookup[v]=(r,t)
    if pool<0:
        assert sum(int(r['words'])for r in S)==(4**n-1)**2 and len(lookup)==((n+1)**2-1)**2
    else:
        assert sum(int(r['words'])for r in S)==comb(4*n,pool)-2*comb(2*n,pool)
    for pick in ['all','positive','eight','eightpositive','equal']:
      if pool==8 and pick in ['eight','eightpositive']:continue
      a=[w for w in lookup if (pick not in ['positive','eightpositive'] or '0' not in w) and (pick not in ['eight','eightpositive'] or sum(int(c,16)for c in w)==8) and (pick!='equal'or len(set(w))==1)]
      count=sum(int(lookup[w][0]['words'])//(1+(w!=flip(w))) for w in a)
      line=[n,pool,pick,count,len(a)]
      for f in fields:
         ok=[w for w in a if max(z[f] for z in lookup[w])<33]
         bad=sum(max(int(z[f+'_left'])for z in lookup[w])//(1+(w!=flip(w)))for w in a)
         line.extend([len(ok),bad])
      high=max((float(lookup[w][0]['Hmask'])for w in a if max(z['O']for z in lookup[w])<33),default=-1)
      best=sorted(w for w in a if float(lookup[w][0]['Hmask'])==high and max(z['O']for z in lookup[w])<33)
      ledger.append([*line,high,' '.join(best)])
    for w in sorted(lookup):
        r,t=lookup[w]
        allrows.append([n,pool,w,int(r['words'])//(1+(w!=flip(w))),r['classes'],r['Hmask'],*[u[k+'_depth']for k in fields for u in [r,t]]])
 with (dest/'sectors.csv').open('w')as f:
    t=csv.writer(f,lineterminator='\n');t.writerow(['n','pool','set','words','loads']+[x+y for x in fields for y in ['_n','_maxleftsum']]+['max_H','argmax']);t.writerows(ledger)
 with (dest/'loads.csv').open('w')as f:
    t=csv.writer(f,lineterminator='\n');t.writerow(['n','pool','load','words','classes','H']+[x+y for x in fields for y in ['_past','_future']]);t.writerows(allrows)
if __name__=='__main__':summarize(Path(sys.argv[1]))
