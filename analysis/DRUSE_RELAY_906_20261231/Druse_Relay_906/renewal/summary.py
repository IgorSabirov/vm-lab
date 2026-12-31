import csv
from collections import defaultdict
from layers import save
def load(name):return list(csv.DictReader(open(name+'.csv')))
A=load('paths')
for n in ['five','full','wide','three']:
 for m in ['1','0','-1']:
  for st in ['base','half']:
   a=[r for r in A if r['rule']==n and r['mode']==m and r['s']==st and r['k']]
   b=[r for r in a if r['g']=='1']
   cnt=lambda p:(len(p),sum(int(q['n_initial'])>0 for q in p),sum(int(q['end_centers'])>0 for q in p),sum(int(q['bottleneck'])>0 for q in p),sum(int(q['bottleneck'])>=3 for q in p))
   print(n,m,st,cnt(b),cnt(a),[q['tag']+'_'+q['g']+'->'+q['k']+':'+q['bottleneck'] for q in a if int(q['bottleneck'])>0])
print('Original and five layers')
for r in load('counts'):
 if r['rule']=='five' and r['j']=='0':print(r)
print('Shuffle')
t=defaultdict(list)
for r in load('shuffle'):t[r['s'],r['tag'],r['g'],r['k']].append(int(r['bottleneck']))
rows=[]
for k,v in t.items():
 s,tag,g,d=k
 rows.append(dict(s=s,tag=tag,g=g,k=d,total=len(v),shuffle_success=sum(b>0 for b in v),shuffle_strict=sum(b>=3 for b in v),max_bottleneck=max(v)))
 if max(v)>0:print(k,sum(b>0 for b in v),len(v),max(v))
save('shuffle_summary.csv',rows)
