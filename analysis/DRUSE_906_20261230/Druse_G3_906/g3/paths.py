from evaluation import *
from collections import deque
def route(x,a,b,pool):
 q=deque([[u] for u in sorted(set(a)&set(pool))]);seen=set(a)
 while q:
  path=q.popleft();m=path[-1]
  if m in b:return list(map(int,path))
  for n in sorted(pool-seen):
   if np.linalg.norm(x[n]-x[m])<=1.35:
    q.append(path+[n]);seen.add(n)
 return []
def main():
 w=np.load(D/'states/d0m_vac_1_raw.npz');Y=w['x'][-1];tr=[]
 def append(st,c,z,i,p):
  tr.append(dict(stage=st,tag=c,atom=i,path=fields_sorted(p),edges=max(0,len(p)-1),maxdist=max(np.linalg.norm(z[a]-z[b]) for a,b in zip(p,p[1:]))if len(p)>1 else ''))
 def fields_sorted(l):return ' '.join(map(str,l))
 target=1193;pool=set(F['raw_centers']);a=route(Y,F['first_centers'],[target],pool);assert a
 append('G2','raw',Y,target,a)
 for sign in 'pm':
  tag='raw-042-010-'+sign
  p,j,x,y,v,h,b=get(tag);d=np.load(G/f'{tag}_2.npz');z=d['x'][-1]
  g=next(t for t in csv.DictReader(open('data/G2G3.csv'))if t['tag']==tag and t['key']=='2')
  i=np.where(p['sel'][j]==target)[0][0]
  steps=list(csv.DictReader(open('data/time_'+tag+'_2.csv')))
  assert len(steps)==317
  for r in steps:assert int(j[i] if r['stage']=='break'else i)in set(map(int,r['ids'].split()))
  floor=set(map(int,g['nodeIDs'].split()));assert not any(b[q]==1 for q in floor if q<len(b))
  end=set(map(int,g['deepIDs'].split()))
  path=route(z,[i],end,floor);assert path
  append('G3',tag,z,i,path)
 writeout('paths',tr)
if __name__=='__main__':main()
