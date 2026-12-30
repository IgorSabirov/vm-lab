from points import packed
from measure import *
def pulse():
 p=np.load(path/'p0m_vac-ids.npz')['pid']
 rows=list(csv.DictReader(open(tab/'pulse.csv'))); z={}
 for name in ('with','without'):
  a=np.load('data/pulse/'+name+'.npz')['x'];c=[u for u in rows if u['protocol']==name and u['plane']=='0']
  assert len(a)==len(c)==41
  z[name]=[]
  for x,r in zip(a,c):
   ids=list(map(int,r['ids'].split()))
   loc=np.flatnonzero(np.isin(p,ids))
   assert len(loc)==len(ids)
   z[name].append([packed(x,(p>=222).astype(int)),loc.tolist()])
 Path('pulse.json').write_text(json.dumps(z,separators=(',',':')))
if __name__=='__main__':pulse()
