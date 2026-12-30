"""Does the seed plane still have local support in each fragment before regrowth?"""
from seam import *
from echo_read import compute
def study():
 rows=[]
 planes={r['tag']:r for r in csv.DictReader(open(tab/'plane_raw.csv'))if r['plane']=='0'}
 for k,s,kind in list(product(range(4),'pm',['vac','twin']))+[(2,'m','echo')]:
  if kind=='echo':
   d=Path('data/echo')
   def xyz(t,j,d=d):
    a=np.load(d/(t+'.npz'))['states'][j];return a[:len(a)//2]
   x0=xyz('grow',0);x=xyz('grow',-1);n=222
   p=np.load(d/'partition.npz');pid=p['ix'];pieces=[p['a'],p['b']]
   by={r['case']:r for r in csv.DictReader(open(tab/'echo.csv'))}
   pt='grow'
  else:
   pt=f'p{k}{s}_{kind}';x0,_,x,_,n=loaded(pt)
   p=np.load(path/(pt+'-ids.npz'));pid=p['pid'];pieces=[p['i0'],p['i1']]
   by=planes
  A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
  oldids=set(map(int,by[pt]['new_ids'].split()))
  for r,ix in enumerate(pieces):
   if kind=='echo':t='kid'+str(r);Y=xyz(t,0)[:len(ix)]
   else:
    t=f'd{k}{s}_{kind}_{r}_raw';Y=loaded(t)[0][:len(ix)]
   q=x[pid[ix]];B=fit(q,Y);d=Y.mean(0)-q.mean(0)@B
   # n=0 allows ALL triplets in the incoming fragment. Use only the sided and cluster fields.
   a=section(Y,0,np.arange(len(Y)),A@B,c@B+d,base(k))[0]
   formerly=oldids.intersection(pid[ix]);now=set(pid[ix][list(map(int,a['new_ids'].split()))])
   rows.append(dict(tag=t,kind=kind,parent=pt,seed_atoms=sum(pid[ix]<n),parent_new=len(oldids),arrived=len(formerly),still_centers=len(formerly&now),incoming=a['sided'],incoming_cluster=a['cluster'],daughter_new=by[t]['sided'],daughter_cluster=by[t]['cluster'],daughter_strict=by[t]['allShell'],centers_at_break=' '.join(map(str,ix[list(map(int,a['new_ids'].split()))]))))
 write('carrier.csv',rows)
if __name__=='__main__':study()
