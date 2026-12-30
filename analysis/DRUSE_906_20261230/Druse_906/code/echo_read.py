"""Apply the identical post hoc surface/defect tests to the separate integer reference."""
from seam import *
from points import packed
from relief import inspect
import io
def compute():
 root=Path('data/echo')
 def step(t,j=-1):
  a=np.load(root/(t+'.npz'))['states'][j]
  return a[:len(a)//2]
 out=[]; pictures=[]; ids=[[] for _ in range(5)];gaps=[0.]*5
 x0=step('grow',0);x=step('grow');z=step('break');n=222
 p=np.load(root/'partition.npz');pid=p['ix'];assert np.array_equal(pid,comps(x)[0])
 A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
 def analyze_echo(t,y,m,C,d,j):
  sel=comps(y)[0]
  buf=io.BytesIO();np.savez(buf,x=[y]);buf.seek(0);buf.stem=t
  row=inspect(buf);gaps[j]=float(row[5])
  result=section(y,m,sel,C,d,base(2))[0]
  ids[j]=np.flatnonzero(np.isin(sel,list(map(int,result['new_ids'].split())))).tolist()
  out.append(dict(case=t,largest=len(sel),new=sum(sel>=m),exposed=row[2],gap=row[5],non_twin_gap=row[4],**result))
  return sel
 analyze_echo('grow',x,n,A,c,1)
 pictures=[packed(x0[:n],0),packed(x[pid],(pid>=n).astype(int)),packed(z,(pid>=n).astype(int))]
 for r,index in enumerate([p['a'],p['b']]):
  y=step('kid'+str(r));q=x[pid[index]];m=len(q)
  B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
  sel=analyze_echo('kid'+str(r),y,m,A@B,c@B+d,3+r)
  born=np.full(len(y),2);born[:m]=pid[index]>=n
  pictures.append(packed(y[sel],born[sel]))
 write('echo.csv',out)
 return pictures,ids,gaps
if __name__=='__main__':compute()
