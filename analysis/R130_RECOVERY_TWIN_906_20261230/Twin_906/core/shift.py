"""Physical time t equals the local module step plus two, length-neutral impulse on five consecutive sites."""
from common import *
sys.path.append(str(Path('local').resolve()))
import run as local
import ensemble,subprocess
def init(w):
 return d.parse(''.join('409010042450' if c=='0'else '409010042410' for c in w))
def delta(z):
 # Same reversible, simultaneous replacement on every input. No clock, labels or future used.
 n=len(z);ans=z[:];hits=[]
 markers=[i for i,(m,_,_)in enumerate(z)if m in (2,12)]
 def mask(i):return z[i%n][0]
 def val(i):
  m,p,c,b,l=map(mask,range(i,i+5))
  if m==2 and p==4 and c in (1,5)and (b,l)==(0,4):return c
  if m==12 and p in (1,5)and(c,b,l)==(0,1,0):return p
 for j,i in enumerate(markers):
  left=markers[j-1] if j else markers[-1]-n
  right=markers[j+1] if j+1<len(markers)else markers[0]+n
  if not (5<=i-left<=12 and 5<=right-i<=12):continue
  if val(left)!=5 or val(right)!=5 or val(i)==None:continue
  def get(k):return z[(i+k)%n]
  def put(k,m,a=None,b=None):ans[(i+k)%n]=(m,a,b)
  hits.append(i)
  if mask(i)==2:
   put(0,12,get(1)[1],get(0)[2]);put(1,*get(2));put(2,0);put(3,1,get(4)[1]);put(4,0)
  else:
   put(0,2,None,get(0)[2]);put(1,4,get(0)[1]);put(2,*get(1));put(3,0);put(4,4,get(3)[1])
 return ans,hits
def relabel(z,i,j,k):
 return [(m,(a+i)%(6*k)if a!=None else None,(b+j)%(2*k)if b!=None else None) for m,a,b in z]
def make(w):
 z=init(w);u,hits=delta(z);k=len(w)
 assert hits==[8] and delta(u)==(z,hits)
 for i in range(len(z)):
  assert delta(rot(z,i))[0]==rot(u,i)
 for i,j in itertools.product(range(6*k),range(2*k)):
  assert delta(relabel(z,i,j,k))[0]==relabel(u,i,j,k)
 y=local.seeded(w);v=local.pulse(y)[0]
 for a,b in [(z,y),(u,v)]:
  assert anchor(move(a,2))==anchor(relabel(b,1,0,k))
  assert anchor(move(b,-2))==anchor(relabel(a,-1,0,k))
 return z,u
def match(z,u):
 y=local.observe(z);v=local.observe(u)
 return (int(local.canon(local.geom(z))==local.canon(local.geom(u))),int(lab(z)==lab(u)),int(y[:2]==v[:2]),int((y[2:4],tuple(map(bool,y[4:])))==(v[2:4],tuple(map(bool,v[4:])))))
def main():
 x,u=make('001110');y,v=make('101100')
 states=x,y,u,v
 assert sorted(word(x))==sorted(word(y)) and sorted(word(u))==sorted(word(v))
 print('H1 before, after',H(word(x),1)[1],H(word(u),1)[1])
 assert next(k for k in range(1,73)if H(word(u),k)[0]!=H(word(v),k)[0])==11
 assert H(word(u),11)[1]<H(word(v),11)[1]
 print('first different post H',11)
 for j in [x,u]:print('histogram',sorted(Counter(word(j)).items()))
 series=[];short=[];hist=[]
 for sign in (1,-1):
  X,Y,U,V=states
  for j in range(1025):
   t=sign*j
   a,b,c,e=[local.observe(z)for z in (X,Y,U,V)]
   assert a==b and lab(X)==lab(Y)and sorted(word(X))==sorted(word(Y))
   p,q=match(X,U),match(Y,V)
   if 0<=t<=2:assert lab(U)==lab(V)
   if t==2:assert (bool(c[5]),bool(e[5]))==(False,True)
   if t==3:assert (len(U),len(V))==(74,73)
   if 0<=t<5:assert p[0]==q[0]==0
   if t>=5:
    assert p==(1,1,1,1)
    assert [r[1] for r,l in zip(anchor(X),anchor(U))if r!=l]==[6]
   if t==8:assert list(map(len,[X,Y,U,V]))==[48,48,48,47]
   if t==2:assert list(map(len,[X,Y,U,V]))==[72,72,73,73]
   if j or sign==1:
    series.append([t,len(X),len(U),len(V),*p,*q,*a[4:],*c[4:],*e[4:]])
    if j<=14:short.append([t,*map(word,[X,U,Y,V])])
   X,Y,U,V=(move(z,sign)for z in (X,Y,U,V))
 table('series','t L LX LY GX labelsX TE_X bitsX GY labelsY TE_Y bitsY n13 n31 n13X n31X n13Y n31Y',sorted(series))
 table('short','t X DX Y DY',sorted(short))
 (out/'mirror5.csv').write_bytes(subprocess.check_output([sys.executable,'-B','mirror/probe.py','256',*map(word,states)]))
 for i,w in enumerate(ensemble.choose()):
  x,u=make(w)
  hist.append([i,w,word(x),word(u)])
 for k in [2,3]:
  assert len({canon(r[k])for r in hist})==4
  assert len({''.join(sorted(r[k]))for r in hist})==1
 table('mixtures','i binary original kicked',hist)
if __name__=='__main__':main()
