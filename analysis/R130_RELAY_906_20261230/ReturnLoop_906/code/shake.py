from blocks import *
import verify
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
def canon(w):
 return ''.join(format(verify.m(*v),'X')for v in verify.orbit(verify.parse(w)))
def changes(w):
 a=list(map(lambda c:int(c,16),w))
 for i,m in enumerate(a):
  for b in [1,2,4,8]:
    if (m&(5 if b&5 else 10)) and ((m^b)&(5 if b&5 else 10)):
       yield 'bit',i,b,w[:i]+format(m^b,'X')+w[i+1:]
  for layer in (5,10):
    if not m&layer:continue
    for step in [-1,1]:
       j=(i+step)%len(w)
       if not (a[j]&layer):
         v=a.copy();v[j]|=m&layer;v[i]^=m&layer
         yield 'move',i,step*layer,''.join(format(x,'X')for x in v)
  yield 'add',i,0,w[:i]+'0'+w[i:]
  if m==0:yield 'drop',i,0,w[:i]+w[i+1:]
def probe(item):
 w,s=item
 r=I.find(w,s,limit=800)
 if 'durations'in r:
    q,ar,br=stats(r)
    assert q[2]==q[3]==3
    return [w,s,'growth',r['anchor'],r['period_blocks'],r['kappa'],r['delta_L'],q[7],q[8],q[13]]
 if 'bounded_period'in r:
    return [w,s,'cycle',0,r['bounded_period'],'0','','','','']
 return [w,s,'open','','','','','','','']
def generate():
 z=dense.parse('1233')
 for t in range(46):
    if 25<=t<46:
        w=rot(cut(z));assert weight(w)=='2222'
        for kind,i,b,v in changes(w):yield [t,w,kind,i,b,v,canon(v)]
    _,z=dense.step(z,-1)
def main(dest):
 shifts=list(generate())
 classes=sorted({r[-1]for r in shifts})
 print('tests',len(shifts),len(classes),flush=True)
 with ProcessPoolExecutor(4)as pool:
    rows=list(pool.map(probe,[(w,-1)for w in classes],chunksize=2))
 print('classes',Counter((r[2],r[-3]==1,r[-2]==1)for r in rows),flush=True)
 for name,head,x in [('shocks','tick base kind site value word canon',shifts),('responses','canon sign status anchor blocks_or_period kappa gain strict_size density_size fraction2222',rows)]:
    with open(dest/(name+'.csv'),'w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(x)
if __name__=='__main__':main(Path(sys.argv[1]))
