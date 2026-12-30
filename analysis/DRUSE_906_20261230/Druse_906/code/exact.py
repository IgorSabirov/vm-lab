"""Independent bit-reversible reference with LAMMPS forces; no stored atomic coordinates are read during inverse stepping."""
from grow import *
import hashlib
Q=2**32
def I(x):return np.rint(x).astype(np.int64)
def digest(*xx):
 d=hashlib.sha256()
 for x in xx:d.update(x.tobytes())
 return d.hexdigest()
def mdstate(q,p):
 m=MD(q/Q,p/Q,.004)
 return m
def force(m,q):
 m.set('x',q/Q);m.l.command('run 0 post no')
 return I(.002*Q*m.get('f'))
def hop(m,q,p,f,s,n):
 for _ in range(n):
  p+=s*f; q+=s*I(.004*p)
  f=force(m,q);p+=s*f
 return f
def block(name,q,p,lens,s=1,tape=None):
 m=mdstate(q,p);f=force(m,q)
 start=time.time();trace=[digest(q,p)];samples=[np.vstack([q,p])/Q]
 if tape is None:tape=[]
 def record(j):
  if (j+1)%25==0 or j+1==len(lens):
   print(name,s,j+1,round(time.time()-start,3),round(T(p/Q),5),flush=True)
   samples.append(np.vstack([q,p])/Q)
 for j,(temp,alpha) in enumerate(lens if s>0 else lens[::-1]):
  if s>0:
   f=hop(m,q,p,f,s,60)
   if alpha:
    c=p.mean(0);r=np.sqrt(1+alpha*(temp/T(p/Q)-1))
    y=I(c+(p-c)*r)
    bits=p-I(c+(y-c)/r)
    assert np.abs(bits).max()<=1
    tape.append((r,c,bits.astype(np.int8)))
    p[:]=y
  else:
   if alpha:
    r,c,bits=tape[-1-j];p[:]=I(c+(p-c)/r)+bits
   f=hop(m,q,p,f,s,60)
  trace.append(digest(q,p));record(j)
 m.close()
 if s>0:
  np.savez_compressed(dest/(name+'.npz'),states=samples,factors=[u[0]for u in tape],cm=[u[1]for u in tape],residual=[u[2] for u in tape],hashes=trace)
 else:
  ref=np.load(dest/(name+'.npz'))['hashes']
  match=np.array(trace)==ref[::-1]
  print(name,'equal',sum(match),len(match),flush=True)
  np.save(dest/(name+'_inverse.npy'),np.array(trace))
  assert match.all()
 return q,p,tape
def inv(name,q,p,lens):
 d=np.load(dest/(name+'.npz'))
 return block(name,q,p,lens,-1,list(zip(d['factors'],d['cm'],d['residual'])))[:2]
def axis(q):return I(Q*impulse(q/Q))
dest=Path('data/echo')
def main():
 dest.mkdir(exist_ok=True)
 d=np.load(path/'p2m_twin.npz')
 q=I(Q*d['x'][0]);p=I(Q*d['v'][0]);orig=digest(q,p)
 g=[(.215,.62)]*225+[(.055,.6)]*25;br=[(0.,0.)]*40
 block('grow',q,p,g)
 ix=comps(q/Q)[0];print('parent',snap(q/Q,p/Q,ix),flush=True)
 u=q[ix].copy();w=p[ix].copy();w+=axis(u);block('break',u,w,br);parts=comps(u/Q,2.3)[:2]
 sel=np.ones(len(q),bool);sel[ix]=False
 rest=np.ones(len(u),bool)
 for ind in parts:rest[ind]=False
 np.savez_compressed(dest/'partition.npz',ix=ix,qgas=q[sel],pgas=p[sel],qdebris=u[rest],pdebris=w[rest],a=parts[0],b=parts[1])
 kids=[]
 for r,ids in enumerate(parts):
  x0=u[ids].copy();v0=w[ids].copy();cx=I(x0.mean(0));cv=I(v0.mean(0));x0-=cx;v0-=cv
  rng=np.random.default_rng(130904+r)
  gas=cloud(rng,3.8,2800,.28);gas=gas[cKDTree(x0/Q).query(gas)[0]>1.14][:1100]
  vgas=vtemp(gas,rng.normal(size=gas.shape),.25)
  xx=np.vstack([x0,I(Q*gas)]);vv=np.vstack([v0,I(Q*vgas)])
  name='kid'+str(r)
  block(name,xx,vv,g)
  print(name,'new',len(gas),'old',len(ids),snap(xx/Q,vv/Q,comps(xx/Q)[0]),flush=True)
  np.savez_compressed(dest/(name+'_end.npz'),q=xx,p=vv,cx=cx,cv=cv)
 reverse(g,br,orig)
def reverse(g,br,orig):
 # Only boundary outputs, assignment, discarded matter, bath multipliers and rounding residuals.
 z=np.load(dest/'partition.npz')
 u=np.zeros((len(z['ix']),3),np.int64);w=u.copy();rest=np.ones(len(u),bool)
 for r,ids in enumerate([z['a'],z['b']]):
  name='kid'+str(r);d=np.load(dest/(name+'_end.npz'))
  xx,vv=inv(name,d['q'],d['p'],g)
  u[ids]=xx[:len(ids)]+d['cx'];w[ids]=vv[:len(ids)]+d['cv'];rest[ids]=False
 u[rest]=z['qdebris'];w[rest]=z['pdebris']
 inv('break',u,w,br);w-=axis(u)
 q=np.zeros((len(u)+len(z['qgas']),3),np.int64);p=q.copy();sel=np.ones(len(q),bool);sel[z['ix']]=False
 q[sel]=z['qgas'];p[sel]=z['pgas'];q[z['ix']]=u;p[z['ix']]=w
 inv('grow',q,p,g)
 print('INITIAL',orig,'RECONSTRUCTED',digest(q,p),'BIT_EXACT',digest(q,p)==orig,flush=True)
 assert digest(q,p)==orig
if __name__=='__main__':main()
