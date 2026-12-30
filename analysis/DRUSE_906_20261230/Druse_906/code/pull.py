from engine import *
import sys
p=np.load('trials/p0.2_0.16_0.65_200.npz')
take=comps(p['x'])[0]
x=dz(p['x'][take]);v=dz(p['v'][take]);m=MD(x,v)
for j in range(25):
 m.run(60);w=m.get('v');m.set('v',w*np.sqrt(1+.65*(.06/T(w)-1)))
x=m.get('x');v=m.get('v')
m.close()
for t in sys.argv[1:]:
 b=float(t)
 a=np.array([1,.2,.1]);a=a/np.linalg.norm(a)
 imp=dz(np.tanh((x@a)[:,None]/.65)*a*b)
 v1=v+imp
 m=MD(x,v1)
 E=m.E()
 for j in range(1,41):
  m.run(60)
  if j in (8,16,24,32,40):
   xx=m.get('x');cc=comps(xx);w=m.get('v');Q,C=q6(xx)
   print(t,j,round(E/len(x),2),round((m.E()-E)/len(x),6),[(len(i),int((C[i]>=7).sum()),round(T(w[i]),2)) for i in cc[:4] if len(i)>10],flush=True)
 m.close()
