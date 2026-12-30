from clocks import *
from math import lcm
from multiprocessing import Pool
I=induct
def cyclic_key(a,b):
 k=sorted([tuple(sorted((a[i:]+a[:i],b[i:]+b[:i]))) for i in range(len(a))if int(a[i],16)&5])
 return k[0]
def solve(w):
 s=-1
 r=I.find(w,s,limit=1700)
 assert r.get('kappa')=='4/3',(w,r.keys())
 p,state=I.start(w,s);n,x,c=r['state'];t=0
 assert p==3
 pref=[[] for i in range(9)];cyc=[[]for i in range(9)]
 def push(z,t,a):
    N,Y,C=z
    for i in range(3):
     for j in range(3,6):
       if Y[i]==Y[j]:yes=not(C[i]==C[j]==1)
       else:yes=(C[i]==C[j]==1 and I.mod(Y[i]-Y[j],N)==1 and Y[i]not in Y[3:]and Y[j]not in Y[:3])
       if yes:a[i*3+j-3].append(t)
 while t<r['anchor']:
    push(state,t,pref);dt,state,_=I.tick(state,p,s);t+=dt
 assert state==r['state']and t==r['anchor']
 z=(I.Aff(n,r['delta_L']),tuple(I.Aff(v,d) for v,d in zip(x,r['delta_x'])),c)
 dt=I.Aff(0)
 for _ in range(r['period_blocks']):
    push(z,dt,cyc)
    d,z,_=I.tick(z,p,s);dt+=d
 assert dt==I.Aff(r['duration0'],r['duration_slope'])and all(len(u)==r['passages_per_pair']for u in cyc)
 def at(k,j):
    if j<len(pref[k]):return pref[k][j]
    n,index=divmod(j-len(pref[k]),len(cyc[k]));u=cyc[k][index]
    return t+n*dt.a+n*(n-1)//2*dt.b+u.a+u.b*n
 return [t,r['period_blocks'],dt.a,dt.b,r['passages_per_pair'],max(map(len,pref))], at
def prove(pair):
 a,b=pair;x,ax=solve(a);y,by=solve(b)
 # Starting with h, each event of residue j mod m follows a quadratic polynomial in the block number.
 h=max(x[-1],y[-1]);m=lcm(x[-2],y[-2])
 for i in range(9):
    for j in range(h+3*m):assert ax(i,j)==by(i,j),(a,b,i,j,ax(i,j),by(i,j))
 ts=[]
 for s in (1,-1):
    r=tape(a,s,96,0)[0];z=tape(b,s,96,0)[0]
    for k in ('E','T'):
        ts.append(next((i for i in range(96)if r[i][k]!=z[i][k]),-1))
 assert ts[0]>=0 and ts[2]==-1
 return [a,b,*x,*y,h,m,*ts]
if __name__=='__main__':
 out=Path(sys.argv[1]);q=Counter()
 for r in csv.DictReader((out/'ambiguous.csv').open()):
    if r['proved']=='0':
      assert r['readout']=='E-' and r['size']=='2'
      q[cyclic_key(*r['words'].split())]+=1
 assert len(q)==168 and set(q.values())=={3}
 with Pool(4) as worker, (out/'negative.csv').open('w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('X Y tX stepsX aX bX rX hX tY stepsY aY bY rY hY h m diff_Eplus diff_Tplus diff_Eminus diff_Tminus'.split())
    for row in worker.imap(prove,sorted(q)):w.writerow(row);f.flush()
 print('Resolved',sum(q.values()),'pairs through',len(q),'affine comparisons')
