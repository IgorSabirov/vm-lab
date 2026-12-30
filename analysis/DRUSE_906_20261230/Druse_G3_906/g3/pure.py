from evaluation import *
def axes(k):
 p=np.load('data/'+k+'.npz');x=dz(p['x']);b=p['born']
 hits=x[np.isin(p['sel'],F[k+'_fresh'])]
 e=Dirs(2500);w=(x[b<2]@e.T).max(0)
 s=hits@e.T-w
 # Prefer centres deep inside the detached side, and multiple fully detached shells
 score=np.clip(s-.50,0,2).sum(0)
 chosen=[]
 for i in np.argsort(-score):
  if any(e[i]@e[a]>.91 for a in chosen):continue
  chosen.append(i)
  if len(chosen)==4:break
 if __name__=='__main__'and len(sys.argv)==1:
  for i in chosen:print(k,i,e[i].round(2),np.round(sorted(s[:,i]),1),sum(x@e[i]>w[i]+.25))
 return chosen
def do(k,idx,sgn,off0,a,width):
 p=np.load('data/'+k+'.npz');x=p['x'];v=p['v'];b=p['born'];u=Dirs(2500)[idx];z=dz(x)@u;off=z[b<2].max()+off0
 dv=dz(a*np.tanh((z-off)[:,None]/width)*u)
 tag=f'{k}-{idx}-P{int(round(width*1000))}A{int(round(100*a))}D{int(round(off0*100))}-'+('p'if sgn==1 else 'm')
 X,V=run(tag,x,v*sgn+dv,len(x),.004,[(40,0.,0.)],Path('cases'))
 parts=comps(X,2.3);j=next((r for r in parts if min(b[r])==2),np.array([],dtype=int))
 np.savez('cases/'+tag+'-ids.npz',ix=j,dv=dv,u=u,off=off,amp=a,sign=sgn,width=width)
 if len(j)>=40:
  row=source_info(tag)[0];print(*(row[t]for t in ['tag','n','g1','from9new','rbreak','sameFresh','inCluster','Tint']),flush=True)
 else:print(tag,len(j),flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:
  for k in ['raw','rot','newbath','half']:axes(k)
 else:
  k,idx,s,d,a,w=sys.argv[1:];do(k,int(idx),int(s),float(d),float(a),float(w))
