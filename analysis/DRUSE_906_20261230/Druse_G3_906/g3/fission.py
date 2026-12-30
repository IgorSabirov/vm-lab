from prep import *
folder=Path('cases')
def make(i,b,face='raw',sgn=1,amp=2.15):
 P=np.load('data/'+face+'.npz');x=P['x'];v=P['v']*sgn;born=P['born'];H=P['hits']
 u=Dirs(144)[i];a=dz(x)@u;off=a[born==0].max()+b
 dv=dz(amp*np.tanh((a-off)[:,None]/.65)*u)
 tag=f'{face}-{i:03d}-{int(round(b*100)):03d}-'+('p'if sgn==1 else 'm')
 end,w=run(tag,x,v+dv,len(x),.004,[(40,0.,0.)],folder)
 comps2=comps(end,2.3);free=[jj for jj in comps2 if not (born[jj]==0).any()];j=free[0] if free else np.array([],dtype=int)
 old=np.isin(P['origin'],[85,88,118,122,148,152,177,562,1641])
 info=dict(tag=tag,n=len(j),gas1=sum(born[j]==1),gas2=sum(born[j]==2),original9=sum(old[j]),G2centers=sum(H[j]),frags=len(comps2),two=[len(t)for t in comps2[:2]])
 np.savez(folder/(tag+'-ids.npz'),ix=j,dv=dv,u=u,off=off,amp=amp,sign=sgn)
 print(info,flush=True)
 return info
if __name__=='__main__':
 i,b,face,sgn=sys.argv[1:];make(int(i),float(b),face,int(sgn))
