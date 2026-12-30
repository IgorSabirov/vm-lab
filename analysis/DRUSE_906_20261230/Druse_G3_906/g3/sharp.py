from prep import *
def strong(i,sgn,amp,b,width):
 p=np.load('data/raw.npz');x=p['x'];v=p['v']*sgn;born=p['born'];H=p['hits'];h=Dirs(144)[i];a=dz(x)@h
 off=a[born<2].max()+b
 dv=dz(amp*np.tanh((a-off)[:,None]/width)*h)
 tag=f'raw-{i:03d}-W{int(round(100*width))}A{int(round(amp*100))}D{int(round(100*b))}-'+('p' if sgn==1 else 'm')
 end,w=run(tag,x,v+dv,len(x),.004,[(40,0.,0.)],Path('cases'))
 pieces=comps(end,2.3);free=[j for j in pieces if (born[j]==2).all()]
 j=free[0] if free else np.array([],dtype=int)
 np.savez('cases/'+tag+'-ids.npz',ix=j,dv=dv,u=h,off=off,amp=amp,sign=sgn,width=width)
 print(tag,len(j),int(sum(H[j])),[len(q) for q in pieces[:3]],flush=True)
if __name__=='__main__':
 i,s,a,b,w=sys.argv[1:]
 strong(int(i),int(s),float(a),float(b),float(w))
