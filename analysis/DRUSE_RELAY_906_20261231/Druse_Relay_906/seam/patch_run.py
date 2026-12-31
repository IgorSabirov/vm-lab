"""Follow-up after H3: a single selected spherical subfragment of the fresh G4 matter."""
from regrow import *
from functools import lru_cache
@lru_cache(maxsize=8)
def entry(radius=3.70):
 z=np.load(P/'in/2m100.npz');m=len(z['x'])
 ids=np.flatnonzero((np.arange(len(z['y']))>=m)&(np.linalg.norm(z['y']-z['y'][1260],axis=1)<radius))
 x=centered(z['y'][ids]);v=centered(z['v'][ids])
 g,w,rs=bath(x,'2m100')
 assert {1260,1473,1606}<=set(ids)
 return ids,x,v,g,w,rs
if __name__=='__main__':
 import argparse,md
 parser=argparse.ArgumentParser()
 parser.add_argument('--radius',type=float,default=3.70)
 parser.add_argument('--sign',type=int,choices=(-1,1))
 parser.add_argument('dt',type=float,nargs='+')
 args=parser.parse_args()
 ids,x,v,g,w,rs=entry(args.radius)
 prefix='' if args.radius==3.7 else f'{args.radius:.2f}_'
 print('G4',len(ids),'G5',len(g),rs,flush=True)
 out=P/'patch';out.mkdir(exist_ok=True)
 for dt in args.dt:
    for sign in ([args.sign] if args.sign else [1,-1]):
        print(dt,sign,flush=True)
        X,V,th=md.run(np.vstack((sign*x,g)),np.vstack((sign*v,w)),dt=dt,blocks=275,save=25,warm=250,alpha=.62,temp=.222)
        np.savez_compressed(out/f'{prefix}{sign}_{dt}.npz',X=X,th=th,ids=ids,seed=rs)
