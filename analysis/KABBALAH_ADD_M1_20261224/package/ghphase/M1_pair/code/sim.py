from model import *
from concurrent.futures import ThreadPoolExecutor
import hashlib,sys
assert hashlib.sha256(Path('PREDICTION.md').read_bytes()).hexdigest()==Path('prediction.sha256').read_text().split()[0]
speeds=np.linspace(15.655,15.69131,16)
def line(args):
    s,x,h,N=args
    init,ev,raw=steer(s,x,.01,h)
    y=raw.copy();y[0]=x;y[8]=.01
    alltimes=[];states=[]
    for mult in (1,-1):
        z=y.copy();z[0]*=mult
        ticks,ys=run(z,N,h)
        alltimes.append([np.pad(ts,(0,N+25-len(ts)),constant_values=np.nan) for ts in ticks])
        states.append(ys)
    return init,np.array([np.pad(e,(0,4-len(e)),constant_values=np.nan) for e in ev]),raw,y,alltimes,states
if __name__=='__main__':
    dest=Path(sys.argv[1]);dest.mkdir(exist_ok=True)
    for hs in sys.argv[2:]:
        h=float(hs)*1e-6; N=64
        with ThreadPoolExecutor(7) as pool:
            r=list(pool.map(line,[(s,x,h,N) for s in speeds for x in (-.001,.001)]))
        init,pre,raw,y,tt,st=map(np.array,zip(*r))
        np.savez_compressed(dest/('run_'+hs+'.npz'),init=init,pre=pre,raw=raw,y=y,times=tt,states=st,h=h)
        print(hs,'saved',flush=True)
