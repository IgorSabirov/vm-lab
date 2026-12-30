from load import *
from grains import analyze
def survivors():
    aa=[]
    for i in range(24):
        for s in 'pm':
            t=f'{i:02d}_{s}_090'
            d=np.load(path(t))
            if stats(d,int(d['n']))[0]:aa.append(t)
    return aa
if __name__=='__main__':
    if len(sys.argv)<2:
        for tag in survivors():print(tag)
    else:
        name=sys.argv[1]
        with np.load(path(name)) as d:
            x=d['bx'];v=d['bv']
        tag='r'+name[:2]+name[3]
        f=ROOT/'starts'/(tag+'.npz')
        if not f.exists():
            b,w,fac,thermo=growth(x,v)
            keep=comps(b)[0]
            np.savez(f,gx=x,gv=v,fx=b,fv=w,fac=fac,thermo=thermo,keep=keep,x=b[keep],v=w[keep])
        x=np.load(f)['x'];a=analyze(x)['summary']
        print(tag,len(x),a['n_distinct_exposed'],a['fcc'],a['hcp'],flush=True)
        probe_body(tag+'_p_090')
