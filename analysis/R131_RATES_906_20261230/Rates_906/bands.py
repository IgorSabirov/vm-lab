"""Local logarithmic response and full removal with exactly paired control meshes."""
from base import *
def run(arg):
    m,q,t=arg
    data=[]
    def solve(lo,hi,f):return call(m,q,t,r=f,lo=lo,hi=hi)
    raw=call(m,q,t)
    edges=[0,46,50,55,60,64,70,75,80,85,90,100,110,120,130,160,200,10000]
    for lo,hi in list(zip(edges,edges[1:]))+[(0,10000),(0,64),(0,80),(0,120),(100,120)]:
        a=solve(lo,hi,1)
        for h in ([.001,.0005] if q==3200 else [.001]):
            u=solve(lo,hi,np.exp(h));v=solve(lo,hi,np.exp(-h))
            z=np.log(u[:3]/v[:3])/(2*h)
            data.append(dict(table=t,mask=c.name(m),q=q,lo=lo,hi=hi,h=h,**vec(z,pre='slope_'),**vec(delta(u,a),pre='plus_'),**vec(delta(v,a),pre='minus_'),mesh_ppm=max(abs(delta(a,raw))),mass=max(u[4],v[4],a[4])))
    return data
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:
        write('bands',(r for v in pool.map(run,product([0,4],[1600,3200],'LR')) for r in v))
