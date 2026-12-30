"""Switch each complete background at a common T. Preserve all eight abundances."""
from base import *
import subprocess
sys.path.insert(0,'../..')
import probe as p
edges=[2000,800,200,122,100,90,80,70,64,55,46,30]
def compile_so():
    s=Path('profile.cpp').read_text()
    def rep(x,y):
        nonlocal s
        assert s.count(x)==1
        s=s.replace(x,y)
    rep('struct Run{','''static int spliceIndex=-1, seen=0;
static double *states=nullptr;
extern "C" void identify(int j,double *p){spliceIndex=j;states=p;seen=0;}
extern "C" int flag(){return seen;}
static double cut[]={'''+','.join(map(str,edges))+'''};
struct Run{''')
    rep('  vector<double> edges={0.,xend};','''  vector<double> edges={0.,xend};
  for(auto t:cut)edges.push_back(log(T0*1000/t));''')
    rep('   y=s;', '''   y=s;
   for(unsigned j=0;j<sizeof(cut)/sizeof(double);j++){
     if(abs(grid[i]-log(T0*1000/cut[j]))<1e-13){
         if(spliceIndex==-1){for(int k=0;k<n;k++)states[n*j+k]=y[k];seen++;}
         if(spliceIndex==int(j)){for(int k=0;k<n;k++)y[k]=states[n*j+k];seen++;}
     }
   }''')
    Path('slice.cpp').write_text(s)
    subprocess.run('g++ -Wall -O3 -std=c++17 -fPIC -shared slice.cpp -o slice.so'.split(),check=True)
def run(q):
    lib=ct.CDLL('./slice.so')
    assert lib.init()
    for f in ('setbirth','configure','profile'):
        getattr(lib,f).argtypes=getattr(e.net,f).argtypes;getattr(lib,f).restype=getattr(e.net,f).restype
    lib.identify.argtypes=[ct.c_int,ct.c_void_p];lib.identify.restype=None
    sc=scenarios(q);rows=[];stress=[];ws={};xs={}
    off=next(r for r in read('donor') if r['word']=='A' and r['sign']=='1' and r['sector']=='off' and r['mode']=='neff' and r['q']==str(q))
    sc['VQM_neff']=(7,float(off['F']))
    z0=p.solve(0,1.,q,'L',0.)[0]
    def eq(n,j=-1,state=None):
        m,F=sc[n]
        if state is None:state=np.zeros((len(edges),8))
        native=e.net;e.net=lib
        try:
            lib.identify(j,state.ctypes.data)
            y=e.solve('A',w=.02230,q=q,table='L',F=F,lam=1.,law=c.series('A',1,m)[:2],birth=c.begin if m&8 else 0.,details=True)[0]
            assert lib.flag()==(1 if j>=0 else len(edges)) and y[4]<1.e-8
            return y,state
        finally:e.net=native
    for n,(m,f) in sc.items():
        xs[n]=eq(n)
        a,y,*_=p.solve(m,1.,q,'L',f)
        amp=max(abs(a[:,7]-np.interp(a[:,0],z0[:,0],z0[:,7])))
        for k in [2,3]:
            zy=p.solve(m,1.,q,'L',f,k,z0,False)[1]
            ws[n,k]=amp,delta(zy,y),max(abs(delta(xs[n][0],y)))
    grid=[10000]+edges+[0]
    for src,dst in [('QD','M'),('QD','H'),('QD','H_equal'),('MH','VQMH'),('MH','VQMH_dose'),('MH','VQMH_neff'),('M','VQM_neff')]:
        key=dict(q=q,src=src,dst=dst)
        for k in [2,3]:
            a,u,j=ws[src,k];b,v,l=ws[dst,k]
            stress.append(dict(**key,mode=k,src_max_dlog=a,dst_max_dlog=b,**vec(u,pre='src_'),**vec(v,pre='dst_'),**vec(v-u),edge_mesh_ppm=max(j,l)))
        A,X=xs[src];B,Y=xs[dst]
        # B high, A low; A high, B low.
        g1=[A]+[eq(src,i,Y)[0]for i in range(len(edges))]+[B]
        g2=[B]+[eq(dst,i,X)[0]for i in range(len(edges))]+[A]
        one=np.array([delta(v,u)for u,v in zip(g1,g1[1:])])
        two=np.array([delta(u,v)for u,v in zip(g2,g2[1:])])
        for v in [one,two]:assert max(abs(v.sum(axis=0)-delta(B,A)))<2.e-8
        for a,b,u,v in zip(grid,grid[1:],one,two):
            rows.append(dict(**key,hi=a,lo=b,**vec(u,pre='hot_first_'),**vec(v,pre='cold_first_'),**vec((u+v)/2),**vec((u-v)/2,pre='half_difference_')))
    return rows,stress
if __name__=='__main__':
    compile_so()
    with ProcessPoolExecutor(2)as pool:
        data=list(pool.map(run,[1600,3200]))
    for i,n in enumerate(['splice','weak_stress']):write(n,[r for row in data for r in row[i]])
