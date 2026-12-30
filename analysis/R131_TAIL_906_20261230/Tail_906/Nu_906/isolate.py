"""Isolate the two terms of the cooling law *only in the nuclear integration*.
Bit 0: change neutrino energy in H. Bit 1: use actual heat exchange Q.
Both evaluate on the Q=1 trajectory, including its external sector and rho_b.
The Q=0 neutrino profile is independent of H when T_gamma labels time.
"""
from pathlib import Path
import subprocess
s=Path('nu.cpp').read_text()
def replace(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
replace('struct Run{','''
static double *offz=nullptr;
static int mode2=3,nz=0;
extern "C" void maskclock(double *s,int n,int mode){
 offz=s;nz=n;mode2=mode;
}
static double interpz(double x){
 int j=clamp(int(x*(nz-1)/xend),0,nz-2);
 double t=x-j*(xend/(nz-1));auto a=offz+4*j;
 return ((a[0]*t+a[1])*t+a[2])*t+a[3];
}
struct Run{''')
replace('BG rhs(double x,BG b){','BG rhs(double x,BG b,bool probe=false){')
replace('double H=H0*T*T*sqrt(c[0]+rn+rd);','''double neutrinos=rn;
  if(probe && !(mode2&1))neutrinos=7*pi*pi/40*exp(4*interpz(x));
  double H=H0*T*T*sqrt(c[0]+neutrinos+rd);''')
replace('double dt=c[2]/','if(probe && !(mode2&2))Q=0.; double dt=c[2]/')
replace('rhs(x+h*u,b).t,nuc','rhs(x+h*u,b,true).t,nuc')
replace('scale=h*rhs(X,b).t','scale=h*rhs(X,b,true).t')
Path('probe.cpp').write_text(s)
subprocess.run('g++ -std=c++17 -shared -fPIC -O3 probe.cpp -o probe.so'.split(),check=True)
from scan import *
import core
p=ct.CDLL('./probe.so')
for f in ['setbirth','configure','profile','setup']:
    getattr(p,f).argtypes=getattr(lib,f).argtypes;getattr(p,f).restype=getattr(lib,f).restype
p.maskclock.argtypes=[ct.c_void_p,ct.c_int,ct.c_int];p.maskclock.restype=None
assert p.init()
E.net=p
core.lib=p
network=read(OUT/'network.csv')
T,d=loadcurves(OUT/'weak.npz')
def calc(m):
 res=[]
 for scheme,n,q in [('A',3201,3200),('A',1601,1600),('R',3201,3200)]:
    x=np.linspace(0,XEND,n)
    z=grid(T0*np.exp(-x),m,q,0)[1]
    sp=np.ascontiguousarray(CubicSpline(x,z).c.T)
    def val(j):
        p.maskclock(sp.ctypes.data,n,j)
        return solve(m,q=q,weak=d['zero']['id'],scheme=scheme)[:3]
    a,b,c,e=map(val,range(4))
    k=[r for r in network if r['name']==m and r['table']=='L'and r['scheme']==scheme and int(r['q'])==q]
    def get(stage):return np.array([float(r[i])for r in k if r['stage']==stage for i in CH])
    assert np.max(abs(delta(e,get('clock'))))<.00001
    base=get('id')
    y=get('qonly')if scheme=='A'else solve(m,q=q,heat=0,weak=d['zero']['id'],scheme=scheme,rho=3*(grid(T,m,q,1)[2]-grid(T,m,q,0)[2]))[:3]
    rnu=delta(b,a);ex=delta(c,a);mi=delta(e,a)-rnu-ex
    full=delta(e,base)
    den=delta(y,base);src=delta(a,y)
    assert max(abs(full-den-src-rnu-ex-mi))<1.e-6
    for name,v in dict(rho_b=den,source=src,nu=rnu,Q=ex,interaction=mi,nu_sym=rnu+mi/2,Q_sym=ex+mi/2,heat=full).items():
        res.append(dict(name=m,q=q,scheme=scheme,term=name,**vec(v)))
 return res
with ProcessPoolExecutor(int(os.getenv('JOBS','4')))as pool:wr('cooling',(r for rows in pool.map(calc,list(sc))for r in rows))
