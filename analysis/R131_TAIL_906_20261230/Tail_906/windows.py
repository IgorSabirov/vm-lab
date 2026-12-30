"""Pulse-aligned temperature switches. Full 8-species R131 abundances are retained."""
from pathlib import Path
import sys,os,subprocess,ctypes as ct,tempfile,csv
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import CubicSpline
SRC=Path(sys.argv[1]).resolve()
OUT=Path(sys.argv[2]).resolve()
OUT.mkdir(exist_ok=True,parents=True)
tmp=tempfile.TemporaryDirectory()
work=Path(tmp.name)/'work'
subprocess.run([sys.executable,'-B',SRC/'prepare.py',work],check=True)
os.chdir(work)
sys.path[:0]=[str(SRC),str(work)]
import core as C
from scan import loadcurves
cpp=Path('nu.cpp').read_text()
def rep(a,b):
 global cpp
 assert cpp.count(a)==1,a
 cpp=cpp.replace(a,b)
rep('int weakidx;', '''int weakidx;
static double *second=nullptr,*store_y=nullptr,*edges0=nullptr;
static int ncut=0, slots=0, nstored=0;
static double start_x=0,end_x=0;
static bool swap_rates=false;
extern "C" void window(double *sec,double lo,double hi,double *data,int capacity,double *cuts,int n){
 second=sec;start_x=lo;end_x=hi;store_y=data;slots=capacity;edges0=cuts;ncut=n;nstored=0;
}
extern "C" int count_y(){return nstored;}
''')
rep('auto a=sp+12*i+4*col;', 'auto a=(swap_rates && col<2?second:sp)+12*i+4*col;')
rep('sort(edges.begin(),edges.end());','for(int i=0;i<ncut;i++)edges.push_back(edges0[i]); sort(edges.begin(),edges.end());')
rep('auto prev=history[i-1];','swap_rates=(x+h/2>=start_x && x+h/2<end_x);auto prev=history[i-1];')
rep('maxerr=max(maxerr,abs(mass-1));','''maxerr=max(maxerr,abs(mass-1));
   if(nstored>=slots)return -9;
   auto rec=store_y+10*nstored++;
   rec[0]=grid[i];rec[1]=r.t;for(int k=0;k<8;k++)rec[2+k]=y[k];''')
Path('windows.cpp').write_text(cpp)
subprocess.run('g++ -std=c++17 -O3 -shared -fPIC windows.cpp -o windows.so'.split(),check=True)
lib=ct.CDLL('./windows.so')
for f in ['setbirth','configure','profile','setup']:
 v=getattr(lib,f);u=getattr(C.lib,f);v.argtypes=u.argtypes;v.restype=u.restype
P=ct.c_void_p;I=ct.c_int;D=ct.c_double
lib.window.argtypes=[P,D,D,P,I,P,I];lib.window.restype=None
lib.count_y.restype=I
assert lib.init()
C.E.net=C.lib=lib
T,d=loadcurves(SRC/'results/weak.npz')
R=C.read(SRC/'results/network.csv')
def write(file,items):
 with (OUT/(file+'.csv')).open('w',newline='')as f:
    w=csv.DictWriter(f,list(items[0]),lineterminator='\n');w.writeheader();w.writerows(items)
species='neutron proton Dn tn He3 He4 Li7 Be7'.split()
def analyze(y):
 n,p,D,t,e,a,l,b=y.T
 return np.stack([D/p,4*a,(l+b)/p,p,D,l+b,n+D+2*t+e+2*a+4*l+3*b,(e+t)/p,1-4*a],axis=-1)
names=['D','Y','Li','H_num','D_num','A7_num','Ntot','He3late','H_from_Y']
def vec(x,pre=''):return {pre+i:v for i,v in zip(names,x)}
def lograt(a,b):return 1e6*np.log(analyze(a)/analyze(b))
def run(task):
 m,q,scheme,table,mode=task
 ref={r['stage']:r for r in R if (r['name'],r['q'],r['scheme'],r['table'])==(m,str(q),scheme,table)}
 a,b={'shape':('electron','spec'),'flavor':('avg','electron'),'null':('electron','electron'),'mean':('avg','spec')}[mode]
 u,v=d[m][a],d[m][b]
 if mode=='shape':pass
 n=len(u)
 mat=np.c_[np.log(v),np.zeros(n)]
 spline=np.ascontiguousarray(CubicSpline(np.linspace(0,C.XEND,n),mat).c.transpose(1,2,0))
 # Force ordinary temperature boundaries into the common thermal mesh. The
 # solver itself already puts knots at actual time-of-release events.
 kept=[2000.,1200.,1000.,800.,600.,400.,300.,200.,150.,122.,100.,80.,64.,46.,30.,20.]
 edges=np.log(C.T0*1000/np.array(kept))
 cuts={str(int(t)):x for t,x in zip(kept,edges)}
 cuts['first']=np.log(C.T0*1000/float(ref[a]['Tmax']))
 cuts['last']=np.log(C.T0*1000/float(ref[a]['Tmin']))
 cuts['end']=C.XEND
 st=sorted(cuts.items(),key=lambda r:r[1])
 meta=dict(name=m,mode=mode,q=q,scheme=scheme,table=table)
 data=np.empty((8*q+2600,10))
 def one(lo,hi,history=False):
    lib.window(spline.ctypes.data,lo,hi,data.ctypes.data,len(data),edges.ctypes.data,len(edges))
    ans=C.solve(m,q=q,scheme=scheme,table=table,weak=u)
    z=data[:lib.count_y()]
    y=z[-1,2:].copy()
    assert np.max(abs(analyze(y)[:3]*[1e5,1,1e10]-ans[:3]))<1e-12
    if history:return z.copy(),ans
    return y
 on,y1=one(0,C.XEND,True);off,y0=one(0,0,True)
 assert np.array_equal(on[:,:2],off[:,:2])
 def archived(stage):return np.array([float(ref[stage][ch])for ch in C.CH])
 rows=[];hist=[];ab=[];allruns=[]
 r=lograt(on[-1,2:],off[-1,2:])
 checks=[dict(**meta,dx_Neff=y1[3]-y0[3],max_mass=max(y0[4],y1[4]),max_abs_error_a=max(abs(C.delta(y0,archived(a)))),max_abs_error_b=max(abs(C.delta(y1,archived(b)))),**vec(r),**C.vec(r[:3]-C.delta(archived(b),archived(a)),'delta_'))]
 prev=None;prevname='hot';top=1000*C.T0
 for key,x in st:
    j=np.argmin(abs(on[:,0]-x))
    assert abs(on[j,0]-x)<2e-9,(m,key,x,on[j,0]-x)
    t=1000*C.T0*np.exp(-x); A,B=off[j,2:],on[j,2:]
    for stage,vals in [('off',A),('on',B)]:
        ab.append(dict(**meta,at=key,keV=t,seconds=on[j,1],stage=stage,**dict(zip(species,vals))))
    with np.errstate(divide='ignore',invalid='ignore'):
        c=lograt(B,A)
    hist.append(dict(**meta,at=key,keV=t,seconds=on[j,1],**{k:v if np.isfinite(v)else ''for k,v in vec(c).items()}))
    # Final vector for hot-only and cold-only interventions at this cut.
    if key=='end':p,z=on[-1,2:],off[-1,2:]
    elif prev is not None and abs(t-top)<1.e-8:p,z=prev[-2:]
    else:p,z=one(0,x),one(x,C.XEND)
    hot=lograt(p,off[-1,2:]);cold=lograt(z,off[-1,2:])
    late=lograt(on[-1,2:],p);early=lograt(on[-1,2:],z)
    accum=(hot+early)*.5
    for flag,pr in [('hot_only',p),('cold_only',z)]:
        allruns.append(dict(**meta,at=key,keV=t,switch=flag,**dict(zip(species,pr))))
    if top-t>1e-8:
        h0,l0=(prev[0],prev[1])if prev else (np.zeros_like(hot),r)
        fwd=hot-h0;rev=l0-cold
        rows.append(dict(**meta,high=prevname,low=key,top=top,bottom=t,**vec((fwd+rev)/2),**vec((fwd-rev)/2,'half_')))
    prev=hot,cold,p,z
    prevname=key;top=t
    checks[0]['mesh_error']=max(checks[0].get('mesh_error',0.),abs(on[j,0]-x))
    hist[-1].update(**vec(early,'hot_last_'),**vec(hot,'hot_first_'),**vec(cold,'cold_first_'),**vec(late,'cold_last_'),**vec((cold+late)/2,'tail_'),**vec(r-hot-cold,'interaction_'))
 for ch,V in zip(names,r):
    assert abs(sum(w[ch]for w in rows)-V)<1e-6
 return rows,hist,ab,checks,allruns
if __name__=='__main__':
 tasks=[]
 for m in C.sc:
    for q,alg,t in [(3200,'A','L'),(1600,'A','L'),(3200,'R','L')]:
        tasks.append((m,q,alg,t,'shape'))
    if m in ['H','QD','H_equal','MH','VQMH_neff']:
        tasks.append((m,3200,'A','R','shape'))
        for mode in ['mean','flavor']:tasks.append((m,3200,'A','L',mode))
 tasks.append(('H',3200,'A','L','null'))
 tasks.sort(key=lambda t:(t[0]!='H',t[0]!='QD',t[1]!=3200))
 with ProcessPoolExecutor(int(os.getenv('JOBS',5)))as pool:
    out=[]
    for t,line in zip(tasks,pool.map(run,tasks)):
        out.append(line)
        if t[0]=='H'and t[2:] == ('A','L','shape'):
            print(t,[(r['at'],r['tail_Y'])for r in line[1]],flush=True)
        else:print(t,flush=True)
 for j,k in enumerate(['windows','cuts','abundances','control','raw_switches']):write(k,[r for result in out for r in result[j]])
