from pathlib import Path
import csv,json,sys,os,math,ctypes as ct
import numpy as np
from scipy.interpolate import CubicSpline
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
OUT=Path.cwd().parent/'results'
OUT.mkdir(exist_ok=True)
sys.path[:0]=[os.getcwd(),str(ROOT/'inputs')]
import engine as E
import coupling as C
T0,T1=np.fromstring(Path('inputs.dat').open().readline(),sep=' ')[1:3]
XEND=np.log(T0/T1)
def read(file):return list(csv.DictReader(open(file)))
def wr(name,rows):
 rows=list(rows)
 with (OUT/(name+'.csv')).open('w',newline='')as f:
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
CH=['D','Y','Li']
def vec(a,p=''):return {p+k:v for k,v in zip(CH,a)}
def delta(a,b):return 1.e6*np.log(np.asarray(a)[:3]/np.asarray(b)[:3])
sc={'zero':(0,0.)}
for r in read(ROOT/'rates/results/solver_runs.csv'):
 if (r['solver'],r['table'],r['q'],r['key'])==('Alexander3','L','3200','base'):
    sc[r['name']]=(int(r['mask']),float(r['F']))
r=next(x for x in read(ROOT/'rates/results/donor.csv')if [x[k]for k in ('word','sign','q','sector','mode')]==['A','1','3200','off','neff'])
sc['VQM_neff']=(7,float(r['F']))
pairs=[('zero','QD'),('QD','H'),('QD','H_equal'),('QD','M'),('MH','VQMH'),('MH','VQMH_dose'),('MH','VQMH_neff'),('M','VQM_neff')]
lib=ct.CDLL('./nu.so')
assert lib.init()
for f in ['setbirth','configure','profile']:
 a=getattr(lib,f);b=getattr(E.net,f);a.argtypes=b.argtypes;a.restype=b.restype
lib.setup.argtypes=[ct.c_double,ct.c_int,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p];lib.setup.restype=None
E.net=lib
def solve(name,q=3200,heat=1.,weak=None,rho=None,table='L',scheme='A',record=False,kind='abs'):
 m,f=sc[name]
 mode=0 if kind=='ratio' else 2
 if scheme=='R':mode+=1
 size=0;ptr=None
 if weak is not None or rho is not None:
    size=len(weak)if weak is not None else len(rho)
    a=np.zeros((size,3))
    if weak is not None:a[:,:2]=np.log(np.maximum(weak,1.e-130))
    else:mode%=2
    if rho is not None:a[:,2]=rho
    spline=np.ascontiguousarray(CubicSpline(np.linspace(0,XEND,size),a).c.transpose(1,2,0))
    ptr=spline.ctypes.data
 tr=np.empty((8*q+2400,10)) if record else None
 lib.setup(heat,-1 if record else mode,size,ptr,len(tr)if record else 0,tr.ctypes.data if record else None)
 z=E.solve('A',w=.02230,q=q,table=table,F=f,lam=1.,law=C.series('A',1,m)[:2],birth=C.begin if m&8 else 0.,details=True)[0]
 if record:return tr[:lib.used()].copy()
 assert z[4]<1.e-8
 return z
@lru_cache(None)
def bg(name,q,heat):return solve(name,q,heat,record=True)
def grid(T,name,q,heat):
 z=bg(name,q,heat)
 return CubicSpline(z[:,0],z[:,[1,2,8]])(np.log(T0/T)).T
def temperatures(n):return T0*np.exp(-np.linspace(0.,XEND,n))
