"""Solve with an explicitly provided forward table, reverse coefficients and time law."""
from pathlib import Path
import csv,json,ctypes as ct
import numpy as np
from qed import _qed_nuclear_rescale
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def write(n,header,rows):
    with open('out/'+n+'.csv','w') as f:
        c=csv.writer(f); c.writerow(header.split());c.writerows(rows)
net=ct.CDLL('./profile.so')
assert net.init()==1
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
net.configure.argtypes=[ct.c_int,arr,arr,arr,ct.c_int]
net.configure.restype=None
net.setbirth.argtypes=[ct.c_double]
net.setbirth.restype=None
net.profile.argtypes=[ct.c_double,ct.c_int,ct.c_int,arr,arr,arr,arr]
rx=json.load(open('data/canonical.json'))['rates']['reactions']
ids=[r['id']for r in rx]
u=np.array(rx[0]['T9']);v=np.array([r['values']for r in rx])
rp=np.load('data/rate_parameters.npz')
unc=np.array([rp[r]for r in ids])
abc=np.ascontiguousarray(rp['reverse_alpha_beta_gamma'])
root=Path('PR_rates')
files=[s.split(', ') for s in (root/'small.txt').read_text().splitlines()]
pr=read(root/'detailed_balance.csv')
assert [a[0] for a in files]==[r['name'] for r in pr]
abc2=np.ascontiguousarray([[float(r[k])for r in pr] for k in ('alpha','beta','gamma')])
g=np.logspace(-3,1,1000)
grid=np.unique(np.r_[g,u])
def interp(x,y,xn=grid):return np.array([np.interp(xn,x,r) for r in y])
pv=[];qv=[]
for name,f in files:
    x,y,_=np.loadtxt(root/f).T
    assert max(abs(x/g-1))<1e-6
    pv.append(y); corr=_qed_nuclear_rescale(name,g)
    qv.append(y if corr is None else y*corr)
# The union of knots reproduces both underlying linear interpolants.
L=interp(u,v); C=interp(u,interp(g,pv,u)); P=interp(g,pv); Q=interp(g,qv)
variants={'L':(L,abc),'C':(C,abc),'P':(P,abc),'Q':(Q,abc),'R':(Q,abc2)}
w0=.02242
records=read('data/times.csv')
laws={}
for word in 'AB':
    a=sorted((float(r['recordable_P']),int(r['escaped_bits'])) for r in records if r['word']==word and int(r['loss']))
    t,e=map(np.array,zip(*a))
    assert sum(e)==dict(A=385,B=341)[word] and e.min()>0
    laws[word]=(t,e/4608)
def solve(word='A',w=w0,F=1.,lam=1.,q=1600,table='L',weak=0,law=None,old=False,birth=0.,details=False):
    t,b=laws[word] if law is None else law
    time=t*float(lam);weight=b*float(F)
    if word=='0':weight=weight*0
    tab,bal=variants[table] if isinstance(table,str) else table
    knots=grid
    if old:knots=u;tab=v;bal=abc
    assert tab.shape==(12,len(knots)) and bal.shape==(3,12) and weak==0
    net.configure(len(knots),knots,tab,bal,weak)
    net.setbirth(birth*float(lam))
    skip=int(birth>0 and birth<t[0])
    if skip:time=np.r_[birth*lam,time];weight=np.r_[0.,weight]
    y=np.empty(16);kt=np.empty_like(time)
    ret=net.profile(w,q,len(time),time,weight,kt,y)
    if ret or not np.isfinite(y).all() or min(y[:8])<0 or y[10]>1e-7:raise ValueError((ret,y))
    kt=kt[skip:]
    result=np.array([1e5*y[2]/y[1],4*y[5],1e10*(y[6]+y[7])/y[1],y[9],y[10],kt.max(),kt.min(),1e10*y[6]/y[1],1e10*y[7]/y[1]])
    return (np.r_[result,y[12:]],kt) if details else result
# no-source runs retain only a zero-weight event to locate the interface
laws['0']=(np.array([100.]),np.zeros(1))
def log3(*a,**kw):return np.log(solve(*a,**kw)[:3])
def nuisance(n=0.,p=0.):
    vv=v.copy();vv[2]*=unc[2]**n;vv[3]*=unc[3]**p
    return interp(u,vv),abc
