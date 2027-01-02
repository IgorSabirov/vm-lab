"""NEVO ν_e. Run python moments/check.py source/Tail_906/Nu_906/transport"""
import csv, hashlib, sys
from pathlib import Path
import numpy as np
from scipy.special import eval_laguerre, expit, zeta
from scipy.optimize import root, brentq
from scipy.interpolate import CubicSpline, PchipInterpolator

out = Path(__file__).resolve().parent
path = Path(sys.argv[1]) if len(sys.argv)>1 else out / "input"
def read(name, sha):
    p = path/(name+".csv")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return np.loadtxt(p, delimiter=",")
def csv_out(name, rows):
    with (out/(name+".csv")).open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)
y=read('NEVOGrid','3624b7038ebf4e7918b6415f555ea8ce8c738e7727f570ff53a8c9b9a9d040de')
a=read('NEVOPRIMAT','8e3c1a7cfd9b7ce8d848521cccb90ef615b54c453944746a6a98b0678f8976c2')
assert y.shape==(80,) and a.shape==(600,86)
T=0.51099895*a[:,1]/a[:,0]
assert np.all(np.diff(T)<0)
gF,eF,mF,tF=a[-1,1:5]
neff=(11/4)**(4/3)*(eF**4+mF**4+tF**4)/gF**4
# First 80 roots of L_439. Exact Gauss–Laguerre weights for integral exp(-y) F(y).
N=439
assert np.max(abs(eval_laguerre(N,y))*np.exp(-y/2)) < 1e-10
w=y/((N+1)*eval_laguerre(N+1,y))**2
W=w*np.exp(y)*y**np.arange(2,6)[:,None]
def fd(z,xi=0):
    return expit(xi-y/z)
def M(f):
    return W@f
thermal=M(fd(1))[:2]/[1.5*zeta(3.),7*np.pi**4/120]-1
assert np.max(abs(thermal)) < 2e-12
def match(n,r,z):
    # Auxiliary FD with common fugacity for ν and anti-ν. No lepton asymmetry.
    q=root(lambda p: M(fd(*p))[:2]/[n,r]-1,[z,0.],tol=1.e-11)
    assert np.max(abs(q.fun)) < 1.e-12
    return q.x
assert np.max(abs(match(*M(fd(1))[:2],1)-[1,0]))<1e-12
D=fd(1)*(1+a[:,6:])
allres=M((D-expit(-y/a[:,2,None])).T)/M(expit(-y/a[:,2,None]).T)
mask=(T>=.05)&(T<=2.)
worst=np.max(abs(allres[1,mask]))
assert worst<1e-11
csv_out("grid_moments",[dict(T_MeV=t,dn=r[0],drho=r[1],dM4=r[2],dM5=r[3]) for t,r in zip(T,allres.T)])
sl=CubicSpline(-np.log(T),a)
def at(t): return sl(-np.log(t))
def zero(s):
    return CubicSpline(y,s).roots(extrapolate=False)[-1]
def linear(s):
    i=np.flatnonzero(np.diff(np.sign(s)))[-1]
    return y[i]-s[i]*(y[i+1]-y[i])/(s[i+1]-s[i])
dgF=D[-1]/fd(eF)-1
def nice(x): return float('%.12g'%x)
rows,profile,fit=[],[],[]
for t in [4.,2.6,2.,1.18,.8,.76,.34,.30,.20,.16,.14,.10,.05,T[-1]]:
    j=np.argmin(abs(T-t))
    for mode,r,time in [('nearest',a[j],T[j]),('cubic',at(t),t)]:
        x,g,e,m,b,h=r[:6]
        d=r[6:]
        f=fd(1)*(1+d)
        dg=f/fd(e)-1
        dn,dr,d4,d5=M(f)/M(fd(e))-1
        rows.append(dict(mode=mode,target_MeV=t,T_MeV=time,z_gamma=g,z_e=e,z_mu=m,z_tau=b,Nheat=h,
            gain_e=(e-1)/(eF-1),gain_em=(e-m)/(eF-mF),gain_gamma=(g-1)/(gF-1),
            gain_rho_e=(e**4-1)/(eF**4-1),gain_rho_all=(e**4+m**4+b**4-3)/(eF**4+mF**4+tF**4-3),
            dn=dn,drho=dr,dM4=d4,dM5=d5,zero_lin=linear(dg),zero_cubic=zero(dg),
            zero_pchip=PchipInterpolator(y,dg).roots(extrapolate=False)[-1],
            min_grid_y=y[dg.argmin()],min_grid_dg=min(dg)))
        n,rho=M(f)[:2]
        xi=brentq(lambda q:M(fd(e,q))[0]-n,-.1,.1,xtol=1.e-15)
        z2,xi2=match(n,rho,e)
        for kind,z,q in [('thermal',e,0),('number',e,xi),('both',z2,xi2)]:
            ff=fd(z,q)
            rr=M(f)/M(ff)-1
            fit.append(dict(mode=mode,target_MeV=t,T_MeV=time,fit=kind,z=z,z_rel_shift=z/e-1,xi=q,
                model_rho_vs_nevo=M(ff)[1]/rho-1,nevo_n_vs_model=rr[0],nevo_rho_vs_model=rr[1],
                nevo_M4_vs_model=rr[2],nevo_M5_vs_model=rr[3],dg_y24185=f[20]/ff[20]-1,dg_y80128=f[37]/ff[37]-1))
        # Both a true fixed coordinate and the nearest native node.
        for k in [.53,1.1,2.,2.42,4.65,4.9,5.,5.1,8.,11.8,20.]:
            i=np.argmin(abs(y-k))
            for kind,Y,di,df in [('node',y[i],d[i],a[-1,6+i]),('fixed',k,CubicSpline(y,d)(k),CubicSpline(y,a[-1,6:])(k))]:
                F=lambda z:expit(-Y/z)
                val=F(1)*(1+di)
                inst=val/F(e)-1
                final=F(1)*(1+df)/F(eF)-1
                common=val/F(eF)-1
                profile.append(dict(mode=mode,target_MeV=t,T_MeV=time,y_choice=kind,y_target=k,y=Y,
                    d=di,dT=F(e)/F(1)-1,dg=inst,dg_final=final,ratio=inst/final,
                    dg_at_final_temperature=common,common_ratio=common/final))
csv_out('heating',rows)
csv_out('profile',profile)
csv_out('fits',fit)
print("N_eff",neff,"N_peak_T_MeV",T[a[:,5].argmax()],"max_abs_drho_0.05_to_2",worst)
print("FD_test_residuals",thermal,"final_node_root_bracket",y[28:30],dgF[28:30])
print("d_root_final",zero(a[-1,6:]),"dg_root_final",zero(dgF))
for r in rows:
    if r["mode"]=='cubic' and r['target_MeV'] in [.8,.2,T[-1]]:
        print({k:nice(r[k]) for k in ["T_MeV","zero_cubic","gain_e","gain_gamma","dn","dM4"]})
for s in profile:
    if s['mode']=='cubic' and s['target_MeV']==.8 and s['y_target'] in [5.,8.]:
        print({k:nice(s[k]) for k in ['y','dg','dg_final','ratio','dg_at_final_temperature']})
print(*fit[-3:],sep='\n')

# Compact crosswalk to the supplied opinion. Read the last displayed digit as
# a rounding check only, not an experimental or a theoretical error estimate.
from decimal import Decimal
comparisons=[]
def claim(line,field,t,ref,actual,alternative=None):
    exact=Decimal(ref)
    eps=.5*float(Decimal(1).scaleb(exact.as_tuple().exponent))
    diff=actual-float(exact)
    comparisons.append(dict(line=line,item=field,T_MeV=t,quoted=ref,matched=actual,
        alt_interpolated=alternative if alternative is not None else '',
        diff=diff,abs_diff=abs(diff),rel_diff=diff/float(exact) if exact else '',
        rounding_tol=eps,within_rounding=int(abs(diff)<=eps)))
for fld,val,ref in [('z_e',eF,'1.001749'),('z_mu',mF,'1.001318'),('z_tau',tF,'1.001302'),
                    ('z_gamma',gF,'1.397965'),('Neff',neff,'3.043977')]:
    claim(68,fld,T[-1],ref,val)
def tval(line,t,fld,v):
    b=[r[fld] for r in rows if r['target_MeV']==t]
    claim(line,fld,t,v,*b)
def yval(line,t,k,fld,v):
    b=[r[fld] for r in profile if r['target_MeV']==t and r['y_target']==k
       and (r['mode'],r['y_choice']) in [('nearest','node'),('cubic','fixed')]]
    claim(line,f'{fld} y={k}',t,v,*b)
yval(76,T[-1],20.,'d','0.145')
for li,t,ve,vem,vg in [(90,4.,'0.10',None,None),(91,2.6,None,'0.10',None),(92,1.18,'0.50',None,'0.01'),
                        (93,.8,'0.65','0.47','0.02'),(94,.76,None,'0.50',None),(95,.34,'0.90',None,'0.07'),
                        (96,.2,'0.975','0.95','0.31'),(97,.16,'0.99',None,'0.40'),(98,.1,'1.00','1.00','0.78')]:
    for fld,v in [('gain_e',ve),('gain_em',vem),('gain_gamma',vg)]:
        if v is not None: tval(li,t,fld,v)
claim(100,'T_MeV_at_max_N','', '2',T[a[:,5].argmax()])
tval(102,.14,'gain_em','0.99')
for li,k,v in [(110,.53,'-8.2e-4'),(111,2.42,'-2.08e-3'),(113,8.,'7.1e-3'),(114,11.8,'2.3e-2')]:
    yval(li,T[-1],k,'dg',v)
claim(112,'y_zero_final',T[-1],'4.65',zero(dgF),linear(dgF))
for li,t,v2,v5,v8 in [(122,2.,'0.17','8','0.13'),(123,.8,'0.56','17','0.47'),(124,.3,'0.88','11','0.84'),
                     (125,.2,'0.96','7','0.93'),(126,.1,'1.00','1.4','1.00')]:
    for k,v in [(2.,v2),(5.,v5),(8.,v8)]: yval(li,t,k,'ratio',v)
for li,t,v in [(148,2.,'-1.5e-4'),(149,.8,'-5.0e-4'),(150,.2,'-9.1e-4'),(151,.05,'-9.6e-4')]:
    tval(li,t,'dn',v)
for fld,v in [('xi','-1.06e-3'),('nevo_rho_vs_model','1.0e-3'),('dg_y24185','-1.1e-3'),('dg_y80128','8.2e-3')]:
    claim(153,fld,T[-1],v,fit[-2][fld])
for fld,v in [('dg','1.9e-4'),('dg_final','1.2e-5'),('dg_at_final_temperature','-2.8e-3')]:
    yval(167,.8,5.,fld,v)
for li,k,v in [(173,1.1,'0.96'),(174,2.42,'1.18'),(176,8.,'-0.21'),(177,11.8,'0.07')]:
    yval(li,.8,k,'common_ratio',v)
csv_out('claims',comparisons)
