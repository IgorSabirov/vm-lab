"""Thermal-only cross-check of the published R131 history. No nuclear integration.
Independent variable s=ln(t/t0); state x=ln(T0/Tg), u=ln(a Tg/T0), v=ln(a Tnu/T0).
"""
import argparse, csv, math
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import ctypes as ct, tempfile, subprocess
import numpy as np
from scipy.integrate import DOP853

from scipy.interpolate import CubicSpline

HERE=Path(__file__).resolve().parent
pi=math.pi
g=pi*pi/15
denom=(7/8)*(4/11)**(4/3)
levels=[.002,.001,.0005]
pairs=[('QD','M'),('QD','H'),('QD','H_equal'),('MH','VQMH'),('MH','VQMH_dose'),('MH','VQMH_neff'),('M','VQM_neff')]
branches=['null','QD','M','H','H_equal','MH','VQMH','VQMH_dose','VQMH_neff','VQM_neff']
def read(p):
    with p.open()as fp:return list(csv.DictReader(fp))
def dump(path,rows):
    with path.open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def inputs(base):
    data=base/'ref/echo/base/data';res=base/'ref/results'
    with np.load(data/'thermal.npz')as ff:
        T0,T1,H0=[float(ff[k]) for k in ['T0','T1','norm']]
        spline=CubicSpline(ff['x'],ff['coeff'])
    birth=min(float(z['recordable_P'])for z in read(data/'markers.csv') if z['loss']=='1')
    routes=defaultdict(lambda:defaultdict(Fraction))
    for z in read(res/'match_route.csv'):
        if z['word']=='A' and z['sign']=='1' and z['accepted']=='1':
            routes[int(z['mask'])][float(z['periods'])]+=Fraction(z['units'])/4608
    zrun=[a for a in read(res/'match_runs.csv')if (a['word'],a['sign'],a['table'],a['q'],a['lam'])==('A','1','L','3200','1.0')]
    off=next(a for a in read(base/'results'/'donor.csv')if (a['word'],a['sign'],a['q'],a['sector'],a['mode'])==('A','1','3200','off','neff'))
    runs={}
    for b in branches:
        nm,_,op=b.partition('_');op={'equal':'common','':'raw'}.get(op,op)
        if nm=='VQM':m,F,ne,Th,Tl=15,float(off['F']),float(off['Neff']),None,None
        elif nm=='null':m,F,ne,Th,Tl=0,0.,float(next(a for a in read(base/'results/roots.csv')if a['q']=='3200'and a['period']=='1.0'and a['mask']=='QD')['at0']),None,None
        else:
            z=next(a for a in zrun if a['label']==nm and a['mode']==op)
            m,F,ne,Th,Tl=int(z['mask']),float(z['F']),float(z['Neff']),float(z['Tmax_keV']),float(z['Tmin_keV'])
            assert sum(routes[m].values())*4608==Fraction(z['units_at_F1'])
        bh=bool(m&8 and nm!='VQM')
        law={t:float(r)*F for t,r in routes[m].items()if F}
        if bh:law.setdefault(birth,0.)
        runs[b]=bh,F,sorted(law.items()),ne,Th,Tl
    return T0,T1,H0,spline,runs
def solve(base,b,i,lib,raw):
    T0,T1,H0,cf,inputs0=raw
    bh,F,times,orig,hot,cold=inputs0[b]
    t0=(1.5/T0)**2/math.sqrt(10.75);end=math.log(T0/T1)
    ds=levels[i]
    keV=[8000,5000,3000,2000,1600,1400,1200,1000,900,800,700,600,500,400,300,200,162,122,110,100,90,80,76.15,70,64,60,55,50,46,35,20,10,1000*T1]
    grids=np.array([math.log(1000*T0/k)for k in keV]);grids[-1]=end
    samp=np.zeros((len(keV),3));o=np.zeros(8)
    age=np.array([t for t,r in times]);w=np.array([r for t,r in times])
    ret=lib.run(t0,T0,H0,end,ds,np.ascontiguousarray(cf.c),np.ascontiguousarray(DOP853.A),np.ascontiguousarray(DOP853.B),np.ascontiguousarray(DOP853.C),int(bh),len(times),age,w,len(keV),grids,o,samp)
    assert ret==0,(b,i,ret)
    xs,us,err,th,tc,rd,nfev,it=o
    tfin,u,v=samp[-1];z=v-u
    Nu=3*(7/8)*math.exp(4*z)/denom
    Nd=rd/denom
    key=dict(level=i,branch=b)
    meta=dict(**key,F=F,max_ds=ds,nfev=int(nfev),iterations=int(it),birth_residual=err,
             T_start_H_keV=1000*T0*math.exp(-xs)if bh else '',T_hot=th if th else '',T_cold=tc if tc else '',
             err_hot=th-hot if hot else '',err_cold=tc-cold if cold else '',
             final_t=tfin,ln_aT_gamma=u,ln_aT_nu=v,ln_Tnu_Tgamma=z,Tnu_Tgamma=math.exp(z),
             Neff_nu=Nu,Neff_sector=Nd,Neff=Nu+Nd,original_Neff=orig,err_Neff=Nu+Nd-orig)
    samples=[]
    for kt,(time,u0,v0) in zip(keV,samp):
        samples.append(dict(**key,keV=kt,t=time,ln_aT_gamma=u0,ln_aT_nu=v0,ln_Tnu_Tgamma=v0-u0,ln_eta_over_final=3*(u-u0)))
    return meta,samples
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,default=HERE.parent/'rates');parser.add_argument('--out',type=Path,default=HERE)
    opts=parser.parse_args();opts.out.mkdir(exist_ok=True,parents=True)
    raw=inputs(opts.source);meta=[];temps=[]
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'background.so'
        subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',str(HERE/'background.cpp'),'-o',str(binary)],check=True)
        lib=ct.CDLL(str(binary));arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        lib.run.argtypes=[ct.c_double]*5+[arr]*4+[ct.c_int]*2+[arr]*2+[ct.c_int]+[arr]*3;lib.run.restype=ct.c_int
        for i in range(3):
            for b in branches:
                a,rows=solve(opts.source,b,i,lib,raw)
                meta.append(a);temps.extend(rows)
    index={(r['level'],r['branch']):r for r in meta}
    points={(r['level'],r['branch'],r['keV']):r for r in temps}
    contrasts=[];side=[]
    for i in range(3):
        for src,dst in pairs+[('null',b)for b in branches if b!='null']:
            A=index[i,src];B=index[i,dst]
            key=dict(level=i,src=src,dst=dst)
            dzlist=[]
            for point in (r for r in temps if (r['level'],r['branch'])==(i,src)):
                other=points[i,dst,point['keV']];dz=other['ln_Tnu_Tgamma']-point['ln_Tnu_Tgamma']
                dzlist.append((abs(dz),dz,point['keV']))
                side.append(dict(**key,keV=point['keV'],dt=other['t']-point['t'],dz=dz,
                    dln_aT_nu=other['ln_aT_nu']-point['ln_aT_nu'],dln_aT_gamma=other['ln_aT_gamma']-point['ln_aT_gamma'],
                    delta_rho_nu_over_rho=math.expm1(4*dz),delta_eta_over_eta=math.expm1(other['ln_eta_over_final']-point['ln_eta_over_final'])))
            absdz,dz,at=max(dzlist)
            contrasts.append(dict(**key,dNeff=B['Neff']-A['Neff'],dNeff_nu=B['Neff_nu']-A['Neff_nu'],dNeff_sector=B['Neff_sector']-A['Neff_sector'],
                         signed_dz_max_sample=dz,keV_at_max_sample=at,dz_end=B['ln_Tnu_Tgamma']-A['ln_Tnu_Tgamma']))
    for name,rows in [('thermal_final',meta),('thermal_history',temps),('thermal_pairs',contrasts),('thermal_points',side)]:dump(opts.out/(name+'.csv'),rows)
    good=[r for r in meta if r['level']==2]
    print('max final |Neff - archive|',max(abs(r['err_Neff']) for r in good),'max hot/cold keV error',max(abs(r[k]) for r in good for k in ['err_hot','err_cold'] if r[k]!=''))
    assert max(abs(r['err_Neff'])for r in good)<1e-7
    assert max(abs(r[k]) for r in good for k in ['err_hot','err_cold']if r[k]!='')<1.e-4
if __name__=='__main__':main()
