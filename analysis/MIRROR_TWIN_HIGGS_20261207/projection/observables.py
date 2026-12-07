"""Preserve native inputs for the reported diagnostics and independently reread them."""
import argparse
import io
import json
from pathlib import Path
import re
import zipfile

import numpy as np
from slip_runs import digest

SPECIES=('g','b','cdm','ur','idr','idm_dr')
RAD=('g','ur','idr')
MODES=(.0674,.1348)
KS=(.01,.05,.1,.2,.5,1.)
ELLS=(30,200,800,1500,2000,2500)


def named(path):
    header=''
    with path.open() as stream:
        for line in stream:
            if not line.startswith('#'):
                break
            if '1:' in line:
                header=line
    labels={label:int(i)-1 for i,label in re.findall(r'(\d+):([^\s]+)',header)}
    if not labels:
        raise ValueError(f'No column names in {path}')
    return labels,np.loadtxt(path)


def pack(root,dest,perturbations):
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as out:
        for case in sorted(root.iterdir()):
            if not case.is_dir(): continue
            native=case/'output'
            data={}
            def add(name,value): out.writestr(f'{case.name}/{name}',value)
            for name in ('probe.ini','run.json','run.log'):
                add(name,(case/name).read_bytes())
            hashed={p.name:digest(p) for p in native.iterdir() if p.is_file()}
            add('hashes.json',json.dumps(hashed,sort_keys=True))
            for suffix in ('pk','cl'):
                path,=native.glob(f'*{suffix}.dat')
                arr=np.loadtxt(path)
                data[suffix]=arr if suffix=='pk' else arr[np.isin(arr[:,0],ELLS)]
            b,bg=named(next(native.glob('*background.dat')))
            a=1/(1+bg[:,b['z']])
            assert np.all(np.diff(a)>0) and np.isclose(a[-1],1.)
            data['H_early']=np.exp(np.interp(np.log(1/(1+np.array([1e7,1e6,1e5,1e4,1e3,10,0]))),np.log(a),np.log(bg[:,b['H']])))
            for s in (*SPECIES,'lambda','ncdm[0]'):
                key='(.)rho_'+s
                if key in b: data['rho0_'+s]=bg[-1,b[key]]
            if '(.)rho_ncdm[0]' in b:
                # Read true energy density, including rest mass, at high z.
                high=1/(1+1e7)
                for s in ('ncdm[0]','g','ur'):
                    data['early_'+s]=np.exp(np.interp(np.log(high),np.log(a),np.log(bg[:,b['(.)rho_'+s]])))
            if not perturbations:
                therm,=native.glob('*thermodynamics.dat')
                with therm.open() as stream:
                    header=next(line for line in stream if '1:z' in line)
                assert re.search(r'14:g_twin',header), header
                curve=np.loadtxt(therm,usecols=(0,13))
                peak=np.argmax(curve[:,1])
                data['visibility_peak']=curve[peak]
                assert np.isfinite(curve).all() and (curve[:,1]>=0).all()
            if perturbations:
                for i,k in enumerate(MODES):
                    path,=native.glob(f'*perturbations_k{i}_s.dat')
                    with path.open() as stream:
                        assert abs(float(stream.readline().split(' = ')[1].split()[0])-k)<1e-12
                    cols,x=named(path)
                    z=1/x[:,cols['a']]-1
                    keep=(z>=1e4)&(z<=3e4)
                    assert np.count_nonzero(keep)>20
                    fields=['a','phi','psi']+['delta_'+s for s in SPECIES]+['theta_'+s for s in SPECIES]+['shear_'+s for s in RAD]
                    if 'shear_idr' not in cols and 'idr_nature = fluid' in (case/'probe.ini').read_text():
                        # An ideal radiation fluid carries zero anisotropic stress.
                        cols['shear_idr']=x.shape[1];x=np.column_stack((x,np.zeros(len(x))))
                    data[f'mode{i}']=x[keep][:,[cols[key] for key in fields]]
            buf=io.BytesIO();np.savez(buf,**data);add('sample.npz',buf.getvalue())


def sampled(case,k):
    pk=case['pk'];assert np.all(np.diff(pk[:,0])>0) and pk[0,0]<min(k)<=max(k)<pk[-1,0]
    return np.exp(np.interp(np.log(k),np.log(pk[:,0]),np.log(pk[:,1])))


def relat(x,y): return (100*(x/y-1)).tolist()


def constraints(data,i):
    a,phi,psi,*fields=data[f'mode{i}'].T
    k=MODES[i]
    densities={s:float(data['rho0_'+s])*a**(-4 if s in RAD else -3) for s in SPECIES}
    # CLASS stores 8*pi*G*rho/3 in inverse Mpc squared.
    Hc=a*np.sqrt(sum(densities.values())+data['rho0_lambda'])
    dr=sum(densities[s]*fields[j] for j,s in enumerate(SPECIES))
    momentum=sum(densities[s]*(4/3 if s in RAD else 1)*fields[6+j] for j,s in enumerate(SPECIES))
    shear=sum(densities[s]*4/3*fields[12+j] for j,s in enumerate(RAD))
    potential=-1.5*a*a*(dr+3*Hc*momentum/k**2)
    anisotropy=4.5*a*a*shear
    def err(left,right): return float(np.max(np.abs(left-right))/np.max(np.abs(left)))
    lock=(1/a-1)>=12000
    w=fields[10]-fields[11]
    return dict(n=len(a),poisson=err(k*k*phi,potential),anisotropic_stress=err(k*k*(phi-psi),anisotropy),
                max_abs_W_locked_epoch_per_Mpc=float(np.max(np.abs(w[lock]))))


def read(path):
    result={};meta={}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            if name.endswith('/sample.npz'):
                case=name.split('/')[0]
                with np.load(io.BytesIO(z.read(name))) as data: result[case]=dict(data)
                meta[case]=json.loads(z.read(case+'/hashes.json'))
    return result, meta


def summary(slip, matter):
    data,meta=read(slip)
    out={'k_h_per_Mpc':KS,'ell':ELLS,'z_H':[1e7,1e6,1e5,1e4,1e3,10,0],'slip':{},'constraints':{},'matter':{}}
    for name,v in sorted(data.items()):
        out['constraints'][name]=[constraints(v,i) for i in range(2)]
        if not name.startswith('locked_'): continue
        tag=name[7:];ref='native_'+tag;p=data[ref]
        def same_file(glob):
            key,=(s for s in meta[name] if s.endswith(glob))
            return meta[name][key]==meta[ref][key]
        out['slip'][tag]=dict(pk_pct=relat(sampled(v,KS),sampled(p,KS)),TT_pct=relat(v['cl'][:,1],p['cl'][:,1]),
                              EE_pct=relat(v['cl'][:,2],p['cl'][:,2]),background_identical=same_file('background.dat'),
                              thermodynamics_identical=same_file('thermodynamics.dat'))
    data,_=read(matter);ref=data['native']
    cnu=7/8*(4/11)**(4/3)
    for name,v in sorted(data.items()):
        paired=data['native_fine'] if name.endswith('_fine') else ref
        out['matter'][name]=dict(pk_pct=relat(sampled(v,KS),sampled(paired,KS)),H_pct=relat(v['H_early'],paired['H_early']),
                                 visibility_z_and_peak=v['visibility_peak'].tolist(),
                                 omega_ncdm_today=float(v.get('rho0_ncdm[0]',0)/ref['H_early'][-1]**2*.674**2))
        if 'early_ncdm[0]' in v:
            # At z=1e7 m/T << 1. Subtract the baseline free radiation in the same photon units.
            out['matter'][name]['early_delta_N_vs_native'] = float(((v['early_ur']+v['early_ncdm[0]'])/v['early_g']
                                      -ref['rho0_ur']/ref['rho0_g'])/cnu)
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pack',nargs=2,type=Path,metavar=('SLIP_RUNS','MATTER_RUNS'))
    parser.add_argument('--slip',type=Path,default=Path('slip_samples.zip'))
    parser.add_argument('--matter',type=Path,default=Path('matter_samples.zip'))
    args=parser.parse_args()
    if args.pack:
        pack(args.pack[0],args.slip,True);pack(args.pack[1],args.matter,False)
    print(json.dumps(summary(args.slip,args.matter),indent=2))
