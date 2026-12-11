"""Pole widths from the Floquet monodromy and independent factored residues."""
from pathlib import Path
import sys, json, subprocess, csv
import numpy as np
from scipy.integrate import simpson

BASE=Path(__file__).resolve().parent
SRC=BASE/'src/mechanics'
OUT=BASE/'results'
subprocess.run([sys.executable,'build_tangent.py'],cwd=SRC,check=True)
for name in ['engine/dynamics','flow','harmonic']:
    subprocess.run(['g++','-O3','-shared','-fPIC','-std=c++17',name+'.cpp','-o',name+'.so'],cwd=SRC,check=True)
sys.path.insert(0,str(SRC))
from model import Model,orbit,scale
from exact import exact
seed=json.loads((SRC/'orbit.json').read_text())
previous=json.loads((SRC/'summary.json').read_text())
r0=previous['roots'][-1]['R_mm']
f0=previous['roots'][-1]['f_Hz']
geometry=np.genfromtxt(SRC/'geometry.csv',names=True,delimiter=',')
def table(name,rows):
    with (OUT/name).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,rows[0]);writer.writeheader();writer.writerows(rows)

def two_poles(mod):
    offsets=np.angle(mod.mu)/(2*np.pi*mod.T)
    ids=sorted(np.flatnonzero((offsets<-.016)&(offsets>-.04)),key=lambda j:offsets[j])
    assert len(ids)==2
    poles=[]
    for j in ids:
        mu=mod.mu[j]
        width=-np.log(abs(mu))/(2*np.pi*mod.T)
        fp=5/mod.T+offsets[j]+1j*width
        phase=np.exp(2j*np.pi*fp*mod.t)
        b=mod.M@simpson(mod.b[:,:,0]*phase[:,None],x=mod.t,axis=0)
        obs=simpson((mod.phi[:,[4,5],:]@mod.v[:,j])/phase[:,None],x=mod.t,axis=0)/mod.T
        exc=mod.iv[j]@b
        residue=obs*exc*scale[[4,5]]*1e9/(2j*np.pi*mod.T*mu)
        poles.append((fp,residue))
    return poles

poles_data=[];fits=[];spectrum=[]
for dr in (-.8,-.4,-.2,-.1,0,.1,.2,.4,.8):
    freq=f0 if dr==0 else geometry['dip_Hz'][np.argmin(abs(geometry['dR_mm']-dr))]
    q,T=orbit((r0+dr)/1000,(np.array(seed['state_at_A_turn']),seed['period_s']))
    for grid in ([3072,30720] if dr==0 else [3072]):
        mod=Model(r0+dr,q,T,grid)
        poles=two_poles(mod)
        h=exact(mod,freq,grid)[0][[4,5]]*1e9
        pieces=np.array([res/(freq-fp) for fp,res in poles])
        rem=h-pieces.sum(axis=0)
        for ix,(fp,res) in enumerate(poles):
            ch=pieces[ix,0]
            poles_data.append(dict(dR_mm=dr,grid=grid,mode=ix+1,f_Hz=fp.real,HWHM_Hz=fp.imag,
                tau_s=1/(2*np.pi*fp.imag),Q=fp.real/(2*fp.imag),res_B_re=res[0].real,res_B_im=res[0].imag,
                res_C_re=res[1].real,res_C_im=res[1].imag,B_term_re=ch.real,B_term_im=ch.imag,
                probe_f_Hz=freq,B_abs=abs(h[0]),C_abs=abs(h[1]),B_background_re=rem[0].real,B_background_im=rem[0].imag))
        if grid>3072:continue
        # Fit the analytic remainder only, in a band excluding the neutral harmonic.
        # Widths and both residues have been obtained without fitting the spectrum.
        fs=freq+np.linspace(-.009,.009,37)
        vals=np.array([mod.driven(f)[0][4]*1e9 for f in fs])
        sing=sum(res[0]/(fs-fp) for fp,res in poles)
        train=np.arange(len(fs))%3!=1
        x=(fs-freq)/.009
        coef=np.polynomial.polynomial.polyfit(x[train],(vals-sing)[train],3)
        pred=sing+np.polynomial.polynomial.polyval(x,coef)
        err=np.linalg.norm((vals-pred)[~train])/np.linalg.norm(vals[~train])
        fits.append(dict(dR_mm=dr,relative_heldout_error=err,n_train=sum(train),n_test=sum(~train),background_degree=3))
        for i,f in enumerate(fs):
            spectrum.append(dict(dR_mm=dr,f_Hz=f,training=int(train[i]),B_re=vals[i].real,B_im=vals[i].imag,
                                 pred_re=pred[i].real,pred_im=pred[i].imag))
table('poles.csv',poles_data);table('fits.csv',fits);table('spectrum.csv',spectrum)
