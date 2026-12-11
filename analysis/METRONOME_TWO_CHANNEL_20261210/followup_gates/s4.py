from pathlib import Path
import sys,json,csv,subprocess
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.linalg import eigvalsh
base=Path(__file__).resolve().parent;src=base/'src/mechanics';out=base/'results'
subprocess.run([sys.executable,'build_tangent.py'],cwd=src,check=True)
for name in ('engine/dynamics','flow','harmonic'):
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',name+'.cpp','-o',name+'.so'],cwd=src,check=True)
sys.path.insert(0,str(src))
from model import Model,orbit,scale
from exact import exact
root=json.loads((src/'summary.json').read_text())['roots'][-1]
R=root['R_mm'];f=root['f_Hz'];omega=2*np.pi*f
seed=json.loads((src/'orbit.json').read_text())
q,T=orbit(R/1000,(np.array(seed['state_at_A_turn']),seed['period_s']))
masses=.12+3*(.13+.019+.0086);c=masses*.047
damping=np.array([c,c,c*.41,2.4e-6,2.4e-6,2.4e-6])
cols=['susp_x','susp_y','susp_yaw','clock_A','clock_B','clock_C']
def write(name,data):
    with (out/name).open('w',newline='') as fh:
        w=csv.DictWriter(fh,data[0]);w.writeheader();w.writerows(data)
coherent=[];grams=[];mixes=[];scan=[]
poles=np.genfromtxt(base/'src/poles.csv',delimiter=',',names=True)
for grid in (3072,30720):
    m=Model(R,q,T,grid);h,u,_,_=exact(m,f,grid)
    rot=np.exp(1j*omega*m.t);forcing=m.b[:,:,0]*rot[:,None]
    inc=cumulative_simpson(forcing.real,x=m.t,axis=0,initial=0)+1j*cumulative_simpson(forcing.imag,x=m.t,axis=0,initial=0)
    vpath=np.einsum('nij,nj->ni',m.phi[:,6:,:],u+inc)*scale[6:]
    losses=.5*damping*simpson(abs(vpath)**2,x=m.t,axis=0)/T
    harmonic_loss=.5*damping*abs(1j*omega*h)**2
    pin=.5e-6*(1j*omega*h[3]).real
    coherent.append(dict(grid=grid,T=T,probe_W=pin,**dict(zip(cols,losses)),
                     **dict(zip([s+'_carrier' for s in cols],harmonic_loss)),B_abs=abs(h[4])*1e9,C_abs=abs(h[5])*1e9,
                     B_re=h[4].real*1e9,B_im=h[4].imag*1e9,C_re=h[5].real*1e9,C_im=h[5].imag*1e9))
    offsets=np.angle(m.mu)/(2*np.pi*T)
    ix=sorted(np.flatnonzero((offsets<-.016)&(offsets>-.04)),key=lambda i:offsets[i])
    vel=(m.phi[:,6:,:]@m.v[:,ix])*scale[None,6:,None]
    def gram(v,weights):
        return simpson(np.einsum('tij,i,tik->tjk',v.conj(),weights,v),x=m.t,axis=0)/T
    gs=gram(vel[:,:3],damping[:3]);gt=gs+gram(vel[:,3:],damping[3:])
    bounds=eigvalsh(gs,gt)
    grams.append(dict(grid=grid,min_fraction=bounds[0],max_fraction=bounds[1],
                      first_fraction=(gs[0,0]/gt[0,0]).real,second_fraction=(gs[1,1]/gt[1,1]).real))
    s=poles[(poles['grid']==grid)&(poles['dR_mm']==0)]
    residue=np.array([s['res_B_re']+1j*s['res_B_im'],s['res_C_re']+1j*s['res_C_im']])
    U,S,Vh=np.linalg.svd(residue)
    # Detectors use y=a*B+b*C, with complex coefficients (no implicit conjugation).
    driven=h[[4,5]]*1e9
    for label,coeff in [('null_driven',np.array([driven[1],-driven[0]])),('null_mode_1',np.array([residue[1,0],-residue[0,0]])),
              ('null_mode_2',np.array([residue[1,1],-residue[0,1]])),('best_both',U[:,-1].conj())]:
        coeff/=np.linalg.norm(coeff)
        mixes.append(dict(grid=grid,detector=label,a_re=coeff[0].real,a_im=coeff[0].imag,b_re=coeff[1].real,b_im=coeff[1].imag,
            driven=abs(coeff@driven),mode1=abs(coeff@residue[:,0]),mode2=abs(coeff@residue[:,1]),sigma_max=S[0],sigma_min=S[1],det_abs=abs(np.linalg.det(residue))))
    if grid==30720:
        for deg in range(91):
            for rel in range(0,360,2):
                angle=np.deg2rad(deg);co=np.array([np.cos(angle),np.sin(angle)*np.exp(1j*np.deg2rad(rel))])
                scan.append(dict(angle_deg=deg,relative_phase_deg=rel,drive=abs(co@driven),pole1=abs(co@residue[:,0]),pole2=abs(co@residue[:,1]),both_norm=np.linalg.norm(co@residue)))
        np.savez(out/'prepared_orbit.npz',q=q,T=T,R=R,f=f,variation=u*scale)
write('coherent_power.csv',coherent);write('suspension_modes.csv',grams);write('port_mixes.csv',mixes);write('port_scan.csv',scan)
