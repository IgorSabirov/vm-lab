import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.signal import butter,sosfiltfilt,hilbert
from series import path,cases
from pathlib import Path
def load(c):return pd.read_csv(path(*c))
rows=[]; env=[]; noise=[]; errors=[]; pair=[]; shape=butter(3,np.array([3.3,4])/(2*np.pi),fs=4,btype='bandpass',output='sos')
for c in cases:
    m,mode,seed,kick,dt=c; d=load(c);t=d.t.to_numpy();assert abs(t[-1]-1500)<1e-9
    src=1/(64**2/2)
    if kick==0:
        # Block currents report transport fluctuations on top of the exact boundary budget.
        for x in range(500,1500,100):
            sel=(t>=x)&(t<x+100);a=d.iloc[np.searchsorted(t,x)];b=d.iloc[np.searchsorted(t,x+100)]
            rows.append([m,mode,seed,dt,x,*d.loc[sel,['J_quarter','J_mid','J_threequarter']].mean(),
                         src*(b.Qhot-a.Qhot)/100,src*(a.Qcold-b.Qcold)/100,
                         *d.loc[sel,['Kcold_per_dof','Khot_per_dof']].mean()])
        if mode=='fixed':errors.append([m,seed,dt,max(abs(src*d.Qhot-.04*t)),max(abs(src*d.Qcold+.04*t))])
        u=hilbert(sosfiltfilt(shape,d.vy.to_numpy()))
        # Separately keep statistics per seed to avoid treating adjacent samples as independent.
        sel=(t>400)&(t<1470);a2=abs(u[sel])**2
        ac=np.mean(u[sel][400:]*np.conj(u[sel][:-400]))/np.mean(a2)
        noise.append([m,mode,seed,dt,np.mean(a2),np.mean(a2*a2),np.mean(a2*a2)/np.mean(a2)**2,np.quantile(a2,.1),np.quantile(a2,.9),abs(ac)])
        continue
    ref=load((m,mode,seed,0.,dt))
    # Difference between paired histories is zero before the impulse. Normalize by applied momentum.
    diff=(d.vy.to_numpy()-ref.vy.to_numpy())/kick
    assert np.max(abs(diff[t<500]))==0
    z=t-500
    if m==.25:
        mask=(z>=8)&(z<=180)
        u=z[mask];v=diff[mask]
        def residual(x):return np.exp(-x[0]*u)*(x[1]*np.cos(x[2]*u)+x[3]*np.sin(x[2]*u))-v
        fit=least_squares(residual,[.013,3.5,3.646,.04],xtol=1e-13,ftol=1e-13)
        decay,A,omega,B=fit.x;rms=np.mean(fit.fun**2)**.5
    else:decay=A=omega=B=rms=np.nan
    stats=[np.mean(diff[(z>=x)&(z<x+20)]**2)**.5 for x in (0,100,400,700)]
    pair.append([m,mode,seed,kick,dt,decay,omega,omega/(2*np.pi*decay),rms,*stats])
    if seed==104 and dt==.05 and kick==1:
        env.extend(zip(np.repeat(m,len(t)),[mode]*len(t),z,diff))
pd.DataFrame(rows,columns=['mass','bath','seed','dt','t0','J_z7','J_z15','J_z23','J_in','J_out','T_top','T_bottom']).to_csv('data/current_blocks.csv',index=False)
pd.DataFrame(pair,columns=['mass','bath','seed','impulse','dt','amplitude_decay','omega_fit','efold_cycles','fit_RMS','RMS_t0','RMS_t100','RMS_t400','RMS_t700']).to_csv('data/paired_kicks.csv',index=False)
pd.DataFrame(noise,columns=['mass','bath','seed','dt','mean_amp2','mean_amp4','g2','q10','q90','abs_complex_correlation_lag100']).to_csv('data/amplitude_stats.csv',index=False)
pd.DataFrame(errors,columns=['mass','seed','dt','max_cumulative_error_hot_per_site','max_cumulative_error_cold_per_site']).to_csv('data/budget_residuals.csv',index=False)
pd.DataFrame(env,columns=['mass','bath','t_after','delta_vy_per_impulse']).to_csv('data/paired_traces.csv.gz',index=False)
