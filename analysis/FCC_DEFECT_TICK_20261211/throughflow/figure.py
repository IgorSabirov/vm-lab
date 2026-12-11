import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import butter,sosfiltfilt,hilbert
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlelocation':'left'})
fig,ax=plt.subplots(2,2,figsize=(10.4,7),layout='constrained')
C=['#126c82','#ba6535']
cur=pd.read_csv('data/current_blocks.csv'); kick=pd.read_csv('data/paired_traces.csv.gz'); spec=pd.read_csv('data/thermal_spectrum.csv')
for j,(m,name) in enumerate([(.25,'лёгкий дефект'),(1.,'чистая решётка')]):
    cc=cur[(cur.bath=='fixed')&(cur.dt==.05)&(cur.mass==m)]
    means=cc.groupby('seed')[['J_z7','J_z15','J_z23']].mean().to_numpy()
    ax[0,0].plot(np.arange(3)+(j-.5)*.035,means.mean(axis=0),color=C[j],label=name,marker=['o','s'][j],ms=5)
    ax[0,0].vlines(np.arange(3)+(j-.5)*.035,means.min(axis=0),means.max(axis=0),color=C[j],lw=2)
    da=kick[(kick.mass==m)&(kick.bath=='fixed')];t=da.t_after.to_numpy();v=da.delta_vy_per_impulse.to_numpy()
    phase=t>=0;t=t[phase];v=v[phase];span=32
    avg=np.sqrt(np.convolve(v*v,np.ones(span)/span,'valid'))
    ax[0,1].semilogy(t[span//2:span//2+len(avg)],avg,color=C[j],label=name,linewidth=1.1)
    s=spec[(spec.mass==m)&(spec.omega>3.48)]
    ax[1,0].semilogy(s.omega,s.psd_cold_at_defect,color=C[j],linewidth=2)
ax[0,0].axhline(.04,color='.35',ls='--',lw=1);ax[0,0].set(xticks=[0,1,2],xticklabels=['7 → 8','15 → 16','23 → 24'],ylim=(.0378,.041),xlabel='Граница между слоями (номер)',ylabel='Ток на узел грани',title='Проверка тока в трёх сечениях')
ax[0,0].legend(frameon=False,fontsize=9,loc='lower left')
ax[0,1].set(xlim=(0,480),ylim=(1e-4,4),xlabel='Время после импульса',ylabel='Среднеквадратичная разность скоростей',title='Две траектории при одинаковом шуме')
ax[1,0].axvline(3.645691628,color='.4',ls=':',lw=1)
ax[1,0].set(xlabel='Угловая частота ω',ylabel='Спектральная плотность скорости',title='Пассивные тепловые контакты',xlim=(3.48,3.82))
# Show that the stationary envelope is not maintained on a thin orbit.
d=pd.read_csv('data/fixed_m0.25_s104_I0_dt0.05.csv')
filt=butter(3,np.array([3.3,4])/(2*np.pi),fs=4,btype='bandpass',output='sos')
t=d.t.to_numpy(); amp=abs(hilbert(sosfiltfilt(filt,d.vy.to_numpy())))**2
sel=(t>=500)&(t<=1400)
ax[1,1].plot(t[sel],amp[sel]/np.mean(amp[(t>400)&(t<1470)]),color=C[0],lw=1.3)
ax[1,1].set(xlabel='Время при постоянном токе',ylabel='Интенсивность / средняя',title='Огибающая дефекта без толчка')
for a in ax.flat:a.grid(axis='y',alpha=.18)
fig.savefig('fcc_throughflow.png',dpi=160)
