"""Plot the conditional clock and the localized passive mode."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.titlelocation':'left'})
fig,axs=plt.subplots(2,2,figsize=(11.1,7.5),layout='constrained')
cols=['#285589','#a65b18','#137765']
info=[(1.,'обычный узел'),(1+.1576/.12,'тяжёлый дефект'),(.25,'лёгкий дефект')]
summary=pd.read_csv('data/summary.csv')
noise=pd.read_csv('data/white_pump_spectrum.csv')
for (m,label),col in zip(info,cols):
    f=pd.read_csv(f'data/main_m{m:.6f}.csv.gz')
    r=summary[(summary.label=='main')&np.isclose(summary.mass,m)].iloc[0]
    t=f.time.to_numpy(); v=f.vx.to_numpy()+1j*f.vy.to_numpy()
    phase=np.unwrap(np.angle(v));omega=abs(np.gradient(phase,t))
    delta=np.maximum(abs(omega/r.omega_before-1),abs(abs(v)/r.measured_speed-1))
    s=(t>=700)&(t<=805)
    # Upper envelope by short sequential bins for a legible comparison after the pulse.
    tt=(t[s]-700)[:1050].reshape(-1,5);ve=delta[s][:1050].reshape(-1,5)
    axs[0,1].semilogy(tt.mean(axis=1),np.maximum(ve.max(axis=1),1e-7)*100,color=col,label=label)
    ps=noise[np.isclose(noise.mass,m)]
    axs[1,0].semilogy(ps.omega,ps.two_sided_velocity_psd_per_component,color=col,label=label)
    ll=pd.read_csv(f'data/lossless_long_m{m:.6f}_I0.20_K1350.csv.gz')
    speed=np.hypot(ll.vx,ll.vy).to_numpy()[:14000].reshape(-1,200)
    tl=ll.time.to_numpy()[:14000].reshape(-1,200)
    axs[0,0].plot(tl.mean(axis=1),np.sqrt((speed**2).mean(axis=1)),color=col,label=label)
    for i,key in enumerate(['main','power4']):
        rec=summary[(summary.label==key)&np.isclose(summary.mass,m)].iloc[0]
        axs[1,1].scatter(rec.omega_before,rec.measured_speed,marker=('o','^')[i],color=col,s=52)
    q=summary[(summary.label.isin(['main','power4']))&np.isclose(summary.mass,m)]
    axs[1,1].plot(q.omega_before,q.measured_speed,color=col,lw=1,alpha=.7)
axs[0,0].set(title='Исходная опора без потерь',xlabel='Время в единицах √(m/κ)',ylabel='Среднеквадратичная скорость узла')
axs[0,0].set_yscale('log');axs[0,0].axvline(700,color='.5',ls=':',lw=1)
axs[0,0].legend(frameon=False,fontsize=9,loc='upper left')
axs[0,1].set(title='Возврат после толчка при потерях',xlabel='Время после толчка в единицах √(m/κ)',ylabel='Отклонение скорости и частоты, %',ylim=(.003,500))
axs[0,1].axhline(1,color='.35',ls='--',lw=1)
axs[1,0].set(title='Шумовая накачка без обратной связи',xlabel='Угловая частота ω',ylabel='Спектральная плотность скорости',ylim=(1e-5,4),xlim=(0,5))
axs[1,0].axvline(np.sqrt(8),color='.4',ls=':',lw=1)
axs[1,0].annotate('верх полосы',(np.sqrt(8),2.5),xytext=(4,0),textcoords='offset points',fontsize=8)
axs[1,1].set(title='Постоянная мощность и частота хода',xlabel='Угловая частота ω',ylabel='Установившийся модуль скорости',xlim=(.45,4.1),ylim=(0,1.15))
axs[1,1].scatter([],[],c='0.3',marker='o',label='P = 0,01')
axs[1,1].scatter([],[],c='0.3',marker='^',label='P = 0,04')
axs[1,1].legend(frameon=False)
for ax in axs.flat:ax.grid(axis='y',alpha=.18,which='major')
fig.savefig('fcc_defect_tick.png',dpi=170)
