"""Recompute the signed susceptibility as a function of endpoint time."""
import csv
import numpy as np
from matplotlib import pyplot as plt
from closed_future import (Clocks, marker_state, phase_pair_seed, triad_seed, window, response, save)
from matplotlib.ticker import MaxNLocator

m=Clocks(levels=5)
numbers=np.indices((2,2,m.levels)).reshape(3,-1)
charge=numbers.sum(axis=0)
rho=marker_state(m,charge,np.kron(phase_pair_seed(2),np.eye(m.levels)),'internal_marker')
effect=window(triad_seed(numbers,768),charge,np.pi/4)
times=[float(r['g_t']) for r in csv.DictReader(open('signed_returns.csv')) if r['angle_deg']=='-30' and r['match'] in ('1','2')]
fig,ax=plt.subplots(2,2,figsize=(10,6.2),sharex=True)
grid=np.linspace(3.5,8,451)
rows=[]
for j,t in enumerate(times):
    baseline=response(m,rho,t,np.eye(len(charge)),4.)[0]
    values=[response(m,rho,t,effect,T) for T in grid]
    chi,p,vis,_=zip(*values)
    for T,x,y,v in zip(grid,chi,p,vis):
        rows.append(dict(gt_kick=t,gT=T,chi_future=x,chi_free=baseline,pass_probability=y,conditional_first_harmonic=v))
    ax[0,j].axhline(baseline,ls='--',c='#7f283e',label='Без условия')
    ax[0,j].plot(grid,chi,c='#195b82',lw=1.6,label='С условием')
    ax[0,j].set_title(f'Импульс при gt = {t:.4f}')
    ax[1,j].plot(grid,p,c='#285c49',label='Вероятность отбора')
    ax[1,j].plot(grid,vis,c='#805326',ls=':',label='Модуль первой гармоники B¹')
    ax[0,j].set_ylabel('Фазовый отклик B, рад/рад')
    ax[1,j].set_xlabel('Момент проверки, gT')
    for axis in ax[:,j]:
        axis.axhline(0,c='#888',lw=.6)
        axis.grid(alpha=.2)
        axis.xaxis.set_major_locator(MaxNLocator(6))
    ax[0,j].legend(fontsize=8,loc='best')
ax[1,0].legend(fontsize=8,loc='best')
fig.suptitle('Одинаковое фазовое окно ±45° в разные моменты будущего',fontsize=14)
fig.text(.1,.015,'¹ Условная первая гармоника разделена на силу слабого считывания. При малом модуле её фаза чувствительна к толчку.',fontsize=8)
fig.tight_layout(rect=(0,.04,1,.95))
fig.savefig('future_phase.png',dpi=180)
save('terminal_time_scan.csv',rows)
