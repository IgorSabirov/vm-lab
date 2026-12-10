from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
D=root/'data'
points=pd.read_csv(D/'phases.csv').query('hold==0')
ref=pd.read_csv(D/'refined.csv').query('hold==0 and phase<.5')
more=pd.concat([ref,ref.assign(phase=ref.phase+.5)])
curve=pd.concat([points,more,points.head(1).assign(phase=1)]).sort_values('phase').drop_duplicates('phase',keep='last')
curve['critical']=50*(curve.slip+curve.no_slip)
rail=pd.read_csv(D/'rail.csv')
ext=pd.read_csv(D/'extrema.csv').iloc[0]
fig,axs=plt.subplots(2,1,figsize=(8.4,5.3),sharex=True,gridspec_kw={'height_ratios':[1.5,1]},layout='constrained')
axs[0].plot(curve.phase,curve.critical,c='#195e65',lw=2)
axs[0].axhline(1.8,ls='--',lw=1,c='#9a5730',label='Задержка 1,8%')
axs[0].plot([ext.cusp_phase,ext.cusp_phase+.5],[100*ext.cusp_phase]*2,'o',c='#a54228',ms=5)
axs[0].text(.293,1.968,'1,963%',fontsize=9)
axs[0].text(.031,1.704,'1,715%',fontsize=9)
axs[0].set(ylabel='Порог задержки, % периода',ylim=(1.685,1.995),title='Потеря одного тика у B на общей опоре')
axs[0].legend(loc='lower right',fontsize=9)
axs[1].plot(rail.phase,rail.acceleration,c='#77558c',lw=1.7)
axs[1].axhline(0,color='#666666',lw=.65)
axs[1].set(ylabel='Ускорение опоры',xlabel='Фаза в долях периода от правого переключения тяги группы B',xlim=(0,1),xticks=np.arange(0,1.01,.1))
for ax in axs:
    ax.grid(axis='y',alpha=.18)
    for x in [0,.5,1]:ax.axvline(x,color='#555555',lw=.75,ls=':')
fig.savefig(root/'relay_slip_threshold.png',dpi=185)
