from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import t as student
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
out=root/'results'
def load(name):return pd.read_csv(out/name)
free=load('free_0_entropy.csv');fixed=load('bounce_0_entropy.csv')
exact=load('exact_random.csv')
rep=np.stack([pd.read_csv(f).H_marginal_bit.to_numpy() for f in sorted(out.glob('random_*_entropy.csv'))])
assert rep.shape==(16,51)
mean=rep.mean(axis=0);ci=student.ppf(.975,15)*rep.std(axis=0,ddof=1)/4
pd.DataFrame(dict(t=np.arange(51),free=free.H_marginal_bit,fixed=fixed.H_marginal_bit,random_mean=mean,
                  random_halfwidth95=ci)).to_csv(out/'entropy_summary.csv',index=False)
grave=65536-free.survivors
assert np.allclose(free.H_marginal_bit,16-grave*np.log2(np.maximum(grave,1))/65536)
assert np.all(fixed.H_marginal_bit==16)
assert np.allclose(mean[:len(exact)],exact.H_bit,atol=.001,rtol=0)
q=load('quarter.csv');core=q[q.period==8];states=load('period8_states.csv');risk=load('hazard_counts.csv')
assert len(core)==16384 and (core.cycle_entry==0).all() and core.max_cycle_length.max()==5
assert (((q.candidate_mask_pair//16)&(q.candidate_mask_pair%16)&6)==0).equals(q.passive_first_eight.astype(bool))
assert load('basin.csv').first_external_arrivals.sum()==0
pole=load('poles.csv');decay=load('ringdown_fits.csv')
J=pd.read_csv(root/'src/mechanics/root_jacobian.csv');a=np.dot(J.per_mm,[1,1j]);b=np.dot(J.per_Hz,[1,1j])
path=pd.read_csv(root/'src/mechanics/paths.csv').query("case=='dip70' and panels==768 and order==0").iloc[0]
x,y=path.translation_abs,path.yaw_abs
eps=np.deg2rad(180-path.path_angle_deg)
amp=(x-y)**2/(x*x+y*y);phase=4*x*y*np.sin(eps/2)**2/(x*x+y*y)
def plain(x):return float(x)
metrics=dict(tangent_Hz_per_mm=-(a*b.conjugate()).real/abs(b)**2,amp_slope_per_mm=abs((a*b.conjugate()).imag)/abs(b),
    ratio_amp=amp,ratio_phase=phase,depth_db=10*np.log10(amp+phase),random_final=mean[-1],random_halfwidth=ci[-1],
    max_nonlinear_decay_rel_error=float(decay[decay.steps==24576].relative_error.max()))
(root/'metrics.json').write_text(json.dumps(metrics,indent=2,default=plain))
fig,axes=plt.subplots(2,2,figsize=(10.8,7.3),layout='constrained')
ax=axes[0,0]
for m,c in [(1,'#12618c'),(2,'#b54826')]:
    data=pole[(pole.grid==3072)&(pole['mode']==m)]
    ax.plot(data.dR_mm,1000*data.HWHM_Hz,'o-',ms=4,color=c,label='полюс '+str(m))
ax.set(title='А   Ширины двух полюсов',xlabel='Отстройка радиуса, мм',ylabel='Полуширина, мГц',ylim=(0,12));ax.legend(frameon=False,loc='lower center')
ax=axes[0,1]
ax.plot(free.t,free.H_marginal_bit,color='#12618c',label='верхнее')
ax.plot(fixed.t,fixed.H_marginal_bit,'--',color='#222222',label='обратимый fixed-face')
ax.plot(free.t,mean,color='#bc4b25',label='случайная развилка')
ax.scatter(exact.t,exact.H_bit,marker='o',facecolors='none',edgecolors='#222222',label='полный перебор развилок',s=22)
ax.set(title='Б   Энтропия населения с кладбищем',xlabel='Завершённые такты',ylabel='H, бит');ax.legend(frameon=False,fontsize=8)
ax=axes[1,0]
for c,col,label in [('#12618c','at_risk','все живые'),('#b54826','fail_next','перед гибелью')]:
    by=risk.groupby('P')[col].sum()
    ax.plot(range(len(by)),(by/by.sum()).replace(0,np.nan),'o' if col=='at_risk' else 'x',color=c,label=label,ms=7)
ax.set(yscale='log',xticks=range(len(by)),xticklabels=by.index,title='В   Предшественники у живых и погибающих',xlabel='Число предшественников P',ylabel='Доля наблюдений')
ax.legend(frameon=False)
ax=axes[1,1]
land=load('landmarks.csv').pivot(index='t',columns='cohort',values='mean_logP')
for name,legend,color in [('alive_at_50','дожили до 50','#12618c'),('dead_by_50','погибнут к 50','#b54826')]:
    ax.plot(land.index,land[name],'.-',color=color,ms=3,label=legend)
ax.set(yscale='symlog',ylim=(-.0001,2),xlabel='Такт наблюдения',ylabel='Среднее log₂P, бит',title='Г   Геометрия до исхода');ax.set_yscale('symlog',linthresh=.001);ax.legend(frameon=False)
for ax in axes.flat:ax.grid(alpha=.16);ax.title.set_fontweight('bold')
fig.savefig(root/'checks.png',dpi=160)
