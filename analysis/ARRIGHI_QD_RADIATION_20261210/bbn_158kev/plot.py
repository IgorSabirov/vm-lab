from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
root=Path(__file__).resolve().parent/'results'
fig,axes=plt.subplots(1,2,figsize=(11.5,4.25),layout='constrained')
read=lambda name: np.genfromtxt(root/(name+'.csv'),delimiter=',',names=True)
base=read('control_control')
T=base['T_MeV']; j=np.argmin(abs(T-.158))
colors={'A':'#176579','B':'#a44d26'}
for name in ['A','B']:
    r=read('pulse_'+name)['H_s_inv']/base['H_s_inv']-1
    axes[0].plot(np.insert(T,j,.158)*1000,np.insert(r,j,0)*100,color=colors[name],ls='-' if name=='A' else '--',lw=2,label=name)
for lab,label,kind,clr in [('dust_A','Материя X, A','-','#176579'),('dust_B','Материя X, B','--','#a44d26'),('radiation_A','Излучение X, A и B',':','#3b4660')]:
    r=read(lab)['H_s_inv']/base['H_s_inv']
    axes[1].plot(1000*T,r,ls=kind,color=clr,lw=2,label=label)
for ax in axes:
    ax.set_xscale('log'); ax.set_xlim(1050,15)
    ax.set_xticks([1000,500,158,70,30,15])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'.replace('.',',')))
    ax.axvline(158,color='.45',lw=.8,ls=':')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.17)
    ax.set_xlabel('Температура фотонов, кэВ')
    ax.legend(frameon=False)
axes[0].set_title('Только ушедшие кванты',loc='left')
axes[0].set_ylabel('Изменение H относительно фона, %')
axes[1].set_title('Гравитирующий резервуар X',loc='left')
axes[1].set_ylabel('H / H стандартного фона')
fig.savefig(root.parent/'expansion.png',dpi=180,bbox_inches='tight')
