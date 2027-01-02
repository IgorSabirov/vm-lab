import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from spectrum import root,get
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
fig,axs=plt.subplots(1,2,figsize=(9.4,4.35),sharey=True)
colors=['#202937','#117890','#bf6825']
for ax,rad in zip(axs,(70,85)):
    mod=get(rad,768,38400,.001)
    delta=np.linspace(-70,-9,520)
    H=mod(5/mod.P+.001*delta)[:,:3]
    for j,(label,sty) in enumerate([('Сумма','-'),('Сдвиг','--'),('Поворот',':')]):
        ax.semilogy(delta,abs(H[:,j])*1e9,sty,color=colors[j],linewidth=[2.6,1.8,2.2][j],label=label)
    mn=min((r for r in csv.DictReader((root/'data'/'minima.csv').open()) if int(r['radius'])==rad),key=lambda row:-int(row['panels']))
    x=1e3*float(mn['detune']);y=float(mn['total'])*1e9
    ax.plot(x,y,'o',color=colors[0],ms=4)
    ax.annotate(f"{float(mn['drive_Hz']):.4f} Гц".replace('.',','),(x,y),xytext=(2,8),textcoords='offset points')
    ax.set_title(f'R = {rad} мм',loc='left',weight='bold')
    ax.grid(axis='y',alpha=.23,which='both');ax.spines[['right','top']].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.set_xlabel('Отстройка от пятой гармоники, мГц')
axs[0].set_ylabel('Отклик угла соседа, нрад / (мкН·м)')
fig.legend(*axs[0].get_legend_handles_labels(),frameon=False,loc='upper center',ncol=3,bbox_to_anchor=(.50,1.015))
fig.tight_layout(rect=(0,0,1,.90));fig.savefig(root/'fano_response.png',dpi=170,bbox_inches='tight');plt.close(fig)
