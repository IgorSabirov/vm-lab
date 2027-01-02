"""Phase dependence of the same input waveform on the running orbit."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root/'data'/'context.csv').open()))
fig,axes=plt.subplots(1,2,figsize=(9,3.8),sharey=True)
for ax,r in zip(axes,(70,85)):
    for sign,style,color in ((-1,'-','#165779'),(1,'--','#ae5a24')):
        selected=[v for v in rows if (int(v['radius_mm']),int(v['side']),int(v['panels']))==(r,sign,768)]
        x=[float(v['start_fraction']) for v in selected]
        y=[float(v['cos_advance_us_per_uNm']) for v in selected]
        ax.plot(np.r_[x,1],np.r_[y,y[0]],style,color=color,lw=2,label=f"{float(selected[0]['f_Hz']):.4f} Гц".replace('.',','))
    ax.axhline(0,color='.45',lw=.8);ax.set_xlim(0,1);ax.set_xticks([0,.25,.5,.75,1])
    ax.set_title(f'R = {r} мм',loc='left')
    ax.set_xlabel('Начало пакета, доля цикла');ax.legend(frameon=False,loc='lower right',fontsize=8)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Опережение такта, мкс / (мкН·м)')
fig.tight_layout();fig.savefig(root/'phase_gate.png',dpi=180,bbox_inches='tight')
