"""Finite-time phase response for a fixed site-A pulse and site-B readout."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
with (root/'closed_series.csv').open() as f:
    rows=list(csv.DictReader(f))
fig,axes=plt.subplots(1,2,figsize=(10.5,4.3),sharey=True,layout='constrained')
for ax,model,title,limits in zip(axes,['linear','spin_marker'],
            ['Три линейные амплитуды','Два спина и общая мода'],
            [(1.101709,1.147352),(1.213179,1.284706)]):
    for condition,color,dash,label in [(0,'#185a78','-','Без сдвига'),(-np.pi/6,'#9e4030','--','Сдвиг A на −π/6')]:
        sel=[r for r in rows if r['model']==model and abs(float(r['theta'])-condition)<1e-7 and 1.02<=float(r['t'])<=1.36]
        ax.plot([float(r['t']) for r in sel],[float(r['chi']) for r in sel],dash,c=color,lw=2.3,label=label)
    ax.axvspan(*limits,color='#738d79',alpha=.23,label='Разные знаки')
    ax.axhline(0,color='0.3',lw=.8)
    ax.axvline(1.25,color='0.35',ls=':',lw=1)
    ax.set(xlabel='Время нанесения пробы, gt',title=title)
    ax.grid(alpha=.15)
axes[0].set_ylabel('Отклик фазы B на пробу A, рад/рад')
axes[1].legend(frameon=False,fontsize=9)
fig.savefig(root/'response_windows.png',dpi=180)
