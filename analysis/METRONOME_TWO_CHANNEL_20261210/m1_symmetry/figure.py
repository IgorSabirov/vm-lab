from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

base=Path(__file__).resolve().parent
load=lambda name:pd.read_csv(base/'results'/name)
fig,axes=plt.subplots(1,3,figsize=(12.8,3.9),layout='constrained')
blue,orange,purple='#126b72','#b96630','#705b92'
ax=axes[0]; s=load('modes.csv')
for i,(name,tag,clr) in enumerate((('Чётные','even',blue),('Нечётные','odd',orange))):
    fs=s.loc[s.parity==tag,'frequency_Hz'].values
    ax.scatter(np.full(len(fs),i),fs,color=clr,s=26)
    for f in fs:
        ax.text(i+.045,f,f'{f:.3f}',va='center',fontsize=8)
ax.set(xticks=[0,1],xticklabels=['Чётные','Нечётные'],ylabel='Частота, Гц',title='Восемь собственных мод',xlim=(-.3,1.5),ylim=(.72,2.32))
ax=axes[1]; leak=load('leakage.csv').query('pair==2 and delta>0')
ax.loglog(leak.delta,abs(leak.board_signed)/abs(leak.iloc[0].board_signed),'o-',ms=3,color=blue,label='Амплитуда доски')
p=leak.board_loss_per_unit_energy_s
ax.loglog(leak.delta,p/p.iloc[0],'.-',color=orange,label='Потери в подвесе')
ax.set(xlabel='Относительная расстройка δ',ylabel='Отношение к значению при δ = 10⁻⁷',title='Нечётная мода второй пары')
ax.legend(frameon=False,fontsize=8)
ax=axes[2]; d=load('doublets.csv')
for name,label,clr in [('dispersive','Доска вне резонанса',blue),('resonant','Доска в резонансе',orange)]:
    rows=d.query('control==@name')
    ax.loglog(rows.gain,rows.gap_Hz,'o-',ms=3,color=clr,label=label)
ax.set(xlabel='Множитель связи η',ylabel='Расщепление / ширина группы, Гц',title='Спектр около дублета')
ax.legend(frameon=False,fontsize=8)
for ax in axes:
    ax.spines[['right','top']].set_visible(False)
fig.savefig(base/'spectrum.png',dpi=150)
