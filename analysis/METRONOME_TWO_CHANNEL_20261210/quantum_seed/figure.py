"""Plot all local carrier fractions and the unconditional signed pair response."""
import csv
import numpy as np
from matplotlib import pyplot as plt
def read(name):return list(csv.DictReader(open(name)))
pair=read('pair.csv'); carriers=read('local_carriers.csv')
fig,axes=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
for theta,ls,c,label in [(0,'--','#26384c','Чистый фон'),(-30,'-','#9b4527','Один дефект на A')]:
    series=sorted({float(r['t']):float(r['chi_BA']) for r in pair
                   if r['marker']=='internal_marker' and int(r['theta_deg'])==theta and 1.0<=float(r['t'])<=1.5}.items())
    axes[0].plot(*zip(*series),ls=ls,c=c,label=label,lw=2)
axes[0].axhline(0,c='#777',lw=.7)
axes[0].axvspan(1.21317864,1.28470608,color='#e6c264',alpha=.24)
axes[0].set(xlabel='Момент толчка, gt',ylabel='Отклик соседа B, рад/рад',title='Свободная эволюция пары')
for lag,ls,c in [(1,'-','#136f76'),(2,'--','#903349')]:
    s=[r for r in carriers if int(r['M'])==6 and float(r['lag'])==lag]
    x=np.array([int(r['k']) for r in s]);v=np.array([abs(float(r['chi_AA'])) for r in s])
    axes[1].plot(x,v-v[0],ls=ls,c=c,marker='o',label='До толчка '+str(lag)+'/g')
axes[1].axhline(0,c='#777',lw=.7)
axes[1].set(xlabel='Число носителей среди шести соседей',ylabel='Изменение модуля отклика A, рад/рад',title='Одинаковое исходное состояние A и опоры')
for ax in axes:ax.legend(fontsize=9);ax.grid(alpha=.2)
fig.savefig('single_seed.png',dpi=190)
