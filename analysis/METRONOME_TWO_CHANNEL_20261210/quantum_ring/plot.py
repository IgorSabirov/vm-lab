from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
def read(n): return np.genfromtxt(root/n,names=True,delimiter=',')
s=read('assistance_time.csv'); r=read('response.csv'); e=read('time.csv')
fig,axes=plt.subplots(1,3,figsize=(13.2,3.8),layout='constrained')
ax=axes[0]
ax.fill_between(s['t_T'],s['min_C'],s['max_C'],color='#28738d',alpha=.26,label='разброс по 120 парам')
ax.plot(s['t_T'],s['opposite_0_8'],color='#195b70',label='узлы 0 и 8, с записью')
ax.axhline(0,color='#9d3e2f',ls='--',label='пары без записи')
ax.set(ylim=(-.05,1),xlabel='Время, периоды тика',ylabel='Конкурренция',title='Что доступно одной паре')
ax.legend(fontsize=8,loc='center')
ax=axes[1];acol='#195b70'
ax.plot(e['t_T'],e['d'],color=acol)
ax.set(xlabel='Время, периоды тика',ylabel='Расстояние, узлы',title='Тик и энтропия окна')
ax.tick_params(axis='y',colors=acol)
ax2=ax.twinx();ax2.plot(e['t_T'],e['delta_S'],color='#933d2e',ls='--')
ax2.tick_params(axis='y',colors='#933d2e')
ax2.set_ylabel('Разность энтропий, бит',color='#933d2e')
ax=axes[2]
for j,color in [(8,'#195b70'),(9,'#933d2e'),(10,'#4e8459')]:
 sel=(r['cut']==0)&(r['j']==j)
 ax.plot(r['t'][sel],r['delta'][sel],marker='.',color=color,label=f'узлы {j} и {j+1}')
sel=(r['cut']==1)&(r['j']==8)
ax.plot(r['t'][sel],r['delta'][sel],ls='--',color='0.25',label='после разреза')
ax.set(xlabel='Время, единицы ℏ/J₁',ylabel='Отклик ⟨ZZ⟩ на переворот',title='Импульс на узле 6')
ax.legend(fontsize=8)
for ax in axes: ax.grid(alpha=.21)
fig.savefig(root/'entanglement_board.png',dpi=180)
