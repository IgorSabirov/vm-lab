from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
g=pd.read_csv(root/'zero_gaps.csv').s_theta.to_numpy()
fig,(ax, bx)=plt.subplots(1,2,figsize=(10.4,4.15),layout='constrained')
ax.scatter(g[:-1],g[1:],s=13,color='#206b85',alpha=.5,label='Нули ζ, 655 пар промежутков')
ax.plot([0,2],[2,0],color='#ac371e',lw=2,label='Полное кольцо, любая фаза')
ax.scatter([0,.5,1,1.5,2],[2,1.5,1,.5,0],color='#ac371e',s=26)
ax.set(xlabel='Промежуток $s_j$',ylabel='Следующий промежуток $s_{j+1}$',
       xlim=(-.06,max(2.2,g.max()+.05)),ylim=(-.06,max(2.2,g.max()+.05)),
       title='Два последовательных промежутка')
ax.set_aspect('equal',adjustable='box')
ax.legend(fontsize=8)
res=g[:-1]+g[1:]-2
bx.plot(np.arange(1,len(res)+1),res,c='#206b85',linewidth=.75)
bx.axhline(0,color='#ac371e',lw=1.5,label='Точное значение кольца')
bx.set(xlabel='Номер первого промежутка',ylabel='$s_j+s_{j+1}-2$',title='Отклонение от закона кольца')
bx.legend(fontsize=8)
for axis in (ax,bx):
    axis.spines[['right','top']].set_visible(False)
fig.savefig(root/'R141_gap_pairs.png',dpi=180)
