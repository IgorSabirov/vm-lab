"""Spacetime contours for a four-vertex ring; vertical coordinate is time."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
p=Path(__file__).resolve().parents[1]
ink='#182e3f';teal='#02786d';rust='#bd4a22';muted='#476176';fill='#f6f8f9'
fig=plt.figure(figsize=(10.5,6.5),facecolor=fill,dpi=150)
def note(x,y,t,size,col=ink,b=False,align='left'):
 fig.text(x,y,t,va='center',ha=align,fontsize=size,color=col,weight='bold' if b else 'normal')
note(.05,.925,'Где можно остановить изменение?',23,b=True)
note(.05,.853,'Два возмущения расходятся по кольцу. Показаны чётные такты.',15,muted)
ax=fig.add_axes([.17,.208,.67,.55]);ax.set(xlim=(-.22,4.22),ylim=(4.66,-.67));ax.axis('off')
for x in range(5):
 ax.plot([x,x],[0,4],ls=':',color='#9eaab2',lw=1.2)
 ax.text(x,-.48,str(x%4),fontsize=17,ha='center',va='center',color=ink,weight='bold')
for t in [0,2,4]:
 ax.plot([0,4],[t,t],lw=.9,color='#d9e3e6')
 ax.text(-.36,t,'t = '+str(t),ha='right',va='center',color=muted,fontsize=14)
for col,sign in [(teal,1),(rust,-1)]:
 xs=np.arange(5)/2 if sign==1 else 4-np.arange(5)/2
 for j in [0,2]:
  ax.annotate('',(xs[j+2],j+2),(xs[j],j),arrowprops=dict(arrowstyle='-|>',lw=3,color=col,mutation_scale=14,shrinkA=6,shrinkB=5))
 ax.scatter(xs[::2],np.arange(5)[::2],s=80,c=col,zorder=3)
ax.scatter(2,4,s=380,c='white',edgecolors=ink,linewidths=2,zorder=5)
ax.scatter(2,4,s=85,c=ink,zorder=6)
ax.text(2.27,4,'Узел 2',fontsize=15,weight='bold',va='center',color=ink)
note(.05,.139,'Такт 4',16,teal,True)
note(.18,.139,'Второй разворот в узле 2 сохраняет весь контраст.',15,ink)
note(.05,.060,'Кольцо развёрнуто в линию. Нули по краям обозначают один узел.',13,muted)
fig.savefig(p/'Xi_return.png')
