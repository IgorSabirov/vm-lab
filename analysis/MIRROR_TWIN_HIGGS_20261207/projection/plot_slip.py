"""Generate the matter-spectrum comparison from the archived CLASS outputs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from observables import read,sampled

HERE=Path(__file__).resolve().parent
data,_=read(HERE/'slip_samples.zip')
fig,ax=plt.subplots(figsize=(7.1,4.0),layout='constrained')
ks=np.geomspace(.01,.5,450)
for key,fraction,color in [('r01',1,'#306999'),('r05',5,'#208371'),('r10',10,'#b4542b')]:
    raw=data['native_'+key+'_tight'];locked=data['locked_'+key+'_tight']
    pct=100*(sampled(locked,ks)/sampled(raw,ks)-1)
    ax.plot(ks,pct,label=f'{fraction}%',color=color)
    pts=np.array([.1,.2])
    ax.scatter(pts,100*(sampled(locked,pts)/sampled(raw,pts)-1),color=color,s=15)
ax.axhline(0,color='.55',lw=.8)
ax.set_xscale('log')
ax.set_xlabel(r'$k$, $h$/Мпк')
ax.set_ylabel(r'$100\,(P_{W=0}/P_{\rm native}-1)$, %')
ax.set_title('Влияние раннего выравнивания скоростей на спектр при z = 0')
ax.legend(title='Доля зеркальных барионов',frameon=False)
ax.grid(alpha=.2)
fig.savefig(HERE/'slip_spectrum.png',dpi=150)
