from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from qhole import compute, radial_solution


def main():
    wz=brentq(lambda w:compute(2,w)['E_rel'],0,.44,xtol=1.e-14)
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.0),layout='constrained')
    colors=('#1d7180','#a85331')
    for d,name,color in [(2,'Цилиндр',colors[0]),(3,'Сфера',colors[1])]:
        h,fc,X,profile,_=radial_solution(d,wz)
        x=np.linspace(0,10*h,401)
        f=np.empty_like(x)
        for mask,inside in [(x<X,True),(x>=X,False)]:
            f[mask]=fc+profile(x[mask],inside)[0]
        axes[0].plot(x/h,(f/fc)**2,label=name,color=color,lw=2.2)
    axes[0].set(xlabel='Радиус, 1/M',ylabel='Доля фоновой плотности заряда',ylim=(0,1.04),
                title='Две подготовки при ω/M = 0.223313')
    ws=np.linspace(.05,.34,90)
    for key,label,color in [('E_rel','Избыток энергии',colors[1]),('longitudinal_tension','Натяжение',colors[0])]:
        vals=[compute(2,w)[key] for w in ws]
        axes[1].plot(ws,vals,label=label,color=color,lw=2.2)
    axes[1].axhline(0,color='.55',lw=.8)
    t=compute(2,wz)['longitudinal_tension']
    axes[1].scatter([wz,wz],[0,t],color=[colors[1],colors[0]],s=28,zorder=3)
    axes[1].set(xlabel='Частота фона ω/M',ylabel='На единицу длины, в единицах v²',
                title='Цилиндрические решения')
    for ax in axes:
        ax.grid(alpha=.18)
        ax.legend(frameon=False)
    fig.savefig(Path(__file__).with_name('profiles.png'),dpi=165)


if __name__=='__main__':
    main()
