import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
def d(name):
    return np.genfromtxt('out/'+name+'.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
base,sl,raw,speed,g,e=map(d,['dense_base','dense_scaled','native_base','dense_speed_only','two_point','equal_period'])
navy='#122a42';blue='#146095';ochre='#b95213';grey='#657385'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'font.size':11,'axes.edgecolor':'#9aa7b0','axes.labelcolor':navy,'xtick.color':grey,'ytick.color':grey,'text.color':navy,'axes.titleweight':'bold'})
fig,axes=plt.subplots(2,2,figsize=(13.3,8.65))
fig.subplots_adjust(left=.085,right=.97,bottom=.123,top=.831,wspace=.27,hspace=.57)
fig.text(.054,.937,'Как различить границы при одинаковых показаниях',fontsize=22,weight='bold')
fig.text(.055,.889,'R135  /  диагностическая модель фазового перехода                     M1  /  семь маятников на двух опорах',fontsize=12,color=grey)
def setup(ax,name,x,y):
    ax.set_title(name,loc='left',pad=13,fontsize=13,color=navy)
    ax.grid(axis='y',lw=.65,color='#d5dfe7'); ax.set_axisbelow(True)
    ax.set_xlabel(x);ax.set_ylabel(y)
    for axis in (ax.xaxis,ax.yaxis):axis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'.replace('.',',')))
ax=axes[0,0];setup(ax,'А   Одинаковая доля новой фазы','Время после старта, с','Доля объёма  f')
ax.plot(base['time_s'],base['f'],lw=3.5,color=blue,label='Оба варианта')
ax.plot(raw['time_s'][:3],raw['phase_fraction'][:3],color=grey,ls='--',marker='s',label='Архивная интерполяция')
ax.set(xlim=(-.015,.84),ylim=(-.04,1.06))
ax.axhline(.5,ls=':',color=grey)
ax.scatter([.2666406,.3324599],[.5,.5],color=[grey,blue],s=44,zorder=5)
ax.legend(loc='lower right',frameon=False,fontsize=10)
ax=axes[0,1];setup(ax,'Б   Скорость стенки различается вдвое','Время после старта, с','Скорость в единицах c')
for a,c,ls,lab in [(base,blue,'-','Исходная'),(sl,ochre,'--','Замедленная, Γ × 8')]:
    ax.plot(a['time_s'],a['v'],lw=2.7,ls=ls,color=c,label=lab)
ax.axvline(.3324599,color=grey,ls=':',lw=1.1)
ax.scatter([.3324599]*2,[.462636,.231318],color=[blue,ochre],s=43,zorder=5)
ax.set(xlim=(0,.62),ylim=(0,.63))
ax.legend(loc='lower right',frameon=False,fontsize=10)
ax=axes[1,0];setup(ax,'В   Второй отсчёт в пространстве при f = ½','Расстояние, световые миллисекунды','Обе точки в старой фазе')
for key,c,ls,m in [('base',blue,'-','o'),('scaled',ochre,'--','s')]:
    z=g[(g['tag']==key)&(g['stride']==1)]
    ax.plot(1000*z['r_light_s'],z['P00'],color=c,ls=ls,lw=2.4,marker=m,ms=5)
    ax.text(10.65,z['P00'][1],f"{z['P00'][1]:.4f}".replace('.',','),color=c,weight='bold')
ax.set(xlim=(-.3,20.5),ylim=(.40,.51))
ax=axes[1,1];setup(ax,'Г   Одинаковый период до толчка в M1','Номер тика после толчка','Разность сдвигов тика, нс')
def times(tag):
    return e[(e['step_us']==40)&(e['load']==tag)&(e['kick']==.35)]['dt_ns']
gap=times('A')-times('tuned')
ax.bar(np.arange(1,7),gap,color=blue,width=.56)
for j,v in enumerate(gap):
    ax.text(j+1,v+6,f'{v:.1f}'.replace('.',','),ha='center',weight='bold',fontsize=10)
ax.set(ylim=(0,228),xticks=np.arange(1,7))
fig.text(.055,.034,'В модели BBN пространственная корреляция рассчитана по геометрии пузырей. В M1 показана разность накопленных сдвигов A − B.',fontsize=10,color=grey)
fig.savefig('BBN_M1.png',dpi=175)
