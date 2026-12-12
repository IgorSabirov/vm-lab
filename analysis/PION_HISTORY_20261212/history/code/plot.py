from pathlib import Path
import numpy as np, csv, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
dest=Path(sys.argv[1])
blue='#075b88';orange='#ad4516';grey='#4b6371';ink='#122e41'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.edgecolor':'#c3d1d9','xtick.color':grey,
                     'ytick.color':grey,'text.color':ink,'axes.labelcolor':ink,'font.size':12,
                     'axes.titleweight':'bold','axes.titlepad':13,'legend.frameon':False})
fig=plt.figure(figsize=(12,9.3),dpi=160,facecolor='white')
gs=fig.add_gridspec(2,2,left=.082,right=.965,top=.815,bottom=.152,hspace=.57,wspace=.25,height_ratios=[1,1.1])
top=fig.add_subplot(gs[0,:]);left=fig.add_subplot(gs[1,0]);right=fig.add_subplot(gs[1,1])
fig.text(.059,.937,'Порядок импульсов и четыре фотона',fontsize=23,weight='bold')
fig.text(.059,.898,'π⁺π⁻ → π⁰π⁰ → 4γ     •     344 МэВ/c на пион     •     полная регистрация без отбора',color=grey,fontsize=13.5)
for ax in [top,left,right]:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#dfe6ea',linewidth=.75)
    ax.tick_params(length=0,pad=7)
    for axis in (ax.xaxis,ax.yaxis):
        axis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',').replace('-','−')))
t=np.loadtxt(dest/'AB.csv',delimiter=',',skiprows=1)
s=np.loadtxt(dest/'BA.csv',delimiter=',',skiprows=1)
top.axvspan(2,2.5,color='#eff4f5',zorder=-1)
top.plot(t[:,0],t[:,1],color=blue,lw=3,label='AB   3 → 6')
top.plot(s[:,0],s[:,1],color=orange,lw=2.8,ls='--',label='BA   6 → 3')
top.set(xlim=(0,2.53),ylim=(-.04,1.3),xticks=[0,.5,1,1.5,2,2.5],yticks=[0,.25,.5,.75,1.])
top.set_title('До столкновения  /  поперечное смещение π⁺',loc='left',fontsize=15)
top.set_ylabel('x, мм');top.set_xlabel('Время, нс',labelpad=7)
top.legend(loc='upper left',ncol=2,bbox_to_anchor=(-.01,1.00))
top.text(2.25,.84,'Свободный\nход',ha='center',color=grey)
top.plot(2.5,0,'o',color=ink,ms=7,clip_on=False)
top.annotate('Встреча',xy=(2.5,0),xytext=(2.22,.31),arrowprops={'arrowstyle':'->','color':grey},ha='center',color=grey)
tab=list(csv.DictReader((dest/'bins.csv').open()))
for ax,keys,names,title in [(left,['SD_AB','SD_BA'],['AB','BA'],'Один вектор импульса на пион'),(right,['phase_zero','phase_pi'],['Фаза 0','Фаза π'],'Контроль с двумя направлениями')]:
    for j,key in enumerate(keys):
        d=np.array([int(r['n']) for r in tab if r['name']==key])*20/100000
        x=(np.arange(20)+.5)/20
        ax.plot(x,d,marker=['o','D'][j],color=[blue,orange][j],markerfacecolor=['white',orange][j],ms=[6,4][j],lw=[2.5,1.7][j],ls=['-','--'][j],label=names[j])
    ax.set_title(title,loc='left',fontsize=13.4)
    ax.set(xlim=(0,1.01),ylim=(0,2.1),yticks=[0,.5,1,1.5,2])
    ax.set_xlabel(r'$|u_y|$',fontsize=14)
    ax.legend(loc='upper right',ncol=1)
left.set_ylabel('Плотность вероятности')
fig.text(.06,.069,'Ось u восстановлена по двум парам фотонов. На каждом графике по 100 000 событий на кривую.',fontsize=11.4,color=grey)
fig.text(.06,.037,'Справа заданы когерентные направления ±15°. Модуль импульса фиксирован, его направление — квантовая переменная.',fontsize=10.4,color=grey)
fig.savefig(dest/'PION_HISTORY.png',dpi=160)

