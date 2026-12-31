"""Generate the private overview figure from summary.csv."""
import os,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
        'axes.spines.left':False,'axes.edgecolor':'#A6B6C5','text.color':'#122A40',
        'axes.labelcolor':'#243F57','xtick.color':'#314D67','ytick.color':'#314D67','font.size':10})
with (D/'results/summary.csv').open() as f:
    data={(r['setting'],r['arms']):r for r in csv.DictReader(f) if r['step']=='4'}
fig,axs=plt.subplots(2,2,figsize=(11.8,8.2))
fig.subplots_adjust(left=.077,right=.965,top=.778,bottom=.14,hspace=.57,wspace=.24)
fig.text(.053,.938,'Друза   /   перенос порядка при смене вещества',weight='bold',size=19)
fig.text(.054,.894,'Восемь центров G1   •   подачи 4–6   •   шаг 0,004   •   радиусы вырезок в σ',size=12)
x=np.arange(3)
cols=['#15578B','#B3490C']
lstyles=['-','--']
lab=['Общая ванна','Номинальный зазор 1,50σ']
lines=[Line2D([0],[0],color=c,linestyle=lstyles[k],marker='os'[k],lw=2.2,label=lab[k]) for k,c in enumerate(cols)]
fig.legend(handles=lines,ncols=2,frameon=False,bbox_to_anchor=(.046,.874),loc='upper left',borderaxespad=0,fontsize=11)
panels=[
 ('Связи общего ядра в t = 60','Доля сохранившихся пар, %',lambda r:100*float(r['core_keep']),'all',(0,105),[0,25,50,75,100]),
 ('Площадь контакта в ходе роста','Средняя по времени, σ²',lambda r:float(r['area_mean']),'all',None,None),
 ('Ориентация сторон в t = 66','Верно прочитанные знаки, %',lambda r:100*float(r['free_accuracy']),'all',(35,100),[40,50,60,70,80,90,100]),
 ('События Y ≥ 3 после удаления','Согласованные старты, из 48',lambda r:int(r['event']),'03',None,None)]
for i,(ax,(title,note,fn,group,bound,yt)) in enumerate(zip(axs.flat,panels)):
    ax.set_title(title,loc='left',size=13,weight='bold',pad=23)
    ax.text(0,1.04,note,transform=ax.transAxes,color='#405C74',size=10)
    ax.grid(axis='y',color='#D7E1E9',lw=.8);ax.tick_params(length=0,pad=6)
    if i==2:ax.axhline(50,color='#687C8C',ls=':',lw=1.6)
    series=[]
    for k,s in enumerate([['CS','CM','CL'],['GS','GM','CL']]):
        y=np.array([fn(data[(a,group)]) for a in s])
        series.append(y)
        ax.plot(x,y,ls=lstyles[k],marker='os'[k],mfc=cols[k] if k==0 else 'white',color=cols[k],
                ms=7 if k==0 else 6,mew=1.5,lw=2.2,zorder=3+k)
    ax.set_xticks(x,['2,65','3,025','3,40']);ax.set_xlim(-.16,2.18)
    if bound:ax.set_ylim(*bound)
    else:ax.set_ylim(-.5 if i==3 else 0,max(np.array(series).max()*1.25,4))
    if yt:ax.set_yticks(yt)
    if i==3:
        from matplotlib.ticker import MaxNLocator
        ax.yaxis.set_major_locator(MaxNLocator(integer=True,nbins=6))
        for k in range(3):
            y1,y2=[int(y[k]) for y in series]
            if y1==y2:ax.annotate(str(y1),(k,y1),xytext=(0,10),textcoords='offset points',ha='center',weight='bold')
            else:
                for ix,y in enumerate([y1,y2]):ax.annotate(str(y),(k,y),xytext=(-15 if ix==0 else 12,9),textcoords='offset points',ha='center',color=cols[ix],weight='bold')
fig.text(.053,.066,'При 3,40σ обе серии используют одну и ту же ванну. Линии соединяют три проверенных размера.',size=10)
fig.text(.053,.037,'Первые три панели учитывают все повороты. Пунктир на панели ориентации отмечает уровень 50%.',size=10)
fig.savefig(D/'profiles.png',dpi=165,facecolor='white')
