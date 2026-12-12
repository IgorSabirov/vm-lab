import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FuncFormatter
from matplotlib.lines import Line2D
BASE=Path(__file__).resolve().parents[1]
def rows(name):
    with open(BASE/'results'/name) as f:return list(csv.DictReader(f))
a=rows('guard_ticks.csv')
colors=['#154d82','#bc520d','#008377','#53667a']
ink='#112d45'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c3d0db','axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'text.color':ink,'font.size':11})
fig=plt.figure(figsize=(11.8,8.35),facecolor='white')
fig.text(.076,.94,'M1   /   Память и прогноз следующего тика',fontweight='bold',size=22)
fig.text(.076,.896,'Проверка зафиксированных правил на новых пусках. Время измеряется между пересечениями центра.',color=colors[3],size=11.2)
ax=fig.add_axes([.09,.57,.87,.222])
ax.set_title('А    Ошибка прогноза по 256 подготовкам, мкс',loc='left',fontweight='bold',pad=16,size=13)
for key,c,m,label in [('currentPv_us',colors[1],'s','Текущие период и скорость'),('Pv_us',colors[0],'o','С историей')]:
    ax.plot([int(r['forecast']) for r in a],[float(r[key]) for r in a],color=c,lw=2.3,ms=5,marker=m,label=label)
ax.set_yscale('log');ax.set_ylim(3,1200);ax.set_xlim(1.7,25.3)
ax.yaxis.set_major_locator(FixedLocator([5,10,30,100,300,1000]));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}'))
ax.tick_params(which='both',length=0,pad=6);ax.set_xticks([2,3,5,7,9,11,13,15,17,19,21,23,25]);ax.set_xlabel('Номер предсказываемого тика',labelpad=6)
ax.grid(axis='y',color='#dfe6ee');ax.set_axisbelow(True)
ax.legend(frameon=False,loc='center right',bbox_to_anchor=(1,.45),ncol=2,fontsize=10)
fig.text(.076,.418,'Б    Когда различимы две группы пусков',fontweight='bold',size=13)
fig.text(.076,.381,'Узкая серия, 96 пусков. Числа рядом с точками показывают код A₁ и число пусков.',size=10.6,color=colors[3])
ax=fig.add_axes([.09,.149,.38,.175])
ax.set_xlim(-.12,1.3);ax.set_ylim(0,2.55)
for i,(y,label) in enumerate([(1.83,'Без толчка'),(.52,'Толчок на тике 1')]):
    ax.text(-.075,y+.43,label,va='bottom',ha='left',size=10.3,weight='bold')
    levels=[(y,y+.15),(y,y-.15)] if i==0 else [(y+.15,y+.15),(y-.15,y-.15)]
    for j,(aa,bb) in enumerate(levels):
        c=colors[j];ax.plot([0,1],[aa,bb],color=c,zorder=1,ls='--' if j else '-',lw=1.6)
        ax.scatter(1,bb,s=44,color=c,marker='o' if j==0 else 's')
        ax.text(1.05,bb,f'{643+j} × 48',ha='left',va='center',color=c,size=10)
        if i==1:
            ax.scatter(0,aa,s=44,color=c,marker='o' if j==0 else 's')
            ax.text(.42,aa+(.08 if j==0 else -.10),f'{539+j} × 48',color=c,va='center',size=10,backgroundcolor='white')
    if i==0:
        ax.scatter(0,y,color=ink,s=55)
        ax.text(.05,y,'540 × 96',va='center',size=10,backgroundcolor='white')
ax.set_yticks([]);ax.set_xticks([0,1],['6-й тик','7-й тик']);ax.tick_params(length=0)
ax=fig.add_axes([.575,.15,.384,.175])
ax.axis('off')
ax.text(0,.98,'Ошибка прогноза 7-го периода',weight='bold',size=11.3,va='top')
for i,(k,v) in enumerate([('Без толчка','14 252 нс'),('После толчка','8,71 нс'),('Для копии без толчка¹','7,60 нс')]):
    y=.68-.286*i
    ax.text(0,y,k,va='center',size=11);ax.text(1,y,v,ha='right',va='center',size=13,weight='bold',color=colors[0])
    if i<2:ax.axhline(y-.14,color='#dfe6ee')
fig.text(.076,.068,'¹ Прогноз по отклику возмущённой копии. На широком диапазоне пусков выигрыш для этой цели исчезает.',size=10,color=colors[3])
fig.text(.076,.034,'Показана среднеквадратичная ошибка. В обеих сериях использованы уточнённые траектории. Датчики в А и Б различаются.',size=9.6,color=colors[3])
fig.savefig(BASE/'M1_SELF.png',dpi=180)
