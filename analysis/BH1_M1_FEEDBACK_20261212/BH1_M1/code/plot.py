from pathlib import Path
import numpy as np, matplotlib
matplotlib.use('Agg')
import pandas as pd, matplotlib.pyplot as plt
import sys
root=Path(sys.argv[1])
out=root/'results'
df=pd.read_csv(out/'ticks.csv')
sel=df[(df.N==8192)&(df['mode']=='shot')]
def line(p):
    a=np.loadtxt(root/f'runs/main/shot_8192_{p}.signal',delimiter=',',skiprows=1)
    return a[:,0],a[:,5]
t,a=line('A')
m=100/np.max(abs(a))
tt,v=line('C0.45')
e=(v-a)*m
dfplot=pd.DataFrame(dict(time=t[::20],wave_relative_percent=e[::20]))
dfplot.to_csv(out/'plot_signal.csv',index=False)
fig=plt.figure(figsize=(10.8,8.1),dpi=160,facecolor='white')
navy='#142940';blue='#005c9e';ora='#a34714';gray='#4c6070';light='#dce5eb'
fig.text(.085,.945,'Что замечает метроном на шестом тике',color=navy,fontsize=21,weight='bold')
fig.text(.085,.902,'BH1  /  M1     •     Один пакет     •     Разность со случаем горизонта     •     N = 8192',fontsize=11,color=gray)
ax=fig.add_axes([.105,.57,.85,.255])
ax.set_title('Внешний датчик     ·     разность поля в % от пика A',loc='left',color=navy,fontsize=13,pad=12,weight='bold')
ax.axhspan(-.1,.1,color='#f1f6fa')
ax.plot(t,e,color=blue,lw=1.6);ax.axvline(1.917536,ls=':',lw=1,color=gray)
ax.axhline(0,color=navy,lw=.8)
for y in [-.1,.1]:ax.axhline(y,color=ora,lw=1,ls='--')
ax.set(ylim=(-.125,.125),xlim=(0,9),yticks=[-.1,-.05,0,.05,.1],xticks=range(10))
ax.text(6.52,.104,'порог 0,1 %',color=ora,fontsize=10,va='bottom')
ax.set_xlabel('Местное время, с',color=gray)
bx=fig.add_axes([.105,.169,.85,.259])
bx.set_title('Собственные тики     ·     сдвиг момента пересечения, мкс',loc='left',color=navy,fontsize=13,pad=12,weight='bold')
bx.axvspan(.7,3.5,color='#f1f6fa');bx.axhline(0,color=navy,lw=.9)
y=sel[sel.setting=='C0.45'].dt_us.to_numpy()
x=np.arange(1,16)
bx.plot(x,y,'o-',ms=5.5,lw=1.6,color=blue,label='Слабый возврат, λ = 0,45')
bx.plot(x,x*0,'s--',ms=4.5,mfc='white',lw=1,color=ora,label='Согласованный сектор')
bx.text(6.36,.44,'+0,441 мкс',color=blue,fontsize=11,weight='bold',va='center')
bx.text(2.1,.18,'До возврата',color=gray,fontsize=10,ha='center')
bx.legend(loc='upper right',frameon=False,fontsize=10)
bx.set(xlim=(.7,15.3),ylim=(-.36,.565),xticks=x,yticks=[-.25,0,.25,.5])
bx.set_xlabel('Номер положительного тика',color=gray)
for q in [ax,bx]:
 q.grid(axis='y',color=light,lw=.65);q.set_axisbelow(True)
 q.tick_params(colors=gray,length=0,pad=6,labelsize=10)
 for p in q.spines.values():p.set_visible(False)
fig.text(.085,.05,'Порог датчика задан для сравнения. У согласованного сектора сдвиг равен нулю на всех тиках.',fontsize=10,color=gray)
fig.savefig(out/'BH1_M1.png')
