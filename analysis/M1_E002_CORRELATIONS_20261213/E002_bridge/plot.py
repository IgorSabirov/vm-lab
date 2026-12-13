from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'text.color':'#152f42','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.color':'#516678','ytick.color':'#516678'})
f=np.load('input/full_7c1820e764ee_series.npz',allow_pickle=False)
t=f['fine_time']; u=f['fine_sample_time']; F=f['fine_flux']; J=f['fine_raw'][:,1,:].real
y=100*(F[:,1]-F[:,0])/F[0,0]; z=100*(J[:,1]-J[:,0])/J[0,0]
print(np.min(z),np.max(z))
fig,axs=plt.subplots(2,1,figsize=(10,7.8),sharex=True,gridspec_kw={'hspace':.39,'left':.12,'right':.955,'top':.785,'bottom':.145})
fig.text(.042,.94,'Как удаление корреляций меняет ток',weight='bold',size=22)
fig.text(.044,.895,'E002e  /  QS     •     Отклонение от контроля после удаления корреляций узлов с рёбрами',size=12,color='#425d70')
red='#ae431e';blue='#00677b'
for ax,tt,v,c,title in zip(axs,(u,t),(z,y),(red,blue),('Приток к последнему узлу','Выход из последнего узла')):
 ax.set_title(title,loc='left',size=14,weight='bold',pad=10)
 ax.set_xlim(0,5)
 ax.grid(axis='y',color='#dce6ec',lw=.8)
 ax.axhline(0,color='#687e8f',lw=1)
 ax.plot(tt,v,c=c,lw=2.5);ax.fill_between(tt,0,v,color=c,alpha=.085)
 ax.tick_params(length=0,pad=8);ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:+.0f} %'.replace('-', '−') if x else '0 %'))
 ax.set_xticks(np.arange(0,5.1,.5))
 ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'.replace('.',',')))
axs[0].set_ylim(-105, max(55,z.max()+5));axs[0].set_yticks([-100,-50,0,50])
axs[1].set_ylim(-8,21);axs[1].set_yticks([-5,0,5,10,15,20])
for ax,x,v,label,offset,c in [(axs[0],0,z[0],'−90,37 % сразу',(14,0),red),(axs[1],0,y[0],'0 %',(6,10),blue),(axs[1],.27,y[y.argmin()],'−5,71 %',(24,-6),blue),(axs[1],1.53,y.max(),'+15,94 %   при t = 1,53',(9,4),blue)]:
 ax.scatter(x,v,color=c,edgecolor='white',s=65,zorder=5,clip_on=False)
 ax.annotate(label,(x,v),textcoords='offset points',xytext=offset,color=c,weight='bold',size=12)
fig.text(.955,.063,'Время в единицах модели',ha='right',color='#516678',size=11)
fig.text(.044,.02,'Контроль стационарный. Показаны первые 5 единиц из 20. Масштабы вертикальных осей различаются.',color='#516678',size=10)
fig.savefig('QS.png',dpi=150)
