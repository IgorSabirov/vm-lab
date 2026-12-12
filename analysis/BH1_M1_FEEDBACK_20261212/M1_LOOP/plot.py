from pathlib import Path
import sys,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
out=Path(sys.argv[1]);df=pd.read_csv(out/'contrasts.csv',float_precision='round_trip')
df=df[df.N==8192]
g=df[df.test=='scan'].copy();g=g[g.a_mrad<=.25]
cross=df[df.test=='root'].iloc[0].a_mrad*1000
s=df[df.test=='on'].iloc[0];b=df[df.test=='off'].iloc[0];base=b.AA
blue='#075FAD';orange='#B04E00';dark='#122E44';grey='#425E73'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,'text.color':dark,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey})
fig=plt.figure(figsize=(9,8));fig.patch.set_facecolor('white')
fig.text(.073,.94,'Когда память меняет порядок тиков',size=21,weight='bold')
fig.text(.073,.893,'BH1 × M1    /    От шестого до седьмого тика    /    τ = 5 мс',color=grey)
ax=fig.add_axes([.115,.59,.79,.195])
fig.text(.073,.826,'1    Смещение периода относительно A без привода, мкс',weight='bold',size=13)
ax.set_ylim(-.6,1.55); ax.set_xlim(-3.05,2.55);ax.set_yticks([0,1],['Поле C','Поле A']);ax.tick_params(length=0,pad=8)
ax.axvline(0,color='#92a8b7',lw=1,ls='--');ax.grid(axis='x',alpha=.15)
fmt=lambda x,n=3:('%+.*f'%(n,x)).replace('.',',').replace('-','−')
for i,(k,l) in enumerate([('CA','CC'),('AA','AC')]):
 a,c=(s[k]-base)*1e6,(s[l]-base)*1e6
 ax.plot([a,c],[i,i],color='#b9cbd9',lw=3)
 for x,co,mark,label in [(a,blue,'o','Память A'),(c,orange,'s','Память C')]:
    ax.scatter(x,i,color=co,marker=mark,s=85,zorder=5)
    ax.annotate(fmt(x),(x,i),xytext=(0,13),textcoords='offset points',ha='center',color=co,weight='bold')
    if i==0:ax.annotate(label,(x,i),xytext=(0,-22),textcoords='offset points',ha='center',color=co,size=11)
ax.set_xticks([-3,-2,-1,0,1,2])
ax=fig.add_axes([.125,.148,.78,.284])
fig.text(.073,.482,'2    Разность периодов C − A, мкс',weight='bold',size=13)
ax.axhline(0,color=grey,lw=1);ax.grid(alpha=.14);ax.tick_params(length=0,pad=6)
ax.axvline(cross,color=grey,ls=':',lw=1.5)
for key,col,m,style in [('native_ns',blue,'o','-'),('swap_ns',orange,'s','--')]:
 ax.plot(g.a_mrad*1000,g[key]/1000,marker=m,ls=style,lw=2.2,color=col,ms=6)
ax.set_xlim(-5,259);ax.set_ylim(-4.7,3.95);ax.set_xticks([0,50,100,150,200,250]);ax.set_yticks([-4,-2,0,2])
ax.scatter([cross],[0],s=64,color=dark,zorder=5)
ax.annotate('41,575 мкрад',(cross,0),xytext=(0,2.45),textcoords='data',color=dark,arrowprops=dict(arrowstyle='->',color=dark))
ax.text(246,3.32,'После обмена  +3,020',ha='right',color=orange,weight='bold')
ax.text(246,-2.85,'Своя память  −4,225',ha='right',color=blue,weight='bold')
ax.set_xlabel('Заданное смещение окна спуска a, мкрад',labelpad=9)
fig.text(.073,.03,'A — горизонт. C — второй сектор. Точки рассчитаны для одной пары подготовок.',color=grey,fontsize=10)
fig.savefig(out/'M1_LOOP.png',dpi=185)
