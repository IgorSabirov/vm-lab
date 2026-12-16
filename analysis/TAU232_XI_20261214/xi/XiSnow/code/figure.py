from pathlib import Path
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from math import pi,cos,sin
ink='#143349';teal='#00796F';orange='#AE4719';soft='#48667a'
p=Path(__file__).resolve().parents[1]
fig=plt.figure(figsize=(10,7.6),dpi=160,facecolor='#f5f8fa')
def label(x,y,s,size=13,color=ink,weight='normal',ha='left'):
    fig.text(x,y,s,fontsize=size,color=color,weight=weight,ha=ha,va='center')
def point(k,r=1):return (r*sin(pi*k/6),r*cos(pi*k/6))
label(.05,.94,'Когда второе дополнение возвращает первое?',21,ink,'bold')
label(.05,.878,'Кольцо из 12 узлов. Для каждого шага заново берём одну подготовку.',13.5,soft)
for row,(start,words) in enumerate([([0,4],'Промежутки 4 и 8. Точки сдвигаются на один узел.'),([0,6],'Промежутки 6 и 6. Обе точки возвращаются.')]):
    B=start
    label(.05,.798-.4*row,words,15,orange if row==0 else teal,'bold')
    for j,x in enumerate([.18,.5,.82]):
        y=.615-row*.40
        ax=fig.add_axes([x-.12,y-.137,.24,.274]);ax.set_aspect('equal');ax.axis('off')
        ax.set_xlim(-1.48,1.48);ax.set_ylim(-1.48,1.48)
        ax.add_patch(plt.Circle((0,0),1,ec='#b7c9d4',fc='white',lw=1.7))
        col=ink if j==0 else teal if j==1 or row else orange
        for i in range(12):
            on=i in B
            a,b=point(i)
            ax.scatter(a,b,c=col if on else '#adc1cc',s=160 if on else 35,zorder=3)
            if on:ax.text(*point(i,1.32),str(i),fontsize=13,weight='bold',color=col,ha='center',va='center')
        ax.text(0,0,['B','F(B)','F²(B)'][j],ha='center',va='center',color=col,fontsize=16,weight='bold')
        if j<2:label(x+.16,y,'→',28,soft,'normal','center')
        label(x,y-.153,'{'+', '.join(map(str,B))+'}',13.5,col,'bold','center')
        u,v=B;B=sorted([(u+v)//2,((u+v+12)//2)%12])
fig.savefig(p/'Xi_pairs.png')
