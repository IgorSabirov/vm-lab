from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import check
data=check.run()
ink='#142d42'
muted='#415b6b'
fig=plt.figure(figsize=(11,6.45),dpi=150,facecolor='#f8fafc')
def label(x,y,t,size,color=ink,bold=False):
    fig.text(x,y,t,va="center",ha="center",color=color,fontsize=size,fontweight="bold" if bold else "normal")
label(.5,.932,'Одна схема 1000, две подготовки',24,ink,True)
label(.5,.862,'Разность распределений на четвёртом шаге',16,muted)
for j,(key,col,title,subtitle) in enumerate([('0000','#007669','Контур замкнут','В каждом узле вход равен выходу'),('1111','#ad4229','Баланс нарушен','В P₃ два выхода, в P₁ два входа')]):
    cx=.256+.488*j
    label(cx,.76,('Подготовка по T' if j==0 else 'Подготовка по T₀'),17,ink,True)
    ax=fig.add_axes((cx-.236,.239,.472,.479))
    ax.set_aspect('equal')
    ax.set_xlim(-1.71,1.71)
    ax.set_ylim(-1.23,1.23)
    ax.axis('off')
    xy={'P₁':(-1.32,0),'P₃':(1.32,0),'C₁₃':(0,.94),'Cᴅ':(0,-.94)}
    y=data[key][4]
    for ii,l,r in [(1,'P₁','C₁₃'),(3,'P₃','C₁₃'),(5,'P₁','Cᴅ'),(7,'P₃','Cᴅ')]:
        assert abs(y[ii])==2
        a,b=(xy[l],xy[r]) if y[ii]>0 else (xy[r],xy[l])
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',color=col,shrinkA=23,shrinkB=23,mutation_scale=26,lw=3.7))
    for name,pos in xy.items():
        ax.add_patch(Circle(pos,.222,fc='white',ec='#abc3d3',lw=1.8))
        ax.text(*pos,name,ha='center',va='center',fontsize=17,fontweight='bold',color=ink)
    label(cx,.197,title,18,col,True)
    label(cx,.138,subtitle,13.1,muted)
label(.5,.048,'Все четыре стрелки имеют вес 2. Показаны только ненулевые рёбра.',13.4,muted)
fig.savefig(Path(__file__).with_name('Xi_hole.png'))
