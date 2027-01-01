from pathlib import Path
import struct
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from model import DATA
ROOT=Path(__file__).resolve().parent

def read_map(name):
    raw=(ROOT/'source_data'/name).read_bytes()
    if (len(raw)!=16768 or struct.unpack_from('<h',raw)[0]!=5 or
        struct.unpack_from('<h',raw,80)[0]!=2 or struct.unpack_from('<2i',raw,132)!=(64,64)):
        raise ValueError('Unexpected Igor header')
    return np.frombuffer(raw,'<f4',offset=384).reshape((64,64))

def render():
    fig,ax=plt.subplots(2,2,figsize=(8.5,7.3),layout='constrained')
    a=ax[0,0]
    for x in range(-2,3):
        for y in range(-2,3):
            ring=max(abs(x),abs(y))==1
            for dx in (-.5,.5):
                for dy in (-.5,.5):
                    a.plot([x,x+dx],[y,y+dy],color='#bac5c9',lw=.8,ls=':' if x==y==0 else '-',zorder=0)
                    a.scatter(x+dx,y+dy,marker='D',color='#cfc3a0',edgecolor='#5c584a',s=17,zorder=1)
            if x==y==0:
                a.scatter(x,y,s=100,facecolor='white',edgecolor='#982647',lw=1.6,zorder=4)
                a.scatter(x,y,s=39,marker='x',color='#982647',lw=1.5,zorder=5)
            else:
                a.scatter(x,y,s=70 if ring else 24,color='#146666' if ring else '#707c80',zorder=2)
    a.set(xlim=(-2.2,2.2),ylim=(-2.2,2.2),aspect='equal',title='Вакансия в слое PdAl')
    a.set_axis_off()
    a.legend(handles=[Line2D([],[],marker='o',ls='',color='#146666',label='8 изменённых узлов Pd'),
                      Line2D([],[],marker='D',ls='',color='#ae9e73',label='Al')],loc='lower center',bbox_to_anchor=(.5,-.13),frameon=False,ncol=2,fontsize=8)
    a=ax[0,1]
    d=np.genfromtxt(DATA/'spectrum_41.csv',delimiter=',',names=True)
    for k,color,label,ls in [('full','#146666','Полный дефект','-'),('bare','#a15e21','Только вакансия','--'),('clean','#52606b','Целая решётка',':')]:
        a.plot(d['E'],d[k],color=color,lw=2,ls=ls,label=label)
    a.set(xlim=(.075,.73),ylim=(0,30),title='Спектр вокруг центра, 41 × 41',xlabel='Спектральный параметр модели, эВ',ylabel='Локальная плотность состояний, эВ⁻¹')
    a.legend(frameon=False,fontsize=8)
    a.spines[['top','right']].set_visible(False)
    for a,title,name in zip(ax[1],['СТМ, +470 мВ','СТМ, +620 мВ'],['Fig2D.ibw','Fig2E.ibw']):
        m=read_map(name)
        a.imshow(m,cmap='magma',origin='lower',vmin=np.percentile(m,1),vmax=np.percentile(m,99.5),interpolation='nearest')
        a.set_title(title);a.set_axis_off()
    fig.savefig(ROOT/'pd_vacancy.png',dpi=180)
    plt.close(fig)
if __name__=='__main__':render()
