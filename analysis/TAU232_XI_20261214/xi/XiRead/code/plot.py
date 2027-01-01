import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np,pandas as pd
from pathlib import Path
import sys
D=Path(sys.argv[1]);target=Path(sys.argv[2])
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.spines.top':False,'axes.spines.right':False})
ink='#112a42';muted='#456078';orange='#bf4a26';blue='#175e9c';teal='#00796b';pale='#eaf0f5'
def label(x,y,s,c=ink,fs=13,w='normal',**kw):fig.text(x,y,s,color=c,fontsize=fs,weight=w,va='center',**kw)
F=pd.read_csv(D/'twins.csv')
fig=plt.figure(figsize=(10.2,11.7),facecolor='white')
label(.055,.96,'ξ    /    НАБЛЮДАЕМОСТЬ',teal,12,'bold')
label(.055,.912,'Сколько можно узнать по отклику',ink,22,'bold')
label(.055,.862,'1    Адрес разворота известен  ·  12 узлов',ink,15,'bold')
label(.055,.827,'Сколько независимых параметров начального поля ещё скрыто',muted,12)
R=pd.read_csv(D/'rank.csv',dtype={'masks_decimal':str})
for j in range(7):
    label(.39+j*.084,.785,'t = '+str(j),muted,11,ha='center')
for i,(key,name) in enumerate([('0','Без разворотов'),('1','Один запуск, узел 0'),('1 2','Два запуска, узлы 0 и 1')]):
    row=R[(R.n==12)&(R.masks_decimal==key)].iloc[0]
    y=.741-i*.049
    label(.055,y,name,ink,12)
    for j in range(7):
        x=.39+j*.084;v=int(row['exact_'+str(j)])
        face=teal if v==0 else pale
        fig.add_artist(plt.Rectangle((x-.039,y-.020),.078,.040,transform=fig.transFigure,facecolor=face,linewidth=0))
        label(x,y,str(v),'white' if v==0 else ink,14,'bold',ha='center')
label(.055,.593,'Ноль означает полное восстановление. В обоих запусках начальное поле одинаково.',muted,11)
label(.055,.53,'2    Адрес неизвестен  ·  4 узла',ink,15,'bold')
label(.055,.49,'Разные начальные поля и развороты дают один и тот же сигнал',muted,12)
cmap=ListedColormap([orange,pale,blue])
for i,(_,col,T,name) in enumerate([(0,'z_v','h','Узел 0'),(2,'z_w','Jh','Узел 2')]):
    x=.112+i*.482
    label(x,.446,name,ink,14,'bold')
    signs=F[T][0]
    label(x,.414,'G   '+signs[:4].replace('-','−')+'     E   '+signs[4:].replace('-','−'),ink,13,family='DejaVu Sans Mono')
    ax=fig.add_axes([x,.182,.367,.194]);A=np.array([list(map(int,y.split())) for y in F[col]]).T
    ax.imshow(A,cmap=cmap,vmin=-2,vmax=2,aspect='auto',interpolation='none')
    ax.set_yticks(range(8),[s+str(j) for s in ('G','E') for j in range(4)])
    ax.set_xticks([0,2,4,6,8,10,12,15]);ax.tick_params(length=0,pad=5,labelsize=10,colors=muted)
    ax.set_xticks(np.arange(17)-.5,minor=True);ax.set_yticks(np.arange(9)-.5,minor=True)
    ax.tick_params(which='minor',length=0)
    ax.grid(visible=True,which='minor',color='white',lw=1.0)
    ax.axhline(3.5,color='white',lw=3);ax.set_xlabel('Такт',color=muted,fontsize=11)
    for p in ax.spines.values():p.set_visible(False)
for i,(s,c) in enumerate([('−2',orange),('0',pale),('+2',blue)]):
    x=.345+i*.112
    fig.add_artist(plt.Rectangle((x,.092),.026,.019,transform=fig.transFigure,color=c,linewidth=0))
    label(x+.036,.101,s,ink,11)
label(.5,.048,'Показан полный период. Цвет кодирует сумму по двум направлениям в узле.',muted,11,ha='center')
fig.savefig(target,dpi=155);plt.close(fig)
