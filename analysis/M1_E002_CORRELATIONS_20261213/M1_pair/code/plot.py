import csv,sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
rows=[q for q in csv.DictReader(open('results/clock.csv')) if q['method']=='run_15.625' and int(q['tick'])<=12]
x=np.arange(4,13);a=np.array([int(q['paired_different']) for q in rows]);b=np.array([int(q['common_words']) for q in rows])
ink='#122F45';teal='#006E73';orange='#B24921';muted='#466178'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,'axes.spines.left':False,'xtick.color':muted,'ytick.color':muted})
fig=plt.figure(figsize=(10,7.8));ax,bx=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[1.05,1]})
fig.subplots_adjust(left=.08,right=.955,bottom=.173,top=.78,hspace=.46)
fig.text(.044,.925,'Когда тики выдают обмен опорой',fontsize=23,weight='bold')
fig.text(.046,.872,'Модель M1   /   7 метрономов   /   32 пары   /   обмен после тика №3',color=muted,fontsize=14)
for axis,ar,col,label,top in [(ax,a,teal,'В скольких парах журналы уже различаются',37),(bx,b,orange,'Сколько разных журналов ещё встречается в обеих группах',5)]:
    axis.set_title(label,loc='left',fontsize=14,weight='bold',pad=10)
    axis.set_xlim(3.45,12.55);axis.set_ylim(0,top)
    axis.set_yticks([]);axis.set_xticks(x);axis.tick_params(length=0,pad=5)
    axis.bar(x,ar,width=.57,color=[col if k==12 else col+'C0' for k in x])
    axis.axhline(0,color=muted,lw=1.2)
    for k,u in zip(x,ar):
        axis.text(k,u+top*.023,str(u),ha='center',va='bottom',weight='bold',fontsize=13,color=col)
bx.set_xlabel('Номер тика центрального метронома',color=muted,labelpad=9)
fig.text(.045,.048,'В каждой паре сравниваются исходная и обменённая доски. Учитывается вся запись с момента обмена.',fontsize=11,color=muted)
fig.savefig(sys.argv[1],dpi=150)
