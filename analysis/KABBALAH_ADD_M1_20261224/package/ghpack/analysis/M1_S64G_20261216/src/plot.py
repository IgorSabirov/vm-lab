from analyze import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'font.size':11,
                     'axes.edgecolor':'#adbac5','text.color':'#122d42','xtick.color':'#3e5a71','ytick.color':'#3e5a71'})
x=delta('physical')-delta('zero')
s=delta('static');o=delta('off');k=np.arange(1,65)
fig=plt.figure(figsize=(12,8),facecolor='white')
gs=fig.add_gridspec(2,2,left=.082,right=.965,top=.835,bottom=.145,hspace=.53,wspace=.24,height_ratios=(1.43,1))
ax=fig.add_subplot(gs[0,:]);a=fig.add_subplot(gs[1,0]);b=fig.add_subplot(gs[1,1])
fig.text(.08,.942,'M1   /   Семь метрономов после одной записи S',fontsize=20,weight='bold')
fig.text(.08,.902,'Разность времени тиков A − S, фс. При положительном значении метроном в опыте S проходит ноль раньше.',fontsize=11)
c=['#0f507e','#418ec1','#6593a5','#c94427','#198069','#843e88','#c38515']
for j in range(7):ax.plot(k,x[:,j],color=c[j],lw=2.1,label='№ '+str(j+1))
ax.axhline(0,color='#162c36',ls='--',lw=1,label='G = 0')
ax.legend(ncol=8,loc='lower center',bbox_to_anchor=(.5,.998),frameon=False,fontsize=10)
ax.set_xticks([1,8,16,24,32,40,48,56,64]);ax.set_xlim(1,64);ax.set_ylim(-33,68)
ax.scatter([54],[x[53,3]],color=c[3]);ax.annotate('59,34 фс',xy=(54,x[53,3]),xytext=(43,61),arrowprops=dict(arrowstyle='-',color=c[3]),color=c[3],weight='bold')
ax.set_xlabel('Номер такта')
for z in [a,b,ax]:z.grid(axis='y',color='#d9e3eb',lw=.8);z.set_axisbelow(True)
bl=np.arange(8)*8+8
a.bar(bl,blocks(x),color='#22628b',width=5.8)
a.set_title('Время тика  ·  СКЗ, фс',loc='left',weight='bold',pad=10)
for u,v in zip(bl,blocks(x)):a.text(u,v+.6,('%.1f'%v).replace('.',','),ha='center',fontsize=9)
a.set_ylim(0,40)
b.set_title('Длительность такта  ·  СКЗ, фс',loc='left',weight='bold',pad=10)
b.plot(bl,blocks(diff(x)),marker='o',color='#22628b',lw=2,label='Считывание продолжается')
b.plot(bl,blocks(diff(o)),'s--',color='#c94427',lw=1.6,ms=5,label='Отключено после 32-го*')
b.set_ylim(0,3.05);b.legend(frameon=False,fontsize=9.4,loc='lower left')
for z in (a,b):z.set_xticks(bl);z.set_xlabel('Последний такт окна из восьми')
fig.text(.08,.055,'СКЗ рассчитано по 56 значениям в каждом окне.  *Контроль с фиксированным собственным полем опоры.',fontsize=10)
fig.text(.08,.031,'В основном прогоне самогравитация опоры учтена до второго порядка по смещениям.  1 фс = 10⁻¹⁵ с.',fontsize=10)
fig.savefig(root/'M1_S64G.png',dpi=155)
