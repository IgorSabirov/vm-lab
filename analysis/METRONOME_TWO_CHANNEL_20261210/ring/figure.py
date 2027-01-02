from experiment import OUT,prepare,trial,mapped,write
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main():
    data=list(csv.DictReader((OUT/'transients.csv').open()))
    timed=[]
    for R in (70,85):
        prep=prepare(R/1000,.001)
        for mode in ('free','translation_only','rotation_only'):
            timed.append((R/1000,.001,False,prep,.3316,mode,10))
    res=mapped(trial,timed)
    trace_rows=[]
    for row,tr in res:
        for cyc,t1,t2,err in tr:
            gaps=1/3+np.array([-t1,t1-t2,t2])
            chi=2*np.sin(2*np.pi*gaps).sum()/(3*np.sqrt(3))
            trace_rows.append(dict(radius_mm=row['radius_mm'],control=row['control'],cycle=cyc,chirality=chi))
    write('matched_traces',trace_rows)
    labels={'free':('Свободная доска','#111e36','-'),'translation_only':('Только сдвиг','#007d79','--'),
            'rotation_only':('Только поворот','#b54926','-.'),'fixed':('Доска закреплена','#676675',':')}
    fig,axes=plt.subplots(2,2,figsize=(11.2,6.6),sharex='col')
    for axrow,R in zip(axes,(70,85)):
        ax,ax2=axrow
        for k,(label,color,ls) in labels.items():
            a=[x for x in data if int(x['radius_mm'])==R and x['prepared_zero']=='0' and x['dt']=='0.001' and x['delay_P']=='0.1' and x['window_P']=='-1' and x['control']==k]
            ax.plot([int(x['cycle_from_hold_start']) for x in a],[float(x['wrapped_error_deg']) for x in a],ls,color=color,label=label,linewidth=1.9)
            b=[x for x in trace_rows if x['radius_mm']==R and x['control']==k]
            if b: ax2.plot([x['cycle'] for x in b],[x['chirality'] for x in b],ls,color=color,linewidth=1.9)
        ax.axhline(3,color='#777',lw=.7);ax.text(120,4.3,'3°',color='#555')
        ax.set(xlim=(0,140),ylim=(-1,44),ylabel=f'{R} мм\nОшибка фаз, °')
        ax2.axvspan(.3316,10.3316,color='#777',alpha=.10)
        ax2.set(xlim=(0,360),ylim=(-1.08,1.08),yticks=(-1,0,1),ylabel='Порядок обхода')
        for axis in axrow:
            axis.spines[['top','right']].set_visible(False)
            axis.grid(axis='y',alpha=.17)
    axes[0,0].set_title('Удержание на 0,10 периода\nОграничение доски до конца опыта',loc='left',fontsize=13)
    axes[0,1].set_title('Удержание на 0,3316 периода\nОграничение доски на первые 10 периодов',loc='left',fontsize=13)
    for ax in axes[-1]: ax.set_xlabel('Периоды от начала удержания')
    fig.suptitle('Как движение доски меняет возврат трёх метрономов',x=.08,ha='left',fontsize=17,fontweight='bold')
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
    fig.subplots_adjust(left=.095,right=.98,top=.82,bottom=.15,wspace=.26,hspace=.30)
    fig.savefig(OUT/'phase_return.png',dpi=150)
if __name__=='__main__':main()
