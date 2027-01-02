from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    fig,axes=plt.subplots(2,1,figsize=(7.8,6.7),layout='constrained')
    def data(name):return list(csv.DictReader(Path(name).open()))
    a=[r for r in data('closed_series.csv') if r['case']=='shift']
    ax=axes[0]
    for key,label,ink in [('S_AB','Энтропия пары часов','#265399'),('I_AB','Взаимная информация часов','#a33d12')]:
        ax.plot([float(r['gt']) for r in a],[float(r[key]) for r in a],label=label,c=ink)
    ax.axhline(0,ls='--',c='#556270',lw=1,label='Энтропия часов с опорой')
    keyrows=[x for x in data('closed_key.csv') if x['case']=='shift' and x['stage'] in ['match1','match2']]
    for r in keyrows:ax.axvline(float(r['gt']),ls=':',c='#999',lw=.8)
    ax.set(title='Замкнутая система · исходный сдвиг −30°',xlabel='gt',ylabel='Биты',xlim=(0,12));ax.legend(fontsize=8,frameon=False,ncol=2)
    ax=axes[1]
    sel=[r for r in data('open_series.csv') if r['levels']=='13' and float(r['Gamma'])==4]
    summary=next(r for r in json.loads(Path('open_summary.json').read_text()) if r['levels']==13)
    C=[r for r in data('oscillator_d13_G4.csv') if float(r['kappa1_t'])<=1.5]
    ax.plot([float(r['kappa1_t']) for r in sel],[float(r['D'])/summary['after_kick']['D'] for r in sel],c='#265399',label='Относительная энтропия')
    ax.plot([float(r['kappa1_t']) for r in C],[float(r['distance_to_steady'])/float(C[0]['distance_to_steady']) for r in C],c='#a33d12',label='Отклонение фазовой корреляции')
    ax.axhline(.1,ls='--',c='#777',lw=1)
    for t,ink in [(summary['t_D90'],'#265399'),(summary['t_phase'],'#a33d12')]:ax.scatter([t],[.1],c=ink,s=40)
    ax.set(title='Метрономы с подкачкой · после поворота на 60°',xlabel='κ₁t',ylabel='Доля начального отклонения',xlim=(0,1.5),ylim=(-.02,1.05));ax.legend(fontsize=9,frameon=False)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.15)
    fig.savefig('entropy.png',dpi=180)
if __name__=='__main__':main()
