"""Generate the transfer and abundance comparison from archived CSV files."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def plot(folder):
    root=folder/"results"
    base=folder.parents[1]/"MATCHED_DM_BBN_20261209/results/spectra"
    k,_,_,_,fd,_=np.loadtxt(base/"spectra_z0.csv",skiprows=1,delimiter=",").T
    with (root/"summary.csv").open() as f:
        rows=list(csv.DictReader(f))
    colors=plt.cm.viridis(np.linspace(.08,.84,6))
    with plt.rc_context({'font.size':10,'svg.fonttype':'none','svg.hashsalt':'Q06-map-scan'}):
        fig,(ab,tr)=plt.subplots(1,2,figsize=(10.8,4.5),layout="constrained")
        gamma=[r for r in rows if r['profile'].startswith('g')]
        x=[float(r['profile'][1:]) for r in gamma]
        for engine,marker in [('primat','o'),('linx','x')]:
            for obs,color,linestyle in [('Yp','#245aa5','-'),('D_H','#963e14','--')]:
                values=[100*(float(r[f'{engine}_{obs}_shift_ratio'])-1) for r in gamma]
                ab.plot(x,values,marker=marker,ms=6,color=color,ls=linestyle if engine=='primat' else 'none',
                        fillstyle='none',label=f"{engine.upper()}, "+{'Yp':r'$Y_p$','D_H':'D/H'}[obs])
        ab.axhline(0,color='.45',lw=.8)
        ab.set(xlabel=r'$s$',ylabel=r'$100[(X-X_{wave})/(X_{FD}-X_{wave})-1]$   (%)',
               title='Сдвиг BBN для гамма-карт',xticks=x)
        ab.legend(frameon=False,fontsize=9)
        for i,row in enumerate(rows):
            name=row['profile']
            if name=='c4': continue
            grid,_,t2=np.loadtxt(root/name/"power_z0.csv",skiprows=1,delimiter=",").T
            use=(grid>=1)&(grid<=16)
            style=dict(color=colors[i],label=f"s={name[1:]}") if i<6 else dict(color='.23',ls='--',label='c=2, 4')
            tr.plot(grid[use],(t2/fd)[use],**style)
        tr.axhline(1,color='.45',lw=.8)
        tr.axvline(6.22900555,lw=.8,ls=':',color='.35')
        tr.set(xlabel=r'$k$  ($h$/Мпк)',ylabel=r'$P_X/P_{FD}$',yscale='log',title=r'Спектр материи при $z=0$')
        tr.legend(frameon=False,ncol=2,fontsize=8)
        for axis in (ab,tr):
            axis.spines[['right','top']].set_visible(False)
        svg=folder/'comparison.svg'
        fig.savefig(svg,metadata={'Date':None})
        svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
        plt.close(fig)

if __name__=="__main__":
    plot(Path(__file__).resolve().parents[1])
