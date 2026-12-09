"""Visual summary of single-defect evolution and the neighbor pulse test."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from run import OUT

def main():
    fig,(ax,bx)=plt.subplots(2,1,figsize=(8.1,6.4),layout="constrained",height_ratios=[1.05,1])
    colors={.39:"#2a7191",.43:"#b15132",.47:"#363748"}
    styles={.39:"-",.43:"--",.47:":"}
    names={.39:"0,39",.43:"0,43",.47:"0,47"}
    for depth in colors:
        a=np.genfromtxt(OUT/f"scan_d{depth:g}_x0.01_s0.csv",delimiter=",",names=True)
        ax.plot(a['t'],a['mean_density'],lw=2.1,c=colors[depth],ls=styles[depth],label=f"Глубина {names[depth]}")
    ax.axhline(1,c="#808080",ls="--",lw=1,zorder=0)
    ax.legend(frameon=False,ncol=3,fontsize=9,loc='lower left')
    ax.set(xlim=(0,24),ylim=(-.02,1.36),xlabel=r"Время $Mt$",ylabel=r"Заполнение $n/n_{\rm фон}$")
    ax.set_title("Свободная эволюция одного провала",loc="left",fontsize=13)
    rows=list(csv.DictReader((OUT/"refined.csv").open()))
    for depth,marker in [(.39,'o'),(.43,'s')]:
        selected=[x for x in rows if float(x['depth'])==depth and float(x['dx'])==.0025]
        for k,row in enumerate(selected):
            xx={"initial":0,"up1":1,"up2":2,"one_unit_match":3}[row["event"]]+(-.10 if depth==.39 else .10)
            bx.scatter(xx,100*(float(row['phase_both_ratio'])-1),s=62,color=colors[depth],marker=marker,zorder=3, label=f"Глубина {names[depth]}" if k==0 else None)
    bx.axhline(0,c="#666",lw=1)
    bx.set_xticks([0,1,2,3],["Начальный\nпрофиль","Первый\nвозврат","Второй\nвозврат","Весь участок в 1%\nв течение Δ(Mt)=1"],fontsize=9)
    bx.set(xlim=(-.45,3.45),ylabel="Изменение отклика фазы, %")
    bx.set_title("Один и тот же импульс · отличие от чистого фона",loc="left",fontsize=13)
    bx.legend(frameon=False,ncol=2,fontsize=9)
    for a in (ax,bx):
        for p in ('top','right'):a.spines[p].set_visible(False)
        a.grid(axis='y',color='#dedee3',linewidth=.7)
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace('.',',')))
        a.set_axisbelow(True)
    fig.savefig(Path(__file__).parent/"single_defect_253.png",dpi=170)
if __name__=='__main__':main()
