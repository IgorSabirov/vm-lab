"""Show daughter-field formation, trajectories of both carriers and the matched parent control."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import data


def make(root,path):
    tag='dx0.04-L112'
    q=np.load(root/(tag+'-full.npz'))
    h=data(root,tag+'-full')
    p=data(root,tag+'-oneway')
    fs=q['fields'];x=q['x'];mask=abs(x)<=65;t=q['t']
    fig,ax=plt.subplots(1,2,figsize=(10,4.4),layout='constrained',gridspec_kw={'width_ratios':[1.4,1]})
    im=ax[0].pcolormesh(x[mask],t,fs[:,2,:][:,mask]/(2*np.pi),rasterized=True,shading='auto',cmap='viridis')
    ax[0].plot(h['parent_a'],h['t'],lw=1,ls='--',color='white',label='исходные дефекты')
    ax[0].plot(h['parent_b'],h['t'],lw=1,ls='--',color='white')
    ax[0].axhline(36,color='white',ls=':',lw=1,label='момент отделения копии')
    ax[0].set(xlabel='Координата x',ylabel='Время t',title='Новое поле B и пути родителей',xlim=(-65,65))
    ax[0].legend(loc='upper left',fontsize=8,framealpha=.8,facecolor='#242833',labelcolor='white')
    fig.colorbar(im,ax=ax[0],label='B / (2π)',shrink=.86)
    ax[1].plot(h['t'],h['EB'],color='#055ca0',label='энергия B')
    ax[1].set(xlabel='Время t',ylabel='Энергия нового поля',title='Передача энергии и обратное действие')
    a2=ax[1].twinx()
    a2.plot(h['t'],h['parent_a']-p['parent_a'],color='#b44d21',label='сдвиг родителя')
    a2.set_ylabel('Сдвиг x против одностороннего контроля')
    ax[1].axvline(36,ls=':',color='.4',lw=1)
    ax[1].legend(handles=ax[1].get_lines()[:1]+a2.get_lines(),loc='center right',fontsize=8)
    ax[1].grid(alpha=.16)
    fig.savefig(path,dpi=130)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('output')
    args=p.parse_args();make(args.folder,args.output)
