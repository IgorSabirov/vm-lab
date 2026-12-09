"""Plot null expansions at a verified sample and radius versus resolution."""
from pathlib import Path
import gzip,io,csv,json,argparse,tarfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def member(z,name):
    return z.extractfile(next(m for m in z.getmembers() if Path(m.name).name==name)).read()

def draw(root,tag,out):
    runs=json.loads((root/'runs.json').read_text())
    r=next(r for r in runs if r['tag']==tag)
    with tarfile.open(root/(tag+'.tgz')) as z:
        q=np.genfromtxt(io.BytesIO(gzip.decompress(member(z,'profiles.csv.gz'))),names=True,delimiter=',')
        es=list(csv.DictReader(io.StringIO(member(z,'radial-events.csv').decode())))
    ev=es[-1]
    t=float(ev['t'])
    sample=q[np.isclose(q['t'],np.unique(q['t'])[np.argmin(abs(np.unique(q['t'])-t))])]
    x=sample['i']*r['dx'];mask=(sample['R']>0)
    x=x[mask];s=sample[mask]
    P=2*(s['U']+s['Gamma'])/s['R'];N=2*(s['U']-s['Gamma'])/s['R']
    xs=float(ev['x_out']); view=(x>max(0.,xs-1.4))&(x<xs+1.4)
    fig,axes=plt.subplots(1,2,figsize=(10,4.0),layout='constrained')
    axes[0].plot(x[view],P[view],'-o',ms=3,label='исходящие',color='#9c3e23')
    axes[0].plot(x[view],N[view],'-o',ms=3,label='входящие',color='#2d618b')
    axes[0].axhline(0,color='0.3',lw=.8);axes[0].axvline(xs,color='0.4',ls=':')
    axes[0].set(xlabel='Начальная радиальная метка Mx',ylabel='Расширение / M',
                title=f'Световые пучки при Mt = {t:.3f}')
    axes[0].legend(frameon=False)
    group=sorted([a for a in runs if a['kind']==r['kind'] and a['alpha']==r['alpha'] and
        a['smoothing']==0 and a['box']==r['box'] and a['separation']==r['separation'] and
        a['sign']==r['sign'] and a['events']],key=lambda a:a['dx'])
    axes[1].plot([a['dx'] for a in group],[float(a['events'][0]['R']) for a in group],
                 'o-',color='#26765b')
    axes[1].set(xlabel='Радиальный шаг MΔx',ylabel='Ареальный радиус M R',
                title='Радиус при первом обнаружении')
    for ax in axes:ax.grid(alpha=.22)
    fig.savefig(out,dpi=150)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('tag');p.add_argument('output')
    a=p.parse_args();draw(a.root,a.tag,a.output)
