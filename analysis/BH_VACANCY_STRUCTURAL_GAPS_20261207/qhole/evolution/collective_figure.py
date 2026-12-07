"""Plot the same null-expansion test for one matched pair and its exact constituents."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import tarfile
from report_data import read_table


def draw(root, destination):
    confirmations = json.loads((root/'confirmations.json').read_text())
    case = next(c for c in confirmations if c['parameters']==[5.4,7.55,.47,.65]
                and c['dx']==.005 and c['box']==40 and c['smoothing']==0)
    runs={r['tag']:r for r in json.loads((root/'runs.json').read_text())}
    fig, (left, right) = plt.subplots(1,2,figsize=(10.4,4.2), layout='constrained')
    for tag, label, color in zip(case['tags'], ('Два слоя','Только внутренний','Только внешний'),
                                 ('#a33b20','#204f7a','#25846b')):
        with tarfile.open(root/(tag+'.tgz')) as f:
            history=read_table(f,'radial-series.csv')
        left.plot(history['t'],history['min_future_margin_fd'],label=label,color=color,linewidth=1.8)
    left.axhline(0,color='#333333',lw=.8)
    left.set(xlabel='Собственное время Mt',ylabel='Минимум U + |R′/A|',
             title='Общий тест захвата')
    left.annotate('Оба пучка сжимаются', xy=(11,-.012), xytext=(12.9,.16),
                  arrowprops={'arrowstyle':'->','color':'#555555'},fontsize=8)
    left.legend(frameon=False,fontsize=8)
    for c in confirmations:
        if c['parameters']!=case['parameters'] or c['box']!=40 or c['smoothing']!=0:
            continue
        events=runs[c['tags'][0]]['events']
        t=np.array([float(v['t']) for v in events])
        count=np.array([float(v['interior_nodes']) for v in events])
        right.plot(t,count*c['dx'],'o-',ms=3,label=f"Δx = {c['dx']}")
    right.set(xlabel='Собственное время Mt',ylabel='Суммарная ширина в метках Mx',
              title='Область с двумя отрицательными расширениями')
    right.legend(frameon=False,fontsize=8)
    for a in (left,right):
        a.grid(alpha=.2)
    fig.savefig(destination,dpi=145)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    draw(a.root,a.output)
