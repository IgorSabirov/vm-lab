"""Combine the text, tables and precomputed trajectories in one offline HTML file."""
from pathlib import Path
import json
root=Path(__file__).resolve().parent
load=lambda p: json.loads((root/p).read_text(encoding="utf-8"))
g=load('results/geometry.json')
d=load('results/proof.json')
c=load('results/clocks.json')
html=(root/'report.template').read_text(encoding='utf-8')
def table(rows):
    return ''.join('<tr>'+''.join('<td>'+str(s)+'</td>' for s in row)+'</tr>' for row in rows)
def code(x):
    return '<code>'+x+'</code>'
clocks=table([[a['n'],a['states'],a['fixed'],b['states'],b['fixed'],a['min_all_changes_vacuum_separate'],b['min_all_changes_vacuum_separate']] for a,b in zip(c[::2],c[1::2])])
observed=table([[a['n'],a['reduced']]+[str(a[k]['stable_size'])+' / '+str(a[k]['stable_t']) for k in ('support','count','parity')] for a in d['observations']])
probe=load('factors/results.json')['parity_of_nonempty']
probe=table([[code(', '.join(z)),code(probe['1'][z]),code(probe['-1'][z])] for z in probe['classes']])
series=d['line']['series']
def display(d):
    return ''.join(format(d.get(str(i),0),'X') for i in range(-4,5))
line=table([[t,code(display(series[str(t)]['36'])),code(display(series[str(t)]['J36']))] for t in [-10,-4,-2,-1,0,1,2,4,10]])
payload={'fixed':g['static_control'],'moving':g['both_moving']}
for tag,replacement in [('CLOCKS',clocks),('OBS',observed),('PROBE',probe),('LINE',line),('DATA',json.dumps(payload,separators=(',',':')))]:
    marker='@@'+tag+'@@'
    assert html.count(marker)==1
    html=html.replace(marker,replacement)
assert '@@' not in html
print(html)
