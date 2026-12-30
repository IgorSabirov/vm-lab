"""Render saved name trees. The viewer does not advance the model."""
import json,csv,ast
from pathlib import Path
p=Path(__file__).resolve().parent
def half(v):
    assert v[0] in ('l','r') and v[1][0]=='atom'
    return v[0].upper()+str(v[1][1])
def parts(u):
    if u[0]=='atom': return ['L'+str(u[1]),'R'+str(u[1])]
    assert u[0]=='v'
    return list(map(half,u[1:]))
def main():
    data={}
    with (p/'data/names.csv').open()as f:
        for r in csv.DictReader(f):
            n=int(r['n']);t=int(r['t'])
            path=data.setdefault(n,{0:[parts(('atom',i)) for i in range(n)]})
            path[t]=[parts(u) for u in ast.literal_eval(r['names'])]
            assert r['masks']=='0'*n
    for n in data:
        assert set(data[n])==set(range(-2*n,2*n+1))
        for t in range(2*n+1):assert data[n][t]==data[n][-t]
    with (p/'data/runs.csv').open()as f:
        rows=list(csv.DictReader(f))
    for s in ('1','-1'):
        subset=[r for r in rows if r['sign']==s]
        assert len(subset)==140 and sum(int(r['steps'])for r in subset)==16584
        assert sum(int(r['site_steps']) for r in subset)==1586776
    (p/'REPORT.html').write_text((p/'base.html.in').read_text().replace('@@DATA@@',json.dumps(data,separators=(',',':'))))
if __name__=='__main__':main()
