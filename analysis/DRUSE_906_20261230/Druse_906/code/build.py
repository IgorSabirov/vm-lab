import json,csv,html
from pathlib import Path
import numpy as np
from relief import largest
root=Path('.')
def readcsv(t):return list(csv.DictReader(open(root/('data/tables/'+t+'.csv'))))
def make():
 text=(root/'code/report.in').read_text().replace('@PULSE@',Path('pulse.json').read_text())
 views=(root/'views.json').read_text()
 P={r['tag']:list(map(int,r['new_ids'].split())) for r in readcsv('plane_raw') if r['plane']=='0'}
 L={q['case']:float(q['gap']) for q in readcsv('relief')}
 ids={};gaps={}
 for t in json.loads(views):
  ids[t]=[[]for _ in range(5)];gaps[t]=[0]*5
  for j,tag in [(1,t),(3,'d'+t[1:]+'_0_raw'),(4,'d'+t[1:]+'_1_raw')]:
   gaps[t][j]=L[tag]
   if len(P[tag]):
    ix=largest(np.load('data/states/'+tag+'.npz')['x'][-1])
    ids[t][j]=np.flatnonzero(np.isin(ix,P[tag])).tolist()
    assert len(ids[t][j])==len(P[tag])
 from echo_read import compute
 z=json.loads(views)
 z['echo'],ids['echo'],gaps['echo']=compute()
 pieces={}
 for r in readcsv('carrier'):
  t='echo' if r['kind']=='echo' else r['parent']
  ix=list(map(int,r['centers_at_break'].split()))
  assert len(ix)==int(r['incoming'])
  ids[t][2].extend(ix)
  pieces.setdefault(t,[]).append(len(ix))
 text=text.replace('@PARTS@',json.dumps(pieces))
 views=json.dumps(z,separators=(',',':'))
 for key,s in [('IDS',json.dumps(ids)),('GAPS',json.dumps(gaps)),('DATA',views)]:text=text.replace('@'+key+'@',s)
 for key in ('REV','HALF','CARRIER'):
  src=root/('code/'+key+'.txt')
  text=text.replace('@'+key+'@',src.read_text() if src.exists() else '')
 for key,s in json.loads((root/'code/links.json').read_text()).items():text=text.replace('@'+key+'@',html.escape(s))
 (root/'Druse_906.html').write_text(text)
if __name__=='__main__':make()
