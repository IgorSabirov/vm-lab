"""Assemble a local, offline report from calculated tables."""
import csv,json,sys
from pathlib import Path
base=Path(__file__).parent
def rows(f):return csv.DictReader((base/f).open())
curves={}
for law in 'FYVXSG':
    for row in rows('laws/result/'+law+'_lengths.csv'):
        k=row['word']+'/'+row['sign']
        y=curves.setdefault(k,{}).setdefault(law,dict(y=[]))['y']
        assert int(row['t'])==len(y)
        y.append(int(row['length']))
for row in rows('laws/result/laws.csv'):
    k=row['word']+'/'+row['sign']
    for l,v in curves[k].items():
        assert len(v['y'])==257
        v['regime']=row[l]
assert len(curves)==14
cases=[('2330',1,0,1,'G'),('2330',-1,0,1,'G'),('2303',1,0,1,'G'),('2303',-1,0,1,'G'),('3',1,0,0,'S'),('3',1,0,0,'F'),('906',-1,0,0,'G'),('132',-1,1,0,'G'),('1323',-1,2,2,'G'),('906'*4,-1,0,6,'G'),('906'*8,-1,0,6,'G')]
def key(w,s,a,b,l):return (w,int(s),int(a),int(b),l)
def fromrow(r):return key(*(r[t]for t in ('word','sign','A','B','law')))
samples=[{'name':f"{w if len(w)<12 else '(906)×'+str(len(w)//3)}  {'+' if s==1 else '−'}  ·  A{a} B{b}  ·  {l}",'T':{},'E':{}} for w,s,a,b,l in cases]
cin=csv.reader((base/'data/timestamps.csv').open());next(cin)
for g,w,l,s,a,b,ch,*ts in cin:
    k=key(w,s,a,b,l)
    if k in cases:samples[cases.index(k)][ch]['times']=list(map(int,ts[:14]))
for fn in ['blind','scored']:
    for row in rows('data/'+fn+'.csv'):
        if row['B']=='*' or row['prefix']!='512':continue
        k=fromrow(row)
        if k not in cases:continue
        entry=samples[cases.index(k)]
        if fn=='scored':
            entry['truth']=row['target']
            continue
        entry[row['channel']].update({v:row[v] for v in ('first_d2','lag','D','gcd','k_gcd','k_index','correct_next256')})
for item in samples:
    assert item['truth'] and item['E']['k_index']==item['truth']
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'ClockSplit_906.html'
out.write_text((base/'page.tpl').read_text().replace('@@CURVES@@',json.dumps(curves,separators=(',',':'))).replace('@@CASES@@',json.dumps(samples,ensure_ascii=False,separators=(',',':'))))
