"""Generate the standalone Russian report from the CSV certificates."""
import csv, json, html, pathlib, collections
R=pathlib.Path(__file__).resolve().parent
def read(name):
    with (R/'results'/name).open(newline='')as f:return list(csv.DictReader(f))
def show(x,d=6):return f'{float(x):.{d}f}'.replace('.',',').replace('-','−')
dd=read('directions.csv')
cards=[]
for r in dd:
    if r['sign']!='-1':continue
    pos=r['support'].replace(' ',', ')
    b='B, C' if int(r['ker_C']) else ('Только B' if int(r['ker_B'])else '—')
    cards.append(f"""<tr data-b="{r['ker_B']}" data-c="{r['ker_C']}" data-pass="{bool(r['first_pass'])}"><th>{r['ID']}</th><td>{r['p']} / {r['c']} / {r['j']}</td><td>{pos}</td><td>{r['r2_B']}</td><td>{b}</td><td>{int(float(r['first_pass']))if r['first_pass']else '—'}</td></tr>""")
idx={(r['sign'],r['support']):r['ID'] for r in dd}
keys={}
for r in read('orbits.csv'):
    support=' '.join(str(j)for j in range(24)if r['g'+str(j)]=='1')
    keys['/'.join(r[k]for k in ['sign','port','color','j'])]=idx.get((r['sign'],support),'0')
db={(float(r['F']),float(r['t']),int(r['E'])):float(r['D5'])for r in read('histories.csv')}
bars=[]
for r in read('envelope.csv'):
    if r['sign']=='-1' and float(r['F'])>=1:
        x=abs(float(r['rel']))*100;y=abs(float(r['rel_exact']))*100
        bars.append(f"""<div class="chart"><b>{int(float(r['F']))}</b><div class="lane"><i style="width:{100*x/3:.6f}%"></i><i class="ex" style="width:{100*y/3:.6f}%"></i></div><span>{show(x,4)}<br><em>{show(y,5)}</em></span></div>""")
def options(ns,defval):return ''.join(f'<option {"selected"if x==defval else ""}>{x}</option>' for x in ns)
page=(R/'report.template').read_text()
for name,data in [('bars',''.join(bars)),('p',options(range(24),9)),('c',options([1,2,3],2)),('j',options(range(1,9),8)),('body',''.join(cards)),('data',json.dumps({a['ID']:a for a in dd})),('idx',json.dumps(keys))]:
    page=page.replace('@@'+name+'@@',data)
assert '@@'not in page
(R/'Reach_906.html').write_text(page)
