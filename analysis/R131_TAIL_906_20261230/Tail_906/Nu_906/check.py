"""Independent checks on the retained tables and the generated HTML."""
import hashlib, json, csv, sys, subprocess, tempfile, shutil
from pathlib import Path
from html.parser import HTMLParser
import numpy as np
P=Path(__file__).resolve().parent
for k,h in json.loads((P/'inputs/git.json').read_text())['files'].items():
 b=(P/'inputs'/k).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes([0])+b).hexdigest()==h
def read(k):
 with (P/'results'/(k+'.csv')).open()as f:return list(csv.DictReader(f))
def v(r,p=''):return np.array([float(r[p+i])for i in ['D','Y','Li']])
def ok(a,b,t=2.e-6):assert np.max(np.abs(a-b))<t,(a,b)
bases=read('network')
assert len(bases)==650 and len(read('refine'))==93
assert all(min(v(r))>0 and float(r['mass'])<1.e-8 for r in bases)
X={(r['src'],r['dst'],r['part']):v(r)for r in read('changes')}
for r in read('weak_split'):
 ok(v(r),v(r,'sym_sum_')+v(r,'sym_fraction_'))
 if r['mode']=='shape':ok(v(r),X['',r['name'],'shape'])
for r in read('rematch'):
 ok(v(r,'change_fixed_'),X[r['src'],r['dst'],'corrected'])
 assert abs(float(r['dN_rematch']))<1.e-10
for r in read('alpha_roots'):
 if r['root']:assert 0<float(r['root'])<1 and abs(float(r['residual']))<1.e-4
for k,d in X.items():
 a,b,t=k
 if a and not t.startswith('at_'):ok(d,X['',b,t]-X['',a,t])
 if t=='net':ok(d,X[a,b,'shared']+X[a,b,'adapted'])
for name in {r['name']for r in bases}:
 cool={(r['q'],r['scheme'],r['term']):v(r)for r in read('cooling')if r['name']==name}
 for q,scheme in [('3200','A'),('3200','R'),('1600','A')]:
  ok(cool[q,scheme,'heat'],sum(cool[q,scheme,t]for t in ['rho_b','source','nu_sym','Q_sym']))
 ok(cool['3200','A','heat'],X['',name,'heat'])
assert max(abs(float(r['relative_error']))for r in read('equilibrium'))<1.e-10
assert max(abs(float(r['rel_matched']))for r in read('born'))<1.e-10
assert max(abs(float(r['energy_error_after_ppm']))for r in read('moments')if r['style']=='cubic')<1.e-8
class Parser(HTMLParser):
 def __init__(self):super().__init__();self.ids=set();self.links=[];self.items=[]
 def handle_starttag(self,t,attrs):
  d=dict(attrs)
  if 'id'in d:assert d['id']not in self.ids;self.ids.add(d['id'])
  if t=='a'and d['href'].startswith('#'):self.links.append(d['href'][1:])
  if t=='option'and '|'in d['value']:self.items.append(d['value'])
with tempfile.TemporaryDirectory()as d:
 path=Path(d)/'index.html'
 subprocess.run([sys.executable,'-B',P/'report.py',path],check=True)
 assert path.read_bytes()==(P/'Nu_906.html').read_bytes()
 html=path.read_text();p=Parser();p.feed(html);assert set(p.links)<=p.ids and len(p.items)==18
 if shutil.which('node'):
  setup="""let controls={pick:{value:'QD|H',selectedOptions:[{textContent:'run'}]},nucl:{value:1},live:{}};
const document={getElementById:id=>controls[id]};
"""
  test="""let count=0;
for(const k of Object.keys(values))for(let j=0;j<3;j++){
controls.pick.value=k;controls.nucl.value=j;show();
if(/undefined|NaN|Infinity/.test(controls.live.innerHTML)||!controls.live.innerHTML.includes('</table>'))throw Error(k);
let v=terms.slice(0,-1).reduce((u,t)=>u+values[k][t[0]][j],0);
if(Math.abs(v-values[k].corrected[j])>1e-6)throw Error('balance '+k);count++}
console.log(count,'report modes verified');"""
  subprocess.run(['node'],input=setup+html.split('<script>')[1].split('</script>')[0]+test,text=True,check=True)
 else:print('Node unavailable, skipping JS execution')
print('Verified provenance, balances, numerical controls and standalone report.')
