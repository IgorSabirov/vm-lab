"""Render the stand-alone Russian-language report and interactive event panel."""
from pathlib import Path
from collections import defaultdict
import json,csv,subprocess,re,os
os.chdir(Path(__file__).resolve().parent)
def rows(f):return list(csv.DictReader(open('results/'+f+'.csv')))
def html(path,key=''):
    t=Path(path).read_text()
    if key:
        t=re.sub(r'^(#{1,4}) ',r'#\1 ',t,flags=re.M)
        t=re.sub(r'\[([^\]]+)\]\((?!https?:)([^)]+)\)',r'\1',t)
    t=re.sub(r'\\rm (\w+)',r'\\mathrm{\1}',t)
    s=subprocess.check_output(['pandoc','-f','markdown+tex_math_dollars+tex_math_single_backslash','-t','html5','--mathml','--wrap=none','--id-prefix='+key+'-'],input=t,text=True)
    s=re.sub('<colgroup>.*?</colgroup>','',s,flags=re.S)
    s=re.sub('<table[^>]*>','<div class="tablewrap" tabindex="0"><table>',s).replace('</table>','</table></div>')
    s=re.sub(r'(<math [^>]*display="block"[^>]*>.*?</math>)',r'<span class="mathbox" tabindex="0">\1</span>',s,flags=re.S)
    if not key:s=re.sub(r'<h2 id="[^"]*">([1-6])\.',r'<h2 id="s\1">\1.',s)
    return s
import numpy as np
D={}
for row in csv.DictReader(open('returns.csv')):
    if row['rate']!='2048':continue
    seed,s,w=row['seed'],row['sign'],row['start']
    with np.load('detail/'+seed+'_'+s+'_'+w+'_2048.npz')as z:
        a=z['micro'][:,:,0]
        path=np.r_[a[0,0],a[:,1:].flatten()]
    D.setdefault(seed,[]).append(dict(w=w,sign=int(s),test=float(row['test']),k=int(row['k']),ring=row['ring'],
                                      R=int(row['R']),q=[round(float(x),7)for x in path]))
assert len(D)==4
panel=Path('panel.html').read_text().replace('__SERIES__',json.dumps(D,separators=(',',':')))
root=html('REPORT.md')
assert '<h2 id="s2">'in root
out=Path('head.html').read_text()+root.replace('<h2 id="s2">',panel+'<h2 id="s2">')
for f,label,k in [('independent/REPORT.md','Расчёт без LAMMPS','ind'),('README.md','Данные и повтор','doc')]:
    out+='<details><summary>'+label+'</summary>'+html(f,k)+'</details>'
Path('Passage_906.html').write_text(out+'</main></body></html>')
